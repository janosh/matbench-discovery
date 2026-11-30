"""Tests for calculator registry and checkpoint management."""

import gc
import hashlib
import importlib.metadata
import inspect
import json
import os
import platform
import re
import subprocess
import sys
import time
import tomllib
import zipfile
from collections.abc import Callable, Sequence
from pathlib import Path
from types import ModuleType, SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator
from ase.calculators.emt import EMT
from packaging.requirements import Requirement
from packaging.version import Version

from matbench_discovery import ROOT, calculators, hpc
from matbench_discovery.calculators import CALCULATORS, load_calculator
from matbench_discovery.enums import Model
from tests.utils import patch_model_metadata

# OS and CPU arch prefix of compiled-artifact cache names (see _native_target)
HOST = f"{sys.platform}-{platform.machine()}"


def test_load_calculator(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """EMT loads with no deps, undeclared non-default dtype and unknown keys raise."""
    # emt has no model YAML: must stay an eager CalcSpec, not _runtime_calc_spec.
    assert isinstance(CALCULATORS._data["emt"], calculators.CalcSpec)  # noqa: SLF001
    assert isinstance(load_calculator("emt"), EMT)
    assert isinstance(load_calculator("emt", dtype="float64"), EMT)
    with pytest.raises(ValueError, match="emt calculator has no dtype option"):
        load_calculator("emt", dtype="float32")

    seen_dtype = ""
    seen_checkpoint: str | None = None

    def configurable_calc(
        device: str, dtype: str = "float64", checkpoint: str | None = None
    ) -> EMT:
        """Capture supported optional calculator arguments."""
        nonlocal seen_checkpoint, seen_dtype
        del device
        seen_dtype = dtype
        seen_checkpoint = checkpoint
        return EMT()

    monkeypatch.setitem(
        calculators.CALCULATORS, "mace_mp_0", calculators.CalcSpec(configurable_calc)
    )
    checkpoint_path = str(tmp_path / "model.pt")
    Path(checkpoint_path).write_bytes(b"checkpoint")
    load_calculator(
        "mace-mp-0", device="cpu", dtype="float32", checkpoint=checkpoint_path
    )
    assert seen_dtype == "float32"
    assert seen_checkpoint == os.path.abspath(checkpoint_path)

    def download_checkpoint_stub(model_key: str, ext: str | None = None) -> str:
        """Return the local artifact used to test registry-managed downloads."""
        assert model_key == "mace_mp_0"
        assert ext == ".pt"
        return checkpoint_path

    monkeypatch.setattr(calculators, "download_checkpoint", download_checkpoint_stub)
    monkeypatch.setitem(
        calculators.CALCULATORS,
        "mace_mp_0",
        calculators.CalcSpec(
            configurable_calc, auto_checkpoint=True, checkpoint_ext=".pt"
        ),
    )
    load_calculator("mace_mp_0", device="cpu")
    assert seen_checkpoint == checkpoint_path

    monkeypatch.setitem(
        calculators.CALCULATORS,
        "equiformer_v3_mp",
        calculators.CalcSpec(configurable_calc, requires_checkpoint=True),
    )
    with pytest.raises(ValueError, match="requires an explicit checkpoint"):
        load_calculator("equiformer_v3_mp", device="cpu")

    with pytest.raises(ValueError, match="Unknown model"):
        load_calculator("does-not-exist")


def test_load_calculator_with_runtime(monkeypatch: pytest.MonkeyPatch) -> None:
    """Runtime records weights' device/dtype and load time, rejecting ignored args."""
    calc, runtime = calculators.load_calculator_with_runtime("emt")
    assert isinstance(calc, EMT)
    cpu = hpc.detect_hardware("cpu")
    labels = ("backend", "device", "hardware", "acceleration", "n_processes")
    assert [runtime[key] for key in labels] == ["none", "cpu", cpu, [], 1]
    assert "dtype" not in runtime  # unknown for non-torch calculators w/o dtype arg
    assert runtime["load_time_sec"] >= 0
    assert "ase" in runtime["versions"]

    torch = pytest.importorskip("torch")

    class TorchCalc(EMT):
        """EMT carrying a float32 torch module, like an MLIP calculator."""

        def __init__(self) -> None:
            super().__init__()
            self.model = torch.nn.Linear(2, 2).to(torch.float32)

    def float64_factory(device: str, dtype: str = "float64") -> EMT:
        """Factory that ignores dtype (weights stay float32)."""
        del device, dtype
        return TorchCalc()

    def no_dtype_factory(device: str) -> Calculator:
        """Factory without a dtype option: the detected dtype is recorded."""
        del device
        return calculators._with_acceleration(TorchCalc(), "cuequivariance")  # noqa: SLF001

    monkeypatch.setitem(
        calculators.CALCULATORS, "mace_mp_0", calculators.CalcSpec(no_dtype_factory)
    )
    _, runtime = calculators.load_calculator_with_runtime("mace_mp_0", device="cpu")
    assert (runtime["backend"], runtime["dtype"]) == ("torch", "float32")
    assert runtime["acceleration"] == ["cuequivariance"]
    with pytest.raises(ValueError, match="factory ignores the device"):
        calculators.load_calculator_with_runtime("mace_mp_0", device="cuda")
    monkeypatch.setitem(
        calculators.CALCULATORS, "mace_mp_0", calculators.CalcSpec(float64_factory)
    )
    with pytest.raises(ValueError, match="weights are float32 but dtype='float64'"):
        calculators.load_calculator_with_runtime("mace_mp_0", device="cpu")


def test_equflash_uv_command_uses_isolated_override_project() -> None:
    """EquFlash installs via project env; YAML deps are provenance-only."""
    calc_spec = CALCULATORS["equflash_29m_oam"]
    # exact equality also pins that project mode injects no --with, which would fight
    # the project's override-dependencies
    assert calc_spec.uv_run_cmd("models/run_kappa.py") == [
        "uv",
        "run",
        "--project",
        "models/equflash/kappa-env",
        "--isolated",
        "python",
        "models/run_kappa.py",
    ]
    assert calc_spec.deps  # still exposed for site provenance
    assert calc_spec.project


def test_uv_command_layers_model_packages_on_runner_env(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """--with mode drops YAML Python and runner-provided pins, keeps model packages;
    worker models (TF M3GNet) run their whole YAML env in their own CPU interpreter.
    """
    environment = {
        "python_version": "3.11",  # provenance only
        "dependencies": ["ase==3.22.1", "Pymatgen>=2024", "torch==2.0.1", "fake-mlip"],
        "find_links": ["https://data.pyg.org/whl/torch-2.0.1.html"],
        "extra_index_urls": ["https://example.org/simple"],
    }
    patch_model_metadata(monkeypatch, Model["mace_mp_0"], {"environment": environment})
    calc_spec = calculators._runtime_calc_spec("mace_mp_0", EMT)()  # noqa: SLF001
    assert calc_spec.deps == tuple(environment["dependencies"])
    assert calc_spec.uv_run_cmd("models/run_md.py", "--model", "mace_mp_0") == [
        *("uv", "run", "--no-project"),
        *("--with", "torch==2.0.1", "--with", "fake-mlip"),
        *("--find-links", "https://data.pyg.org/whl/torch-2.0.1.html"),
        *("--extra-index-url", "https://example.org/simple"),
        *("models/run_md.py", "--model", "mace_mp_0"),
    ]
    # a uv.toml next to a family's YAMLs (Orb: dm-tree's CMake policy) is passed along
    orb_cmd = CALCULATORS["orb_v3"].uv_run_cmd("models/run_md.py")
    assert orb_cmd[orb_cmd.index("--config-file") + 1] == f"{ROOT}/models/orb/uv.toml"

    spec, environment = CALCULATORS["m3gnet"], Model["m3gnet"].metadata["environment"]
    assert spec.uv_run_cmd("x.py") == ["uv", "run", "--no-project", "x.py"]
    monkeypatch.setattr(calculators, "_detect_device", lambda: "cuda")
    assert calculators.resolve_device("m3gnet") == "cpu"  # not the visible GPU
    assert calculators.resolve_device("mace_mp_0") == "cuda"
    monkeypatch.setattr(calculators, "WorkerCalculator", lambda command: command)
    with pytest.raises(ValueError, match="CPU-only worker"):
        spec.make_calc("cuda")
    assert spec.make_calc("cpu") == [
        *("uv", "run", "--no-project", "--python", "3.11"),
        *(tok for dep in environment["dependencies"] for tok in ("--with", dep)),
        *("python", f"{ROOT}/models/m3gnet/tf_worker.py"),
    ]
    # env options the worker command can't pass on raise instead of being dropped
    (tmp_path / "uv.toml").write_text("")
    environment = {**environment, "find_links": ["https://data.pyg.org/whl"]}
    patch_model_metadata(
        monkeypatch,
        Model["m3gnet"],
        {"environment": environment},
        yaml_path=f"{tmp_path}/m3gnet.yml",
    )
    unsupported = ["find_links", f"{tmp_path}/uv.toml"]
    with pytest.raises(ValueError, match=f"support {re.escape(str(unsupported))}"):
        calculators._worker_spec("m3gnet", "x.py")()  # noqa: SLF001
    # stale installed metadata (e.g. an old editable install) must not change the set
    stale = SimpleNamespace(requires=["numpy>=2"])
    monkeypatch.setattr(importlib.metadata, "distribution", lambda _name: stale)
    calculators.runner_provided_packages.cache_clear()
    provided = calculators.runner_provided_packages()
    assert {"ase", "numpy", "pymatgen", "phonopy", "matbench-discovery"} <= provided
    assert "torch" not in provided


@pytest.mark.parametrize(
    ("dep", "cpu_dep"),
    [
        ("torch==2.10.0+cu126", "torch==2.10.0"),  # PyPI build of the same release
        ("Torch==2.10.0+CU126", "Torch==2.10.0"),  # local labels are case-insensitive
        ("torch-scatter==2.1.2+pt210cu128", "torch-scatter==2.1.2"),  # PyG labels
        ("jax[cuda12]==0.12.0.1", "jax==0.12.0.1"),
        ("tensorflow[and-cuda]<2.17", "tensorflow<2.17"),
        ("cuequivariance_ops_jax_cu12==0.13.0", None),  # dlopens libcuda at import
        ("cupy-cuda12x", None),
        ("jax-cuda12-plugin", None),
        ('cupy; platform_system == "Linux"', 'cupy; platform_system == "Linux"'),
    ],
)
def test_cpu_requirement(dep: str, cpu_dep: str | None) -> None:
    """CPU builds drop CUDA kernel wheels, CUDA extras and CUDA local versions."""
    assert calculators.cpu_requirement(dep) == cpu_dep


def test_cpu_dry_run_wheel_urls(monkeypatch: pytest.MonkeyPatch) -> None:
    """CPU dry runs point CUDA wheel pages and indexes at their CPU variants."""
    monkeypatch.setattr(calculators.shutil, "which", lambda _name: None)
    pyg = "https://data.pyg.org/whl/torch-2.10.0+{}.html"
    dgl, torch = "https://data.dgl.ai/{}/repo.html", "https://download.pytorch.org/{}"
    links, index = (pyg.format("cu126"), dgl.format("cu121")), (torch.format("cu132"),)
    spec = calculators.CalcSpec(EMT, find_links=links, extra_index_url=index)
    assert spec.uv_run_cmd("x.py", "--dry-run")[3:9] == [
        *("--find-links", pyg.format("cpu"), "--find-links", dgl.format("cpu")),
        *("--extra-index-url", torch.format("cpu")),
    ]
    assert spec.uv_run_cmd("x.py")[4] == links[0]  # full runs keep the YAML URLs


STUB_TENSORFLOW = """
class config:
    eager = False

    @classmethod
    def run_functions_eagerly(cls, flag):
        cls.eager = flag
"""

STUB_M3GNET = """
import os, sys, time
from types import SimpleNamespace
import numpy as np
import tensorflow as tf
from ase.calculators.calculator import Calculator

assert os.environ["CUDA_VISIBLE_DEVICES"] == ""  # worker pinned to CPU
# unset thread counts default to 1, ones the caller set pass through
assert os.environ["TF_NUM_INTRAOP_THREADS"] == "1"
assert os.environ["OMP_NUM_THREADS"] == "3"
os.write(1, b"C-level banner\\n")  # must not reach the reply channel
print("Python banner")

M3GNet = SimpleNamespace(load=lambda: "weights")


def Potential(model):  # stub: only 3+ atoms form bond triplets
    return SimpleNamespace(graph_converter=lambda atoms: SimpleNamespace(
        triple_bond_indices=[[0, 1]] * (len(atoms) >= 3)))


class M3GNetCalculator(Calculator):
    implemented_properties = ["energy", "forces", "stress"]

    def __init__(self, potential, stress_weight):
        super().__init__()
        self.stress_weight = stress_weight

    def calculate(self, atoms=None, properties=None, system_changes=()):
        super().calculate(atoms, properties, system_changes)
        n_atoms, z_first = len(self.atoms), self.atoms.numbers[0]
        if tf.config.eager != (n_atoms < 3):  # eager exactly when there are no triplets
            raise ValueError(f"eager={tf.config.eager} for {n_atoms} atoms")
        if z_first == 2:  # He: the model raises, the worker stays up
            raise ValueError("model error")
        if z_first == 3:  # Li: the worker crashes
            os._exit(3)
        if z_first == 4:  # Be: a garbage reply, then the worker hangs
            reply_channel = sys.modules["__main__"].reply_channel
            reply_channel.write(f"pid {os.getpid()}\\n")
            reply_channel.flush()
            time.sleep(30)
        self.results = {  # m3gnet's 3x3 stress tensor in GPa
            "energy": -1.5 * n_atoms,
            "forces": np.full((n_atoms, 3), 0.1),
            "stress": np.eye(3) * 160.21766208 * self.stress_weight,
        }
"""
TF_WORKER = f"{ROOT}/models/m3gnet/tf_worker.py"


@pytest.fixture
def stub_m3gnet(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[int, int]:
    """Stub tensorflow and m3gnet (with package metadata) on the worker's path and
    return a fresh hpc.worker_max_rss.
    """
    (tmp_path / "m3gnet").mkdir()
    (tmp_path / "m3gnet" / "__init__.py").write_text("")
    (tmp_path / "m3gnet" / "models.py").write_text(STUB_M3GNET)
    (tmp_path / "tensorflow.py").write_text(STUB_TENSORFLOW)
    for name, version in (
        ("m3gnet", "0.2.4"),
        ("tensorflow", "2.15.1"),
        ("keras", "2.15"),
    ):
        (dist_info := tmp_path / f"{name}-{version}.dist-info").mkdir()
        (dist_info / "METADATA").write_text(f"Name: {name}\nVersion: {version}\n")
    monkeypatch.setenv("PYTHONPATH", str(tmp_path))
    monkeypatch.setenv("OMP_NUM_THREADS", "3")
    monkeypatch.delenv("TF_NUM_INTRAOP_THREADS", raising=False)
    monkeypatch.setattr(hpc, "worker_max_rss", worker_max_rss := {})
    return worker_max_rss


def test_tf_worker_protocol_errors_crash_and_startup(
    stub_m3gnet: dict[int, int], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Real tf_worker.py on a stub m3gnet: replies, eager only without triplets,
    model errors, respawn, bad start, and run provenance from the worker process.
    """
    calc = calculators.WorkerCalculator([sys.executable, TF_WORKER])
    atoms = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]], cell=[5] * 3, pbc=True)
    atoms.calc = calc
    assert atoms.get_potential_energy() == -3.0
    np.testing.assert_array_equal(atoms.get_forces(), [[0.1] * 3] * 2)
    # 3x3 GPa tensor -> Voigt eV/A^3
    np.testing.assert_allclose(atoms.get_stress(), [1] * 3 + [0] * 3, rtol=1e-15)
    # zero-triplet dimer above ran eagerly; a structure with triplets is back in graph
    # mode, and the next dimer eager again
    for n_atoms in (3, 2):
        positions = [[0, 0, 0.8 * idx] for idx in range(n_atoms)]
        chain = Atoms(f"H{n_atoms}", positions=positions, cell=[5] * 3, pbc=True)
        chain.calc = calc
        assert chain.get_potential_energy() == -1.5 * n_atoms
    for symbol, match in (
        ("He", "model worker: ValueError: model error"),
        ("Li", "exited with code 3"),
    ):
        other = Atoms(f"{symbol}2", positions=[[0, 0, 0], [0, 0, 1]], cell=[5] * 3)
        other.calc = calc
        with pytest.raises(RuntimeError, match=match):
            other.get_potential_energy()
        first_worker = calc.worker
        atoms.rattle(0.01, seed=0)  # serving after a model error, respawned after crash
        assert atoms.get_potential_energy() == -3.0
        assert (calc.worker is first_worker) == (symbol == "He")
    # a worker that can't load fails at construction, not once per structure
    with pytest.raises(RuntimeError, match=r"failed to start \(exit 4\): ''"):
        calculators.WorkerCalculator([sys.executable, "-c", "raise SystemExit(4)"])

    # runtime: backend and versions of the worker, memory peaks include its RSS
    spec = calculators.CalcSpec(lambda device: calc, worker=True)  # noqa: ARG005
    monkeypatch.setitem(calculators.CALCULATORS, "m3gnet", spec)
    _, runtime = calculators.load_calculator_with_runtime("m3gnet")
    worker_versions = {"m3gnet": "0.2.4", "tensorflow": "2.15.1", "keras": "2.15"}
    assert {key: runtime["versions"][f"worker:{key}"] for key in worker_versions} == (
        worker_versions
    )
    assert runtime["versions"]["worker:python"] == sys.version.split()[0]
    assert (runtime["backend"], runtime["device"]) == ("tensorflow", "cpu")
    assert len(stub_m3gnet) == 2  # one entry per worker process (respawned once)
    assert all(rss > 0 for rss in stub_m3gnet.values())
    stub_m3gnet.clear()
    parent_gb = hpc.memory_peaks(runtime, succeeded=True)["max_rss_gb"]
    # the largest worker peak adds to the parent's (a dead worker's smaller one not)
    stub_m3gnet |= {calc.worker.pid: int(5e12), calc.worker.pid + 1: int(1e12)}
    assert hpc.memory_peaks(runtime, succeeded=True)["max_rss_gb"] == pytest.approx(
        parent_gb + 5000,
        abs=0.01,  # the parent's RSS may grow between the calls
    )


@pytest.mark.usefixtures("stub_m3gnet")
def test_worker_kill_and_close_reach_model_process() -> None:
    """Behind a forking launcher (like uv run), a garbage reply kills the hung model
    process (not just the launcher) and the next structure respawns it; dropping the
    calculator stops its worker cleanly.
    """
    calc = calculators.WorkerCalculator(
        ["sh", "-c", f'"{sys.executable}" {TF_WORKER}; :']
    )
    garbage = Atoms("Be2", positions=[[0, 0, 0], [0, 0, 2]], cell=[5] * 3)
    garbage.calc = calc
    first_worker, start = calc.worker, time.perf_counter()
    with pytest.raises(json.JSONDecodeError) as exc_info:
        garbage.get_potential_energy()
    model_pid = int(exc_info.value.doc.split()[1])
    del exc_info  # its traceback holds calc
    assert first_worker.returncode is not None
    assert first_worker.stdout is not None
    assert first_worker.stdout.closed
    while time.perf_counter() - start < 10:  # the orphan gets reaped by init
        try:
            os.kill(model_pid, 0)
        except ProcessLookupError:
            break
        time.sleep(0.05)
    else:
        pytest.fail(f"model process {model_pid} survived the kill")
    assert time.perf_counter() - start < 10  # not waiting out the hung model process

    atoms = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]], cell=[5] * 3, pbc=True)
    atoms.calc = calc
    assert atoms.get_potential_energy() == -3.0
    assert calc.worker is not first_worker
    worker = calc.worker
    atoms.calc = garbage.calc = None
    del calc
    gc.collect()
    assert worker.returncode == 0  # exited on stdin EOF, not killed
    assert worker.stdout is not None
    assert worker.stdout.closed


def test_project_backed_yaml_deps_match_install_project() -> None:
    """Provenance pins must match the authoritative project (no silent drift)."""
    for model_key, calc_spec in CALCULATORS.items():
        if not calc_spec.project:
            continue
        pyproject_path = f"{ROOT}/{calc_spec.project}/pyproject.toml"
        assert os.path.isfile(pyproject_path), model_key
        with open(pyproject_path, mode="rb") as file:
            pyproject = tomllib.load(file)
        project_deps = {
            *pyproject.get("project", {}).get("dependencies", []),
            *pyproject.get("tool", {}).get("uv", {}).get("override-dependencies", []),
        }
        # ingest emulates linux/amd64 for every project env (scripts/ingest_model.py)
        x86_only = ["sys_platform == 'linux' and platform_machine == 'x86_64'"]
        assert pyproject["tool"]["uv"]["environments"] == x86_only, model_key
        missing = [dep for dep in calc_spec.deps if dep not in project_deps]
        assert not missing, (
            f"{model_key}: YAML environment.dependencies {missing} are not in "
            f"{calc_spec.project}; keep display pins identical to the install project"
        )


def test_checkpoint_specs_accept_declared_overrides() -> None:
    """Managed/required checkpoints are a required factory arg (no inner download)."""
    for model_key, calc_spec in CALCULATORS.items():
        if calc_spec.auto_checkpoint or calc_spec.requires_checkpoint:
            params = inspect.signature(calc_spec.make_calc).parameters
            assert "checkpoint" in params, model_key
            assert params["checkpoint"].default is inspect.Parameter.empty, model_key


def test_corrected_model_factory_contracts() -> None:
    """Registry factories retain model variants, modalities, and dtype support."""
    expected_closure_values = {
        "orb_v3": ("variant", "orb-v3-conservative-inf-mpa"),
        "sevennet_mf_ompa": ("modal", "mpa"),
        "alphanet_v1_mptrj": ("config_url", "/pretrained/MPtrj/mp.json"),
    }
    for model_key, (field_name, expected) in expected_closure_values.items():
        value = inspect.getclosurevars(CALCULATORS[model_key].make_calc).nonlocals[
            field_name
        ]
        assert value == expected or str(value).endswith(expected)
    assert "orb-v3-conservative-inf-mpa" in Model["orb_v3"].metadata["checkpoint_url"]
    # TACE's OEQ/AOTI export needs torch>=2.11, so TACE factories may only accelerate
    # when their YAML pins a new enough torch (older pins must stay eager)
    tace_keys = [
        key
        for key in CALCULATORS
        if getattr(CALCULATORS[key].make_calc, "__qualname__", "").startswith("_tace.")
    ]
    assert len(tace_keys) >= 2, tace_keys
    for model_key in tace_keys:
        calc_spec = CALCULATORS[model_key]
        accelerate = inspect.getclosurevars(calc_spec.make_calc).nonlocals["accelerate"]
        torch_pin = next(
            Requirement(dep) for dep in calc_spec.deps if dep.startswith("torch==")
        )
        torch_version = Version(next(iter(torch_pin.specifier)).version)
        assert accelerate is (torch_version >= Version("2.11")), model_key


def test_alphanet_factory_honors_requested_dtype(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """AlphaNet maps the runner dtype to its calculator precision."""

    class FakeConfig:
        """Minimal AlphaNet config loader."""

        def from_json(self, path: str) -> dict[str, str]:
            """Return the downloaded config path."""
            return {"path": path}

    config_module = ModuleType("alphanet.config")
    config_module.__dict__["All_Config"] = FakeConfig
    calculator_module = ModuleType("alphanet.infer.calc")
    calculator_module.__dict__["AlphaNetCalculator"] = SimpleNamespace
    for module_name, module in {
        "alphanet.config": config_module,
        "alphanet.infer.calc": calculator_module,
    }.items():
        monkeypatch.setitem(sys.modules, module_name, module)

    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", str(tmp_path))
    config_url = "https://example.com/config.json"
    config_hash = hashlib.sha256(config_url.encode()).hexdigest()[:12]
    (tmp_path / f"fake-config-{config_hash}.json").write_text("{}", encoding="utf-8")
    factory = calculators._alphanet("fake", config_url)  # noqa: SLF001
    calculator = factory(
        "cpu", dtype="float64", checkpoint=str(tmp_path / "model.ckpt")
    )
    assert vars(calculator)["precision"] == "64"


@pytest.mark.parametrize("device", ["cpu", "cuda", "cuda:1"])
def test_prophet_factory_honors_requested_device(
    device: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Prophet receives the requested device before allocating its model."""
    constructor = Mock()
    monkeypatch.setitem(
        sys.modules, "prophet", SimpleNamespace(KairosCalculator=constructor)
    )
    checkpoint = "model.pt"
    calc = CALCULATORS["prophet_oame_mbd"].make_calc(device, checkpoint=checkpoint)
    constructor.assert_called_once_with(
        model_path=checkpoint,
        use_kernel=device.startswith("cuda"),
        use_compile=False,
        device=device,
    )
    assert calc is constructor.return_value


def test_pet_factory_casts_exported_model(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """PET casts the loaded model and advertises the requested dtype."""
    captured: dict[str, object] = {}
    model_capabilities = SimpleNamespace(dtype="float32")
    float64_dtype = object()

    def cast_model(**kwargs: object) -> SimpleNamespace:
        """Capture the requested torch dtype and device."""
        captured.update(kwargs)
        return fake_model

    fake_model = SimpleNamespace(capabilities=lambda: model_capabilities, to=cast_model)

    torch_module = ModuleType("torch")
    torch_module.__dict__.update(float32=object(), float64=float64_dtype)
    metatomic_torch_module = ModuleType("metatomic.torch")
    metatomic_torch_module.__dict__["load_atomistic_model"] = lambda _path: fake_model
    calculator_module = ModuleType("metatomic.torch.ase_calculator")
    calculator_module.__dict__["MetatomicCalculator"] = lambda _model, **_kwargs: (
        SimpleNamespace()
    )
    for module_name, module in {
        "torch": torch_module,
        "metatomic": ModuleType("metatomic"),
        "metatomic.torch": metatomic_torch_module,
        "metatomic.torch.ase_calculator": calculator_module,
    }.items():
        monkeypatch.setitem(sys.modules, module_name, module)

    # Stand in for the separately tested export cache.
    monkeypatch.setattr(
        calculators, "_run_to_atomic_output", lambda *_args, **_kwargs: None
    )
    calculators._pet(  # noqa: SLF001
        "cpu", dtype="float64", checkpoint=str(tmp_path / "model.ckpt")
    )
    assert fake_model.capabilities().dtype == "float64"
    assert captured == {"dtype": float64_dtype, "device": "cpu"}


def test_tace_factory_acceleration_paths(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """TACE exports a cached AOTI package on CUDA; v1 and CPU stay eager."""
    calc_calls: list[tuple[str, dict[str, object]]] = []
    export_calls: list[tuple[list[str], str, dict[str, str]]] = []
    ase_module = ModuleType("tace.interface.ase")
    ase_module.__dict__["TACEAseCalc"] = lambda model, **kwargs: (
        calc_calls.append((model, kwargs)) or SimpleNamespace()
    )
    torch_module = ModuleType("torch")
    torch_module.__dict__["cuda"] = SimpleNamespace(
        get_device_capability=lambda _device: (8, 9)
    )
    for module_name, module in {
        "tace": ModuleType("tace"),
        "tace.interface": ModuleType("tace.interface"),
        "tace.interface.ase": ase_module,
        "torch": torch_module,
    }.items():
        monkeypatch.setitem(sys.modules, module_name, module)

    accel_flags = {"TACE_USE_OEQ": "1", "TACE_USE_COMPILE": "1"}
    for flag in accel_flags:
        monkeypatch.delenv(flag, raising=False)
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", str(tmp_path))
    monkeypatch.setattr(
        calculators,
        "_run_to_atomic_output",
        lambda command, dest, **kwargs: export_calls.append(
            (list(command), dest, dict(kwargs["env_overrides"]))
        ),
    )
    checkpoint = str(tmp_path / "model.pt")
    Path(checkpoint).write_bytes(b"checkpoint")

    calc = calculators._tace("tace_oam_l")("cuda", checkpoint=checkpoint)  # noqa: SLF001
    # the enabled acceleration paths are recorded as cost labels
    assert getattr(calc, calculators.ACCELERATION_ATTR) == (
        "openequivariance",
        "torch_aot_inductor",
    )

    compiled = f"{tmp_path}/tace_oam_l-{HOST}-cuda-sm89-oeq-aoti.pt2"
    command, dest, env_overrides = export_calls[0]
    assert command[:3] == [sys.executable, "-m", "tace.scripts.export_eval"]
    assert command[-4:] == ["--backend", "aoti", "--device", "cuda"]
    assert (dest, env_overrides) == (compiled, accel_flags)
    # TACE never unsets these, so leaking them would accelerate later eager calcs
    assert accel_flags.keys().isdisjoint(os.environ)
    accelerated = {"device": "cuda", "enable_oeq": True, "enable_compile": True}
    assert calc_calls == [(compiled, accelerated)]

    # a pre-compiled .pt2 and both eager paths (v1, CPU) skip the export
    packaged = str(tmp_path / "ready.pt2")
    Path(packaged).write_bytes(b"package")
    calculators._tace("tace_oam_l")("cuda", checkpoint=packaged)  # noqa: SLF001
    calculators._tace("tace_v1_oam_m", accelerate=False)(  # noqa: SLF001
        "cuda", checkpoint=checkpoint
    )
    eager = calculators._tace("tace_oam_l")("cpu", checkpoint=checkpoint)  # noqa: SLF001
    assert not hasattr(eager, calculators.ACCELERATION_ATTR)
    assert len(export_calls) == 1
    assert calc_calls[1:] == [
        (packaged, accelerated),
        (checkpoint, {"device": "cuda"}),
        (checkpoint, {"device": "cpu"}),
    ]


@pytest.mark.parametrize(
    "model_key", ["sevennet_0", "sevennet_l3i5", "sevennet_omni_i12"]
)
def test_named_sevennet_models_keep_package_managed_checkpoints(model_key: str) -> None:
    """Name-based SevenNet loaders must not be replaced by registry downloads."""
    assert not CALCULATORS[model_key].auto_checkpoint


@pytest.mark.parametrize(
    ("find_models", "model_file"),
    [
        (calculators._deepmd_model_paths, "nested/model.pth"),  # noqa: SLF001
        (calculators._alignn_model_dirs, "nested/best_model.pt"),  # noqa: SLF001
    ],
)
def test_archive_extraction_replaces_invalid_cache(
    tmp_path: Path, find_models: Callable[[str], list[str]], model_file: str
) -> None:
    """Extraction refuses folders it did not create, replaces its own stale caches,
    reuses a matching one, re-extracts a changed archive and rejects members escaping
    the extraction directory.
    """
    archive_path = tmp_path / "model.zip"

    def write_archive(weights: bytes) -> None:
        with zipfile.ZipFile(archive_path, mode="w") as archive:
            archive.writestr(model_file, weights)
            archive.writestr("nested/config.json", b"{}")

    write_archive(b"weights")
    extract_dir = tmp_path / "model-extracted"
    (extract_dir / "stale").mkdir(parents=True)
    for name in ("stale.pb", "stale/config.json", "stale/best_model.pt"):
        (extract_dir / name).write_bytes(b"stale")

    extract = calculators._extract_single_model  # noqa: SLF001
    for unmarked_dir in (extract_dir, tmp_path / "model-extracted.tmp"):
        (unmarked_dir / "user-file").parent.mkdir(exist_ok=True)
        (unmarked_dir / "user-file").write_bytes(b"keep")
        with pytest.raises(ValueError, match="Refusing to replace"):
            extract(str(archive_path), find_models)
        assert (unmarked_dir / "user-file").read_bytes() == b"keep"
        (unmarked_dir / "user-file").unlink()
        if unmarked_dir != extract_dir:
            unmarked_dir.rmdir()
    # an empty leftover temporary folder (run stopped before marking it) is cleared
    (tmp_path / "model-extracted.tmp").mkdir()
    (extract_dir / ".archive-stat").write_text("old archive")
    model_path = extract(str(archive_path), find_models)

    # finders join with "/" but the extractor returns OS-normalized paths
    assert [os.path.normpath(path) for path in find_models(str(extract_dir))] == [
        model_path
    ]
    assert (extract_dir / model_file).read_bytes() == b"weights"
    sentinel = extract_dir / "sentinel"
    sentinel.touch()
    assert extract(str(archive_path), find_models) == model_path
    assert sentinel.is_file()  # unchanged archive: cache hit, no re-extraction
    write_archive(b"updated weights")
    assert extract(str(archive_path), find_models) == model_path
    assert (extract_dir / model_file).read_bytes() == b"updated weights"
    assert not sentinel.exists()

    with zipfile.ZipFile(archive_path, mode="w") as archive:
        archive.writestr("../evil", b"escape")
    with pytest.raises(ValueError, match=r"Unsafe path '\.\./evil'"):
        extract(str(archive_path), find_models)
    assert not (tmp_path.parent / "evil").exists()


@pytest.mark.parametrize(
    ("model_key", "eager"), [("nequip_oam_l_0_1", False), ("nequip_oam_xl_0_1", True)]
)
def test_nequip_factory_load_path(
    model_key: str, eager: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    """NequIP/Allegro load AOTI .nequip.pt2s, except eager NequIP-OAM-XL (SIGFPEs)."""
    compile_stub = Mock()
    compiled_loader, eager_loader = Mock(return_value=EMT()), Mock(return_value=EMT())
    nequip_ase = ModuleType("nequip.integrations.ase")
    nequip_ase.NequIPCalculator = SimpleNamespace(  # ty: ignore[missing-attribute]
        from_compiled_model=compiled_loader, _from_saved_model=eager_loader
    )
    for name in ("nequip", "nequip.integrations"):
        monkeypatch.setitem(sys.modules, name, ModuleType(name))
    monkeypatch.setitem(sys.modules, "nequip.integrations.ase", nequip_ase)
    torch = SimpleNamespace(
        device=lambda name: SimpleNamespace(type=name.split(":")[0]),
        cuda=SimpleNamespace(get_device_capability=lambda _device: (9, 0)),
    )
    monkeypatch.setitem(sys.modules, "torch", torch)
    monkeypatch.setattr(calculators, "_run_to_atomic_output", compile_stub)

    calc = CALCULATORS[model_key].make_calc("cuda")
    if eager:
        compile_stub.assert_not_called()
        (registry,), kwargs = eager_loader.call_args
        assert registry.startswith("nequip.net:mir-group/")
        assert kwargs == {"device": "cuda", "compile_mode": "eager"}
        assert not hasattr(calc, calculators.ACCELERATION_ATTR)
        return
    (command, output_path), compile_kwargs = compile_stub.call_args
    assert command[command.index("--mode") + 1] == "aotinductor"
    # AOTI kernels are arch- and torch-specific, so both key the cached package
    assert output_path.endswith(f"{model_key}-{HOST}-cuda-sm90.nequip.pt2")
    assert compile_kwargs["tool_packages"] == ("nequip", "torch")
    compiled_loader.assert_called_once_with(compile_path=output_path, device="cuda")
    assert getattr(calc, calculators.ACCELERATION_ATTR) == ("torch_aot_inductor",)


@pytest.mark.parametrize("model_key", ["dpa_4_0_1_pro_mptrj", "dpa_4_0_pro_mptrj"])
def test_dpa_4_0_checkpoint_loading(
    monkeypatch: pytest.MonkeyPatch, model_key: str
) -> None:
    """DPA-4.0.1 loads its .pt eagerly (the frozen .pt2 breaks on isolated dimers);
    DPA-4.0 freezes it on that device to a .pt2 cached per OS, arch and device.
    """
    deepmd_calculator = ModuleType("deepmd.calculator")
    deepmd_calculator.DP = Mock(return_value=EMT())  # ty: ignore[missing-attribute]
    monkeypatch.setitem(sys.modules, "deepmd", ModuleType("deepmd"))
    monkeypatch.setitem(sys.modules, "deepmd.calculator", deepmd_calculator)
    freeze = Mock()
    monkeypatch.setattr(calculators, "_run_to_atomic_output", freeze)

    spec = CALCULATORS[model_key]
    assert isinstance(spec.make_calc("cpu", checkpoint="/ckpt/dpa.pt"), EMT)
    if model_key == "dpa_4_0_1_pro_mptrj":
        freeze.assert_not_called()
        deepmd_calculator.DP.assert_called_once_with("/ckpt/dpa.pt")
        return
    frozen = f"/ckpt/dpa-frozen-{HOST}-cpu.pt2"
    assert freeze.call_args.args[1] == frozen
    assert freeze.call_args.kwargs["env_overrides"] == {"DEVICE": "cpu"}
    deepmd_calculator.DP.assert_called_once_with(frozen)


def test_atomic_command_output_recovers_after_timeout(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Timed-out compilers leave no accepted partial cache and can retry."""
    destination = tmp_path / "fresh" / "compiled.nequip.pth"
    n_calls = 0
    seen_envs: list[dict[str, str] | None] = []

    def run_stub(
        command: list[str],
        *,
        check: bool,
        timeout: float,
        env: dict[str, str] | None,
    ) -> None:
        """Write a partial first result and a complete retry result."""
        nonlocal n_calls
        assert check
        assert timeout == calculators.DERIVED_ARTIFACT_TIMEOUT_SEC
        seen_envs.append(env)
        n_calls += 1
        output_path = next(argument for argument in command if ".tmp." in argument)
        assert output_path.endswith(".nequip.pth")
        assert Path(output_path).parent == destination.parent
        Path(output_path).write_bytes(b"partial" if n_calls == 1 else b"complete")
        if n_calls == 1:
            raise subprocess.TimeoutExpired(command, timeout)

    monkeypatch.setattr(calculators.subprocess, "run", run_stub)
    with pytest.raises(subprocess.TimeoutExpired):
        calculators._run_to_atomic_output(  # noqa: SLF001
            ["nequip-compile", "registry:model", "{output}"], str(destination)
        )
    assert not destination.is_file()

    calculators._run_to_atomic_output(  # noqa: SLF001
        ["nequip-compile", "registry:model", "{output}"], str(destination)
    )
    assert destination.read_bytes() == b"complete"
    calculators._run_to_atomic_output(  # noqa: SLF001
        ["nequip-compile", "registry:model", "{output}"], str(destination)
    )
    assert n_calls == 2

    source = tmp_path / "source.ckpt"
    source.write_bytes(b"version 1")
    command = ["export", str(source), "{output}"]
    calculators._run_to_atomic_output(  # noqa: SLF001
        command, str(destination), source_paths=(str(source),)
    )
    source.write_bytes(b"version 2")
    calculators._run_to_atomic_output(  # noqa: SLF001
        command, str(destination), source_paths=(str(source),)
    )
    assert n_calls == 4

    tool_versions: dict[str, str | None] = {"compiler": "1.0"}

    def version_stub(package: str) -> str:
        """Return the mutable fake compiler version."""
        package_version = tool_versions[package]
        if package_version is None:
            raise calculators.PackageNotFoundError(package)
        return package_version

    monkeypatch.setattr(calculators, "version", version_stub)
    seen_tool_versions: set[str | None] = set()
    for package_version in ("1.0", "1.0", "2.0", None, None):
        tool_versions["compiler"] = package_version
        seen_tool_versions.add(package_version)
        calculators._run_to_atomic_output(  # noqa: SLF001
            command,
            str(destination),
            source_paths=(str(source),),
            tool_packages=("compiler",),
        )
        assert n_calls == 4 + len(seen_tool_versions)

    # uv gives each run a fresh interpreter path, which must not bust the cache
    n_before = n_calls
    for python in ("/uv/run-a/bin/python", "/uv/run-b/bin/python"):
        monkeypatch.setattr(calculators.sys, "executable", python)
        calculators._run_to_atomic_output(  # noqa: SLF001
            [python, "-m", "exporter", "{output}"], str(destination)
        )
    assert n_calls == n_before + 1

    # env_overrides reach only the child process, merged over the inherited env
    assert all(env is None for env in seen_envs)
    source.write_bytes(b"version 3")
    calculators._run_to_atomic_output(  # noqa: SLF001
        command, str(destination), source_paths=(str(source),), env_overrides={"X": "1"}
    )
    assert seen_envs[-1] == {**os.environ, "X": "1"}
    assert "X" not in os.environ


@pytest.mark.parametrize(
    ("url", "resolved_url"),
    [
        ("https://example.com/model.ckpt", "https://example.com/model.ckpt"),
        (
            "https://huggingface.co/org/model/blob/main/model.ckpt",
            "https://huggingface.co/org/model/resolve/main/model.ckpt",
        ),
        (
            "https://huggingface.co.example.org/blob/model.ckpt",
            "https://huggingface.co.example.org/blob/model.ckpt",
        ),
        (
            "https://github.com/org/model/blob/main/model.ckpt",
            "https://github.com/org/model/raw/main/model.ckpt",
        ),
        (
            "https://uni.sciebo.de/s/token?key=abc",
            "https://uni.sciebo.de/s/token/download?key=abc",
        ),
    ],
)
def test_download_checkpoint_replaces_zero_byte_cache(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    url: str,
    resolved_url: str,
) -> None:
    """download_checkpoint redownloads zero-byte cached checkpoint files."""
    from matbench_discovery.remote import fetch

    monkeypatch.setenv("HF_TOKEN", "hf_test")
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", f"{tmp_path}")
    from_ref_mock = classmethod(
        lambda _model_cls, _model_key: SimpleNamespace(metadata={"checkpoint_url": url})
    )
    monkeypatch.setattr(Model, "from_ref", from_ref_mock)

    def download_file_mock(destination_path: str, download_url: str) -> None:
        """Verify normalized URLs; the shared downloader owns authentication."""
        assert download_url == resolved_url
        Path(destination_path).write_bytes(b"checkpoint")

    monkeypatch.setattr(fetch, "download_file", download_file_mock)
    url_hash = hashlib.sha256(resolved_url.encode()).hexdigest()[:12]
    dest = tmp_path / f"fake-{url_hash}.ckpt"
    dest.write_bytes(b"")

    actual_path = os.path.normpath(calculators.download_checkpoint("fake", ext=".ckpt"))
    assert actual_path == os.path.normpath(f"{dest}")
    assert dest.read_bytes() == b"checkpoint"


@pytest.mark.parametrize(
    ("model_key", "head", "checkpoint"),
    [
        ("mace_soyo_mptrj", "mptraj", "model.pth"),
        ("mace_soyo_oam", "salexmp", "model.pth"),
        ("mace_soyo_oam", "salexmp", "exported.pt2"),
    ],
)
def test_mace_soyo_exports_per_gpu_arch(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    model_key: str,
    head: str,
    checkpoint: str,
) -> None:
    """A .pth checkpoint exports to a per-arch AOTI package; a .pt2 loads as is."""
    calc_cls, exporter = Mock(return_value=SimpleNamespace()), Mock()
    cuda = SimpleNamespace(get_device_capability=lambda _device: (9, 0))
    torch = SimpleNamespace(
        device=lambda name: SimpleNamespace(type=name.split(":")[0]), cuda=cuda
    )
    monkeypatch.setitem(sys.modules, "torch", torch)
    monkeypatch.setitem(
        sys.modules, "mace_soyo", SimpleNamespace(MACESoyoCalculator=calc_cls)
    )
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", f"{tmp_path}/fresh-cache")
    monkeypatch.setattr(calculators, "_run_to_atomic_output", exporter)
    path = f"{tmp_path}/{checkpoint}"
    with open(path, mode="wb") as file:
        file.write(b"weights")
    make_calc = CALCULATORS[model_key].make_calc

    make_calc("cuda", path)
    kwargs = calc_cls.call_args.kwargs
    assert (kwargs["head"], kwargs["device"], kwargs["use_d3"]) == (head, "cuda", False)
    if checkpoint.endswith(".pt2"):
        exporter.assert_not_called()
        assert kwargs["package_path"] == path
    else:
        command, package = exporter.call_args.args
        assert package == kwargs["package_path"]
        digest = hashlib.sha256(b"weights").hexdigest()[:16]
        assert package.endswith(f"-{digest}-{HOST}-cuda-sm90-fp32.pt2")
        assert command[command.index("--ckpt-path") + 1] == path
        assert os.path.isfile(command[command.index("--structure-file") + 1])
    with pytest.raises(ValueError, match="requires CUDA"):
        make_calc("cpu", path)


class _FakeMenaCalc(Calculator):
    """MenaCalculator stub: energy depends on info charge, stress only when periodic,
    results replaced on every call like the real one.
    """

    implemented_properties: list[str] = [  # noqa: RUF012
        "energy",
        "free_energy",
        "forces",
        "stress",
    ]
    from_checkpoint_kwargs: dict[str, object] = {}  # noqa: RUF012

    def __init__(self) -> None:
        """Track seen u_flags and the charge of the last evaluation."""
        super().__init__()
        self.u_flags: list[int] = []
        self.last_charge: int | None = None

    @classmethod
    def from_checkpoint(cls, checkpoint: str, **kwargs: object) -> _FakeMenaCalc:
        """Record the load arguments and build the (sub)class like the real one."""
        cls.from_checkpoint_kwargs = {"checkpoint": checkpoint, **kwargs}
        return cls()

    def check_state(self, atoms: Atoms, tol: float = 1e-15) -> list[str]:
        """Also invalidate on info charge or u_flag changes (the real one keys its
        cache on u_flag too, so unflagged atoms would never hit the cache).
        """
        changes = super().check_state(atoms, tol=tol)
        old_info = {} if self.atoms is None else self.atoms.info
        if not changes and (
            self.last_charge != atoms.info.get("charge", 0)
            or old_info.get("u_flag") != atoms.info.get("u_flag")
        ):
            changes.append("info")
        return changes

    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: Sequence[str] = ("energy",),
        system_changes: Sequence[str] = (),
    ) -> None:
        """Record u_flag and emit charge-dependent energy (plus stress if periodic)."""
        super().calculate(atoms, properties, system_changes)
        assert self.atoms is not None
        self.u_flags.append(self.atoms.info["u_flag"])
        self.last_charge = self.atoms.info.get("charge", 0)
        energy = -1.0 - self.last_charge
        self.results = {"energy": energy, "free_energy": energy}
        if self.atoms.pbc.all():
            self.results["stress"] = np.ones(6)


@pytest.fixture
def make_mena(monkeypatch: pytest.MonkeyPatch) -> Callable[[], Calculator]:
    """Stub lam4 so the Mena-LAM-6 factory subclasses _FakeMenaCalc."""
    lam4_calc = ModuleType("lam4.calc")
    lam4_calc.__dict__["MenaCalculator"] = _FakeMenaCalc
    hubbard = ModuleType("lam4.registry.hubbard")
    hubbard.__dict__.update(  # O, F and V, Cr, Mn, Fe, Co, Ni, Mo, W
        MP_HUBBARD_ANIONS=frozenset({8, 9}),
        MP_HUBBARD_METALS=frozenset({23, 24, 25, 26, 27, 28, 42, 74}),
    )
    for name in ("lam4", "lam4.registry"):
        monkeypatch.setitem(sys.modules, name, ModuleType(name))
    monkeypatch.setitem(sys.modules, "lam4.calc", lam4_calc)
    monkeypatch.setitem(sys.modules, "lam4.registry.hubbard", hubbard)
    return lambda: CALCULATORS["mena_lam_6"].make_calc("cpu", checkpoint="ckpt.pt")


@pytest.mark.usefixtures("make_mena")
@pytest.mark.parametrize("device", ["cpu", "cuda", "cuda:1"])
def test_mena_lam6_factory_honors_requested_device(device: str) -> None:
    """Mena-LAM-6 loads its checkpoint in strict FP32 with lot='mp' on the device."""
    calc = CALCULATORS["mena_lam_6"].make_calc(device, checkpoint="mena-lam6-v1.pt")
    assert isinstance(calc, _FakeMenaCalc)
    assert type(calc).from_checkpoint_kwargs == {
        "checkpoint": "mena-lam6-v1.pt",
        "device": device,
        "lot": "mp",
        "dtype": "float32",
        "precision": "fp32_ieee",
        "weights": "ema",
        "add_dispersion": False,
        "compile": False,
    }


@pytest.mark.parametrize(
    ("atoms", "expected_u_flag"),
    [
        # FeO stretched to 5 A has no first-shell neighbors but keeps the +U source
        (Atoms("FeO", positions=[[0, 0, 0], [5, 0, 0]], cell=[20] * 3, pbc=True), 1),
        (Atoms("VF3", positions=[[0, 0, 0], [5, 0, 0], [0, 5, 0], [0, 0, 5]]), 1),
        (Atoms("Si2", positions=[[0, 0, 0], [2.35, 0, 0]], cell=[5] * 3, pbc=True), 0),
        (Atoms("Fe2", positions=[[0, 0, 0], [2.5, 0, 0]], cell=[5] * 3, pbc=True), 0),
        (Atoms("MgO", positions=[[0, 0, 0], [2.1, 0, 0]], cell=[5] * 3, pbc=True), 0),
    ],
)
def test_mena_lam6_routes_mp2020_u_flag_by_composition(
    atoms: Atoms, expected_u_flag: int, make_mena: Callable[[], Calculator]
) -> None:
    """u_flag follows the MP2020 composition rule without mutating the input atoms."""
    atoms.calc = calc = make_mena()
    assert atoms.get_potential_energy() == -1.0
    assert calc.u_flags == [expected_u_flag]
    assert "u_flag" not in atoms.info


def test_mena_lam6_cache_follows_info_changes(
    make_mena: Callable[[], Calculator],
) -> None:
    """check_state sees the u_flag copy, so unchanged atoms stay cached and info
    changes still invalidate.
    """
    mol = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]], info={"charge": 0})
    mol.calc = calc = make_mena()
    assert mol.get_potential_energy() == mol.get_potential_energy() == -1.0
    mol.info["charge"] = 1
    assert mol.get_potential_energy() == -2.0
    assert calc.u_flags == [0, 0]  # one evaluation per state


def _fused_tp(*_args: object, **kwargs: object) -> dict[str, object]:
    """Stand-in for cuequivariance_jax.segmented_polynomial echoing its kwargs."""
    return kwargs


class _FakeRaceEvaluator:
    """Stand-in for race_v2's RaceEvaluator recording what the calculator passes it."""

    dtype = np.float64
    n_edges = 40

    def __init__(self, _checkpoint_path: str, max_graphs: int) -> None:
        self.env = {
            key: os.environ.get(key)
            for key in ("BAM_CORE_EXCLUSION", "BAM_PREDICT_X64")
        }
        self.max_graphs, self.shapes, self.tp_calls = max_graphs, [], []

    def prepare_fn(self) -> Callable[[Atoms], dict[str, object]]:
        def prepare(atoms: Atoms) -> dict[str, object]:
            if 118 in atoms.numbers:
                raise KeyError(118)
            return {"n_node": [len(atoms)], "n_edge": [self.n_edges], "numbers": 0}

        return prepare

    def _step(self, batch: tuple[object, int, int]) -> None:
        self.shapes.append(batch[1:])
        self.tp_calls.append(sys.modules["cuequivariance_jax"].segmented_polynomial)

    def collect(self, _outputs: tuple[object, list[object]]) -> list[tuple]:
        return [(-1.5, np.full((2, 3), 2.0), np.full(6, 3.0))]


@pytest.fixture
def make_race_v2(monkeypatch: pytest.MonkeyPatch) -> Callable[..., Calculator]:
    """Stub jax, cuequivariance_jax and race_v2 for the RACE v2 factory."""

    def stub(name: str, **attrs: object) -> ModuleType:
        module = ModuleType(name)
        module.__dict__.update(attrs)
        monkeypatch.setitem(sys.modules, name, module)
        return module

    def make(
        device: str = "cpu",
        backend: str = "cpu",
        capability: str = "",
        dce_rule: Callable[..., object] = lambda used_outputs, eqn: (used_outputs, eqn),
        **kwargs: str,
    ) -> Calculator:
        jax_device = SimpleNamespace(compute_capability=capability)
        stub("jax", devices=lambda: [jax_device], default_backend=lambda: backend)
        stub("jax._src")
        partial_eval = stub(
            "jax._src.interpreters.partial_eval", dce_rules={"seg_poly_p": dce_rule}
        )
        stub("jax._src.interpreters", partial_eval=partial_eval)
        stub("cuequivariance_jax", segmented_polynomial=_fused_tp)
        stub("cuequivariance_jax.segmented_polynomials")
        stub(
            "cuequivariance_jax.segmented_polynomials.segmented_polynomial",
            segmented_polynomial_p="seg_poly_p",
        )
        for name in ("race_v2", "race_v2.data", "race_v2.inference"):
            stub(name)
        stub(
            "race_v2.data.loaders",
            fixed_collate_fn=lambda graphs, _max_graphs, *shape: (graphs, *shape),
        )
        stub("race_v2.data.stream_data", _cast=lambda d, _: d, _to_graph=lambda d: d)
        stub(
            "race_v2.inference.relax_batched",
            RaceEvaluator=_FakeRaceEvaluator,
            _rung=lambda n_edges, base: ("rung", n_edges, base),
        )
        stub("race_v2.inference.predict", DEFAULT_CORE_EXCLUSION={"H-H": 0.5})
        return CALCULATORS["race_v2_1_9m_oam_replay"].make_calc(
            device, checkpoint="race.pkl", **kwargs
        )

    for name in ("BAM_CORE_EXCLUSION", "RACE_V2_TP_METHOD", "RACE_V2_PAD"):
        monkeypatch.delenv(name, raising=False)
    for name in ("BAM_PREDICT_X64", "BAM_NEIGHBORS", "XLA_PYTHON_CLIENT_PREALLOCATE"):
        monkeypatch.setenv(name, "")  # restored after the factory sets them
    return make


@pytest.mark.parametrize(
    ("backend", "capability", "tp_method", "naive", "flags"),
    [
        ("cpu", "", "", True, ()),
        ("gpu", "7.0", "", True, ()),  # V100: no fused kernel
        ("gpu", "8.0", "", False, ("cuequivariance",)),  # A100 (the κ runs)
        ("gpu", "12.0", "", False, ("cuequivariance",)),
        ("gpu", "gfx90a", "", True, ()),  # ROCm
        ("gpu", "9.0", "naive", True, ()),
    ],
)
def test_race_v2_factory(
    backend: str,
    capability: str,
    tp_method: str,
    naive: bool,
    flags: tuple[str, ...],
    make_race_v2: Callable[..., Calculator],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """float64 + default core exclusion, pure-JAX tensor products off Ampere+ GPUs."""
    monkeypatch.setenv("RACE_V2_TP_METHOD", tp_method)
    atoms = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]], cell=[5] * 3, pbc=True)
    atoms.calc = calc = make_race_v2(backend=backend, capability=capability)
    assert atoms.get_potential_energy() == -1.5
    np.testing.assert_array_equal(atoms.get_forces(), np.full((2, 3), 2.0))
    np.testing.assert_array_equal(atoms.get_stress(), np.full(6, 3.0))
    assert calc.evaluator.env == {
        "BAM_CORE_EXCLUSION": '{"H-H": 0.5}',
        "BAM_PREDICT_X64": "1",
    }
    assert "BAM_CORE_EXCLUSION" not in os.environ  # exported only while building
    [tp_in_call] = calc.evaluator.tp_calls
    assert (tp_in_call is not _fused_tp) == naive
    if naive:
        assert tp_in_call(method="uniform_1d") == {"method": "naive"}
    assert getattr(calc, calculators.ACCELERATION_ATTR) == flags


@pytest.mark.parametrize(
    ("pad", "n_atoms", "edge_counts", "expected_shapes"),
    [
        ("", 2, [40], [(16, ("rung", 40, 1024))]),
        ("", 16, [40], [(32, ("rung", 40, 1024))]),  # race_v2 needs a spare node
        ("tight", 2, [40, 30, 600], [(16, 512), (16, 512), (16, 1024)]),  # regrows
    ],
)
def test_race_v2_padded_shapes(
    pad: str,
    n_atoms: int,
    edge_counts: list[int],
    expected_shapes: list[tuple[int, object]],
    make_race_v2: Callable[..., Calculator],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Ladder shapes by default, tight shapes per atom count that only grow."""
    monkeypatch.setenv("RACE_V2_PAD", pad)
    calc = make_race_v2()
    positions = np.outer(range(n_atoms), [1, 0, 0])
    atoms = Atoms(f"H{n_atoms}", positions=positions, cell=[40] * 3, pbc=True)
    for n_edges in edge_counts:
        calc.evaluator.n_edges = n_edges
        calc.calculate(atoms)
    assert calc.evaluator.shapes == expected_shapes
    assert getattr(calc, calculators.ACCELERATION_ATTR) == (
        ("tight_padding",) if pad else ()
    )


@pytest.mark.parametrize("n_params", [2, 3])
def test_race_v2_dce_rule_shim(
    n_params: int, make_race_v2: Callable[..., Calculator]
) -> None:
    """A 2-arg cuequivariance DCE rule is adapted to jax 0.12's 3-arg call only."""
    rule = (
        (lambda used_outputs, eqn: (used_outputs, eqn))
        if n_params == 2
        else (lambda _used_outputs, live_inputs, _eqn: (live_inputs,))
    )
    make_race_v2(dce_rule=rule)
    [registered] = sys.modules["jax._src.interpreters.partial_eval"].dce_rules.values()
    assert (registered is rule) == (n_params == 3)
    assert registered("used", "live", "eqn") == (
        ("used", "eqn") if n_params == 2 else ("live",)
    )


def test_race_v2_rejects_fused_after_pure_jax_calculator(
    make_race_v2: Callable[..., Calculator], monkeypatch: pytest.MonkeyPatch
) -> None:
    """A fused calculator after a pure-JAX one in the same process fails fast."""
    make_race_v2()  # CPU: swaps the pure-JAX tensor product in process-wide
    naive_tp = sys.modules["cuequivariance_jax"].segmented_polynomial
    make_calc = CALCULATORS["race_v2_1_9m_oam_replay"].make_calc
    make_calc("cpu", checkpoint="race.pkl")  # a second pure-JAX one doesn't re-wrap
    assert sys.modules["cuequivariance_jax"].segmented_polynomial is naive_tp
    monkeypatch.setenv("RACE_V2_TP_METHOD", "uniform_1d")
    with pytest.raises(ValueError, match="pure-JAX RACE v2 calculator already runs"):
        make_calc("cpu", checkpoint="race.pkl")


def test_race_v2_factory_keeps_caller_core_exclusion(
    make_race_v2: Callable[..., Calculator], monkeypatch: pytest.MonkeyPatch
) -> None:
    """A caller's BAM_CORE_EXCLUSION wins over the package default."""
    monkeypatch.setenv("BAM_CORE_EXCLUSION", "{}")
    assert make_race_v2().evaluator.env["BAM_CORE_EXCLUSION"] == "{}"
    assert os.environ["BAM_CORE_EXCLUSION"] == "{}"


@pytest.mark.parametrize(
    ("kwargs", "env", "match"),
    [
        ({"dtype": "float32"}, {}, "float64 only"),
        ({"device": "cuda", "backend": "cpu"}, {}, "JAX runs on 'cpu'"),
        ({}, {"RACE_V2_TP_METHOD": "fused"}, "must be naive or uniform_1d"),
    ],
)
def test_race_v2_factory_rejects_bad_setups(
    kwargs: dict[str, str],
    env: dict[str, str],
    match: str,
    make_race_v2: Callable[..., Calculator],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """float32, CUDA without a JAX GPU backend and unknown TP methods fail fast."""
    for key, value in env.items():
        monkeypatch.setenv(key, value)
    with pytest.raises(ValueError, match=match):
        make_race_v2(**kwargs)


@pytest.mark.parametrize(
    ("atoms", "match"),
    [
        (Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]]), "fully periodic"),
        (Atoms("H2", cell=[5] * 3, pbc=[True, True, False]), "fully periodic"),
        (Atoms("HOg", cell=[5] * 3, pbc=True, positions=[[0] * 3, [1] * 3]), "Z=118"),
    ],
)
def test_race_v2_rejects_unsupported_structures(
    atoms: Atoms, match: str, make_race_v2: Callable[..., Calculator]
) -> None:
    """Partially periodic cells and unknown elements raise clear ValueErrors."""
    atoms.calc = make_race_v2()
    with pytest.raises(ValueError, match=match):
        atoms.get_potential_energy()


@pytest.fixture
def ilmlip_stub(monkeypatch: pytest.MonkeyPatch) -> Mock:
    """Stub ilmlip.load_calculator: tests set the calculator it returns, tagged with
    the engine and kernels it runs, like ilmlip's calculators.
    """
    loader = Mock()
    monkeypatch.setitem(sys.modules, "ilmlip", SimpleNamespace(load_calculator=loader))
    return loader


@pytest.mark.parametrize(
    ("device", "dtype", "engine_kwargs", "loaded"),
    [
        ("cpu", "float32", {"engine": "cpp"}, ("cpp", "cpu")),
        ("cuda", "float32", {"engine": "jax", "kernels": "fused"}, ("jax", "fused")),
        ("cuda", "float64", {"engine": "jax", "kernels": "fused"}, ("jax", "fused")),
        # silent fallbacks at load time to another engine or to XLA kernels raise
        ("cpu", "float64", {"engine": "cpp"}, ("torch", "cpu")),
        ("cuda", "float64", {"engine": "jax", "kernels": "fused"}, ("jax", "xla")),
        ("cuda", "float64", {"engine": "jax", "kernels": "fused"}, ("torch", "cpu")),
    ],
)
def test_ilmlip_engine_and_dtype_routing(
    ilmlip_stub: Mock,
    device: str,
    dtype: str,
    engine_kwargs: dict[str, str],
    loaded: tuple[str, str],
) -> None:
    """CPU runs the C++ engine, CUDA the JAX engine with fused cuEquivariance
    kernels (recorded as acceleration), both in the requested dtype; a fallback raises.
    """
    ilmlip_stub.return_value = calc = EMT()
    calc.engine, calc.kernels = loaded  # ty: ignore[missing-attribute]
    if loaded[0] == engine_kwargs["engine"] and loaded[1] in ("cpu", "fused"):
        calc = calculators._ilmlip(device, checkpoint="/ckpt/s.pt", dtype=dtype)  # noqa: SLF001
        expected = ("cuequivariance",) if device == "cuda" else None
        assert getattr(calc, calculators.ACCELERATION_ATTR, None) == expected
    else:
        with pytest.raises(RuntimeError, match=f"fell back to the {loaded[0]} engine"):
            calculators._ilmlip(device, checkpoint="/ckpt/s.pt", dtype=dtype)  # noqa: SLF001
    ilmlip_stub.assert_called_once_with(
        "/ckpt/s.pt", device=device, dtype=dtype, **engine_kwargs
    )


def test_ilmlip_guarded_calculate(ilmlip_stub: Mock) -> None:
    """Calculations match the wrapped model; a cell collapsed below
    ILMLIP_MIN_VOLUME per atom raises, and fused kernels switching to XLA mid-run
    (as ilmlip's JaxCalculator does on a compile failure) exit past the runners'
    per-structure except Exception and leave no results.
    """
    from ase.build import bulk

    class SwitchingEMT(EMT):
        switch = False

        def calculate(self, *args: object, **kwargs: object) -> None:
            super().calculate(*args, **kwargs)  # ty: ignore[invalid-argument-type]
            if self.switch:
                self.kernels = "xla"  # ty: ignore[missing-attribute]

    calc = SwitchingEMT()
    calc.engine, calc.kernels = "jax", "fused"  # ty: ignore[missing-attribute]
    ilmlip_stub.return_value = calc
    wrapped = calculators._ilmlip("cuda", checkpoint="/ckpt/s.pt")  # noqa: SLF001

    atoms = bulk("Cu", "fcc", a=3.6)
    atoms.calc = wrapped
    assert atoms.get_potential_energy() == pytest.approx(
        EMT().get_potential_energy(atoms)
    )
    collapsed = bulk("Cu", "fcc", a=1.5)  # 0.84 Å^3 per atom
    collapsed.calc = wrapped
    with pytest.raises(RuntimeError, match=r"cell collapsed to 0\.844 Å"):
        collapsed.get_potential_energy()

    calc.switch = True
    atoms.rattle(seed=0)
    with pytest.raises(SystemExit, match=r"jax engine \(kernels xla\) on cuda mid-run"):
        atoms.get_potential_energy()
    assert wrapped.results == {}
