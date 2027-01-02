"""Tests for calculator registry and checkpoint management."""

import hashlib
import importlib.metadata
import inspect
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
import tomllib
import warnings
import zipfile
from collections.abc import Callable, Sequence
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from types import ModuleType, SimpleNamespace
from typing import Any, override
from unittest.mock import Mock
from urllib.parse import urlsplit

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.emt import EMT
from packaging.requirements import Requirement
from packaging.version import Version

from matbench_discovery import ROOT, calculators, runs
from matbench_discovery.calculators import CALCULATORS, make_calculator
from matbench_discovery.enums import MODELS_DIR, Model
from tests.utils import patch_model_metadata

# OS and CPU arch prefix of compiled-artifact cache names (see _native_target)
HOST = f"{sys.platform}-{platform.machine()}"


def stub_module(
    monkeypatch: pytest.MonkeyPatch, name: str, **attrs: object
) -> ModuleType:
    """Stand in for a model package that isn't installed in the test environment."""
    module = ModuleType(name)
    module.__dict__.update(attrs)
    monkeypatch.setitem(sys.modules, name, module)
    return module


def test_make_calculator(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """EMT loads; explicit dtypes a factory can't honor and unknown refs raise."""
    assert isinstance(make_calculator("emt"), EMT)
    for dtype in ("float64", "float32"):  # float64 too: ORB etc. would ignore it
        with pytest.raises(ValueError, match="emt calculator has no dtype option"):
            make_calculator("emt", dtype=dtype)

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
    mace_mp_0 = Model["mace_mp_0"]
    make_calculator(mace_mp_0, device="cpu")  # dtype=None keeps the factory default
    assert seen_dtype == "float64"
    make_calculator(
        mace_mp_0, device="cpu", dtype="float32", checkpoint=checkpoint_path
    )
    assert seen_dtype == "float32"
    assert seen_checkpoint == os.path.abspath(checkpoint_path)

    def download_checkpoint_stub(model: Model, ext: str | None = None) -> str:
        """Return the local artifact used to test registry-managed downloads."""
        assert model is mace_mp_0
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
    make_calculator(mace_mp_0, device="cpu")
    assert seen_checkpoint == checkpoint_path


@pytest.mark.parametrize(
    ("model_ref", "expected", "model_key"),
    [
        ("emt", "emt", "emt"),
        ("mace_mp_0", Model["mace_mp_0"], "mace-mp-0"),
        ("mace-mp-0", Model["mace_mp_0"], "mace-mp-0"),
        ("chgnet-0.3.0", Model["chgnet_0_3_0"], "chgnet-0.3.0"),
    ],
)
def test_resolve_calculator(
    model_ref: str, expected: calculators.CalcModel, model_key: str
) -> None:
    """CLI refs (enum name or model_key) resolve to the enum, keyed by model_key."""
    model = calculators.resolve_calculator(model_ref, task="md")
    assert model is expected or model == expected == "emt"
    assert calculators.model_key_of(model) == model_key


@pytest.mark.parametrize(
    ("model_ref", "archived_reasons", "match"),
    [
        ("does-not-exist", None, "Unknown model 'does-not-exist'"),
        # a Model without a registered calculator
        ("matris-v050-mptrj", None, "matris_v050_mptrj has no ASE calculator"),
        (
            "mace-mp-0",
            {"mace_mp_0": "retired"},
            "mace_mp_0 is archived for md: retired",
        ),
    ],
)
def test_resolve_calculator_rejects(
    model_ref: str, archived_reasons: dict[str, str] | None, match: str
) -> None:
    """Unknown, unregistered and archived model refs raise with a clear reason."""
    with pytest.raises(ValueError, match=match):
        calculators.resolve_calculator(
            model_ref, archived_reasons=archived_reasons, task="md"
        )


@pytest.mark.parametrize("task", ["md", None])
def test_checkpoint_digest(
    task: str | None, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every task records the contents of the weights it loads, not their filename."""

    def factory(device: str, checkpoint: str) -> EMT:
        assert device == "cpu"
        assert checkpoint == str(path)
        if replace:
            path.write_bytes(b"modified during load")
        return EMT()

    path = tmp_path / "weights"
    monkeypatch.setitem(calculators.CALCULATORS, "emt", calculators.CalcSpec(factory))
    replace = False
    for content in (b"first", b"second"):
        path.write_bytes(content)
        _, runtime = calculators.load_calculator("emt", task=task, checkpoint=str(path))
        assert runtime.get("model_key") == ("emt" if task == "md" else None)
        assert runtime["checkpoint_sha256"] == hashlib.sha256(content).hexdigest()
    replace = True
    with pytest.raises(RuntimeError, match="Checkpoint changed during load"):
        calculators.load_calculator("emt", task=task, checkpoint=str(path))


def test_load_calculator(monkeypatch: pytest.MonkeyPatch) -> None:
    """Runtime records weights' device/dtype and load time, rejecting ignored args."""
    calc, runtime = calculators.load_calculator("emt")
    assert isinstance(calc, EMT)
    cpu = runs.detect_hardware("cpu")
    labels = ("backend", "device", "hardware", "acceleration", "n_processes")
    assert [runtime[key] for key in labels] == ["none", "cpu", cpu, [], 1]
    assert "dtype" not in runtime  # unknown for non-torch calculators w/o dtype arg
    assert runtime["load_time_sec"] >= 0
    assert "ase" in runtime["versions"]

    mace_mp_0 = Model["mace_mp_0"]

    def load(factory: Callable[..., Calculator], device: str = "cpu") -> dict[str, Any]:
        """Runtime recorded when loading mace_mp_0 through another factory."""
        spec = calculators.CalcSpec(factory)
        monkeypatch.setitem(calculators.CALCULATORS, "mace_mp_0", spec)
        return calculators.load_calculator(mace_mp_0, device=device)[1]

    # no dtype requested: a non-torch dtype factory records its own default
    seen_dtypes: list[str] = []

    def float32_factory(device: str, dtype: str = "float32") -> EMT:
        """Non-torch factory whose own default precision is float32."""
        del device
        seen_dtypes.append(dtype)
        return EMT()

    def none_default_factory(device: str, dtype: str | None = None) -> EMT:
        """Factory whose dtype default can't be recorded."""
        del device, dtype
        return EMT()

    assert load(float32_factory)["dtype"] == "float32"
    assert seen_dtypes == ["float32"]
    with pytest.raises(TypeError, match="needs a str dtype default: None"):
        load(none_default_factory)
    # a JAX model must not fall back to the CPU, but may use a GPU nobody asked for
    for platform_name, device, accepted in (
        ("cpu", "cpu", True),
        ("cpu", "cuda", False),
        ("gpu", "cuda:1", True),
        ("gpu", "cpu", True),
    ):
        jax_device = SimpleNamespace(platform=platform_name, device_kind="NVIDIA H100")
        with monkeypatch.context() as patcher:
            stub_module(patcher, "jax", devices=lambda dev=jax_device: [dev])
            with (
                nullcontext() if accepted else pytest.raises(ValueError, match="no GPU")
            ):
                assert load(float32_factory, device)["device"] == platform_name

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

    runtime = load(no_dtype_factory)
    assert (runtime["backend"], runtime["dtype"]) == ("torch", "float32")
    assert runtime["acceleration"] == ["cuequivariance"]
    with pytest.raises(ValueError, match="factory ignores the device"):
        load(no_dtype_factory, device="cuda")
    with pytest.raises(ValueError, match="weights are float32 but dtype='float64'"):
        load(float64_factory)
    # a model that enabled TF32 matmuls is rejected, on CPU dry runs too
    try:
        torch.set_float32_matmul_precision("medium")
        with pytest.raises(ValueError, match="mace_mp_0 enabled TF32"):
            load(no_dtype_factory)
    finally:
        torch.set_float32_matmul_precision("highest")
    for matmul, tf32 in (  # the newer fp32_precision API wins where it exists
        (SimpleNamespace(fp32_precision="tf32", allow_tf32=False), True),
        (SimpleNamespace(fp32_precision="ieee", allow_tf32=True), False),
        (SimpleNamespace(allow_tf32=True), True),
        (SimpleNamespace(allow_tf32=False), False),
    ):
        monkeypatch.setattr(torch.backends.cuda, "matmul", matmul)
        with pytest.raises(ValueError, match="enabled TF32") if tf32 else nullcontext():
            load(no_dtype_factory)


def test_equflash_uv_command_uses_isolated_override_project() -> None:
    """EquFlash installs via project env; YAML deps are provenance-only."""
    calc_spec = CALCULATORS["equflash_29m_oam"]
    # exact equality also pins that project mode injects no --with, which would fight
    # the project's override-dependencies
    assert calc_spec.uv_run_cmd("scripts/run_phonons.py") == [
        "uv",
        "run",
        "--project",
        "matbench_discovery/models/equflash/equflash-env",
        "--isolated",
        "python",
        "scripts/run_phonons.py",
    ]
    assert calc_spec.deps  # still exposed for site provenance


def test_uv_command_layers_model_packages_on_runner_env(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """--with mode drops YAML Python and runner-provided pins, keeps model packages."""
    environment = {
        "python_version": "3.11",  # provenance only
        "dependencies": ["ase==3.22.1", "Pymatgen>=2024", "torch==2.0.1", "fake-mlip"],
        "find_links": ["https://data.pyg.org/whl/torch-2.0.1.html"],
        "extra_index_urls": ["https://example.org/simple"],
    }
    patch_model_metadata(monkeypatch, Model["mace_mp_0"], {"environment": environment})
    model = Model["mace_mp_0"]
    calc_spec = calculators._runtime_calc_spec(EMT)(model)  # noqa: SLF001
    assert calc_spec.deps == tuple(environment["dependencies"])
    assert calc_spec.uv_run_cmd("scripts/run_md.py", "--model", "mace_mp_0") == [
        *("uv", "run", "--no-project"),
        *("--with", "torch==2.0.1", "--with", "fake-mlip"),
        *("--find-links", "https://data.pyg.org/whl/torch-2.0.1.html"),
        *("--extra-index-url", "https://example.org/simple"),
        *("scripts/run_md.py", "--model", "mace_mp_0"),
    ]
    # a uv.toml next to a family's YAMLs (Orb: dm-tree's CMake policy) is passed along
    orb_cmd = CALCULATORS["orb_v3"].uv_run_cmd("scripts/run_md.py")
    assert orb_cmd[orb_cmd.index("--config-file") + 1] == f"{MODELS_DIR}/orb/uv.toml"
    assert os.path.isfile(f"{MODELS_DIR}/orb/uv.toml")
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


STUB_M3GNET = """
import os
from types import SimpleNamespace
import numpy as np
import tensorflow as tf
from ase.calculators.calculator import Calculator

assert os.environ["CUDA_VISIBLE_DEVICES"] == ""  # worker pinned to CPU
os.write(1, b"C-level banner\\n")  # must not reach the reply channel
print("Python banner")


class M3GNet:
    load = staticmethod(lambda: "weights")


class Potential:
    def __init__(self, model):
        self.model = model

    def graph_converter(self, atoms):  # only 3+ atoms form bond triplets
        if atoms.numbers[0] == 2:  # He: conversion raises, the worker stays up
            raise ValueError("no triplets")
        return SimpleNamespace(triple_bond_indices=[0] * (len(atoms) > 2))


class M3GNetCalculator(Calculator):
    implemented_properties = ["energy", "forces", "stress"]

    def __init__(self, potential, stress_weight):
        super().__init__()
        self.potential = potential
        self.stress_weight = stress_weight

    def calculate(self, atoms=None, properties=None, system_changes=()):
        super().calculate(atoms, properties, system_changes)
        n_atoms, z_first = len(self.atoms), self.atoms.numbers[0]
        graph = self.potential.graph_converter(atoms)
        if graph is not self.potential.graph_converter(atoms):
            raise ValueError("graph built twice per structure")
        if len(graph.triple_bond_indices) != (n_atoms > 2):
            raise ValueError("graph of another structure")
        if tf.config.eager != (n_atoms < 3):  # eager exactly without triplets
            raise ValueError(f"eager={tf.config.eager} for {n_atoms} atoms")
        if z_first == 3:  # Li: the worker crashes
            os._exit(3)
        self.results = {
            "energy": -1.5 * n_atoms,
            "forces": np.full((n_atoms, 3), 0.1),
            "stress": np.full(6, 160.21766208) * self.stress_weight,  # 1 GPa-ish
        }
"""


def test_tf_worker_protocol_errors_crash_and_startup(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Real tf_worker.py on stub m3gnet/GRACE: replies, errors, respawn, startup."""
    (tmp_path / "tensorflow.py").write_text(
        "import os\n"
        "class config:\n    eager = False\n    run_functions_eagerly = classmethod("
        "lambda cls, flag: setattr(cls, 'eager', flag))\n"
        "    list_physical_devices = lambda kind: os.environ['STUB_GPUS'].split()\n"
        "    set_visible_devices = lambda gpu, kind: None\n"
        "    class experimental:\n"
        "        enable_tensor_float_32_execution = lambda enabled: None\n"
        "        get_device_details = lambda gpu: {'device_name': f'NVIDIA {gpu}'}\n"
        "        get_memory_info = lambda gpu: {'peak': 2_500_000_000}\n"
    )
    (tmp_path / "m3gnet").mkdir()
    (tmp_path / "m3gnet" / "__init__.py").write_text("")
    (tmp_path / "m3gnet" / "models.py").write_text(STUB_M3GNET)
    # duplicate dist-infos: the first on the path wins, as for importlib's lookup
    for site, ver in (("site-a", "0.2.4"), ("site-b", "9.9")):
        dist_info = tmp_path / site / f"M3GNet-{ver}.dist-info"
        dist_info.mkdir(parents=True)
        (dist_info / "METADATA").write_text(f"Name: M3GNet\nVersion: {ver}\n")
    sites = (tmp_path, tmp_path / "site-a", tmp_path / "site-b")
    monkeypatch.setenv("PYTHONPATH", os.pathsep.join(map(str, sites)))
    worker = f"{MODELS_DIR}/tf_worker.py"
    # the YAML spelling matches the dist-info's only after canonicalizing both
    calc = calculators.WorkerCalculator(
        [sys.executable, worker, "cpu", "m3gnet"], ["m3GNet"]
    )
    assert (calc.worker_gpu, calc.max_gpu_mem) == (None, None)
    # Python and the YAML packages only, under their YAML names (first dist-info wins)
    assert calc.versions == {"python": platform.python_version(), "m3GNet": "0.2.4"}
    atoms = Atoms("H3", positions=np.eye(3), cell=[5] * 3, pbc=True)
    atoms.calc = calc
    assert atoms.get_potential_energy() == -4.5  # graph mode for H3, eager for dimers
    # Linux children inherit the parent's high-water mark, so only > 0 is checkable
    if sys.platform != "win32":  # Windows workers report no RSS
        assert (calc.max_rss or 0) > 0
    spec = calculators.CalcSpec(lambda device: calc)  # noqa: ARG005
    monkeypatch.setitem(calculators.CALCULATORS, "m3gnet", spec)
    _, runtime = calculators.load_calculator(Model["m3gnet"], device="cpu")
    assert runtime["worker_versions"] == calc.versions
    assert {"pytest", "ase"} <= runtime["worker_packages"].keys()  # all installed
    assert runtime["packages"]["pytest"] == pytest.__version__
    np.testing.assert_array_equal(atoms.get_forces(), [[0.1] * 3] * 3)
    np.testing.assert_allclose(atoms.get_stress(), [1.0] * 6, rtol=1e-15)  # GPa->eV/A^3
    for symbol, match in (
        ("He", "model worker: ValueError: no triplets"),
        ("Li", "exited with code 3"),
    ):
        other = Atoms(f"{symbol}2", positions=[[0, 0, 0], [0, 0, 1]], cell=[5] * 3)
        other.calc = calc
        with pytest.raises(RuntimeError, match=match):
            other.get_potential_energy()
        first_worker = calc.worker
        atoms.rattle(0.01, seed=0)  # serving after a model error, respawned after crash
        assert atoms.get_potential_energy() == -4.5
        assert (calc.worker is first_worker) == (symbol == "He")
    # a respawned worker must run the recorded environment: it is killed and its
    # error re-raised without respawning per structure
    calc.versions |= {"m3GNet": "0.2.3"}
    with pytest.raises(RuntimeError, match="exited with code 3"):
        other.get_potential_energy()  # the loop's last structure: Li2 crashes
    mismatched_workers = []
    for seed in (1, 2):
        atoms.rattle(0.01, seed=seed)
        with pytest.raises(RuntimeError, match=r"'m3GNet': '0\.2\.4'\}, not"):
            atoms.get_potential_energy()
        mismatched_workers.append(calc.worker)
    assert mismatched_workers[0] is mismatched_workers[1]
    assert mismatched_workers[0].poll() is not None
    # the grace branch serves grace_fm(name), here EMT for the one known name
    (tmp_path / "tensorpotential").mkdir()
    (tmp_path / "tensorpotential" / "__init__.py").write_text("")
    (tmp_path / "tensorpotential" / "calculator.py").write_text(
        "from ase.calculators.emt import EMT\n"
        "grace_fm = lambda name: {'GRACE-1L-OAM': EMT}[name]()\n"
    )
    atoms.calc = calculators.WorkerCalculator(
        [sys.executable, worker, "cpu", "grace", "GRACE-1L-OAM"], []
    )
    assert atoms.get_potential_energy() == EMT().get_potential_energy(atoms)
    cpu_worker = atoms.calc.worker
    # on cuda the worker names its GPU and peak VRAM, which label the run
    gpu_command = [sys.executable, worker, "cuda", "grace", "GRACE-1L-OAM"]
    monkeypatch.setenv("STUB_GPUS", "A100 H200")
    gpu_calc = calculators.WorkerCalculator(gpu_command, [])
    gpu_runtime = runs.detect_runtime(gpu_calc, requested_device="cuda")
    assert gpu_runtime == {
        "backend": "tensorflow",
        "device": "cuda",
        "hardware": "NVIDIA A100",
    }
    gpu_peaks = runs.memory_peaks(gpu_runtime, gpu_calc, succeeded=True)
    assert gpu_peaks["max_gpu_mem_gb"] == 2.5
    # without a GPU TensorFlow would silently run a cuda worker on the CPU
    monkeypatch.setenv("STUB_GPUS", "")
    with pytest.raises(RuntimeError, match="model worker failed to start"):
        calculators.WorkerCalculator(gpu_command, [])
    # max_rss is the running max over the ready line and every reply
    rss_script = (
        "import json, sys\n"
        "print(json.dumps({'versions': {'python': '3'}, 'max_rss': 500}), flush=True)\n"
        "for _line, rss in zip(sys.stdin, (100, 900)):\n"
        "    print(json.dumps({'energy': 0.0, 'forces': [[0, 0, 0]] * 3,"
        " 'stress': [0] * 6, 'max_rss': rss}), flush=True)\n"
    )
    atoms.calc = calculators.WorkerCalculator([sys.executable, "-c", rss_script], [])
    for expected_rss in (500, 900):
        atoms.rattle(0.01, seed=expected_rss)
        atoms.get_potential_energy()
        assert atoms.calc.max_rss == expected_rss
    for live_worker in (cpu_worker, gpu_calc.worker, atoms.calc.worker):
        with live_worker:  # closes its pipes, which ends it
            pass
    # bad argv, bad ready lines and missing YAML packages fail at construction
    bad_argvs = (
        *([], ["cpu"], ["m3gnet"], ["cuda:1", "m3gnet"], ["cpu", "grace"]),
        *(["cpu", "grace", "a", "b"], ["cpu", "m3gnet", "extra"], ["cpu", "bogus"]),
    )
    bad_ready_lines = (  # EOF, non-JSON, non-dict, no versions or Python, list
        *("", "\n", "garbled\n", "[1]\n", '"x"\n', "{}\n"),
        *('{"versions": {}}\n', '{"versions": ["python"]}\n'),
    )
    for command, packages in (
        *(([sys.executable, worker, *argv], []) for argv in bad_argvs),
        *(
            ([sys.executable, "-c", f"import sys; sys.stdout.write({line!r})"], [])
            for line in bad_ready_lines
        ),
        ([sys.executable, worker, "cpu", "m3gnet"], ["tensorflow"]),
    ):
        with pytest.raises(RuntimeError, match="model worker failed to start"):
            calculators.WorkerCalculator(command, packages)


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX process groups")
def test_tf_worker_kill_reaches_process_group() -> None:
    """A garbled reply kills the worker's process group, so no reply shifts results."""
    # sleep stands in for the model process behind uv run
    script = (
        'echo \'{"versions": {"python": "3"}}\'; sleep 60 & read line; '
        "echo garbled; wait"
    )
    atoms = Atoms("H3", positions=np.eye(3), cell=[5] * 3, pbc=True)
    atoms.calc = calculators.WorkerCalculator(["/bin/sh", "-c", script], [])
    first_worker = atoms.calc.worker
    assert os.getpgid(first_worker.pid) == first_worker.pid
    with pytest.raises(json.JSONDecodeError):
        atoms.get_potential_energy()
    assert first_worker.returncode is not None
    for _ in range(50):  # the orphaned sleep is reaped asynchronously
        try:
            os.killpg(first_worker.pid, 0)
        except ProcessLookupError:
            break
        except PermissionError:  # macOS, while only unreaped processes are left
            pass
        time.sleep(0.05)
    else:
        pytest.fail("sleep outlived _kill_worker in the worker's process group")


@pytest.mark.parametrize(
    ("model_key", "worker_args"),
    [
        ("m3gnet", ["m3gnet"]),
        ("grace_1l_oam", ["grace", "GRACE-1L-OAM"]),
        ("grace_2l_oam", ["grace", "GRACE-2L-OAM"]),
        ("grace_2l_mptrj", ["grace", "GRACE-2L-MP-r6"]),
        ("grace_2l_oam_l", ["grace", "GRACE-2L-OMAT-large-ft-AM"]),
        ("grace_3l_oam_l", ["grace", "GRACE-3L-OMAT-large-ft-AM"]),
    ],
)
def test_tf_worker_spec_runs_yaml_env_outside_runner(
    monkeypatch: pytest.MonkeyPatch, model_key: str, worker_args: list[str]
) -> None:
    """TF models run their YAML env in their own interpreter, no runner deps."""
    spec = CALCULATORS[model_key]
    environment = Model[model_key].metadata["environment"]
    assert spec.worker_python == environment["python_version"]
    assert spec.deps == tuple(environment["dependencies"])
    assert spec.runner_deps() == ()
    assert "--with" not in spec.uv_run_cmd("scripts/run_md.py")
    made: list[tuple[list[str], list[str]]] = []
    monkeypatch.setattr(
        calculators, "WorkerCalculator", lambda *args: made.append(args)
    )
    with pytest.raises(ValueError, match="pick a GPU with CUDA_VISIBLE_DEVICES"):
        spec.make_calc("cuda:1")
    yaml_deps = environment["dependencies"]
    gpu_deps = [
        re.sub(r"^tensorflow(?===)", "tensorflow[and-cuda]", d) for d in yaml_deps
    ]
    assert gpu_deps != yaml_deps
    for device, worker_deps in (("cpu", yaml_deps), ("cuda", gpu_deps)):
        spec.make_calc(device)
        command, packages = made.pop()
        assert packages == [Requirement(dep).name for dep in yaml_deps]
        uv_run = ["uv", "run", "--no-project", "--python", spec.worker_python]
        assert command[:5] == uv_run
        with_deps = [
            command[idx + 1] for idx, arg in enumerate(command) if arg == "--with"
        ]
        assert with_deps == worker_deps
        tail = ["python", f"{MODELS_DIR}/tf_worker.py", device, *worker_args]
        assert command[-len(tail) :] == tail


@pytest.mark.parametrize(
    ("model", "device", "expected"),
    [
        (Model["mace_mp_0"], None, "cuda"),
        ("emt", None, "cpu"),
        (Model["m3gnet"], None, "cpu"),  # TF workers need an explicit cuda
        (Model["grace_2l_oam"], None, "cpu"),
        (Model["grace_2l_oam"], "cuda", "cuda"),  # explicit devices pass through
    ],
)
def test_resolve_device_keeps_tf_workers_on_cpu(
    monkeypatch: pytest.MonkeyPatch,
    model: calculators.CalcModel,
    device: str | None,
    expected: str,
) -> None:
    """With a GPU visible, torch models get cuda, EMT and TF workers cpu."""
    cuda = SimpleNamespace(is_available=lambda: True)
    monkeypatch.setitem(sys.modules, "torch", SimpleNamespace(cuda=cuda))
    assert calculators.resolve_device(model, device) == expected


def test_project_backed_yaml_deps_match_install_project() -> None:
    """Provenance pins must match the authoritative project (no silent drift)."""
    for model_name, calc_spec in CALCULATORS.items():
        if not calc_spec.project:
            continue
        # one naming scheme: <family>/<package stack>-env, e.g. deepmd/deepmd-env
        assert re.fullmatch(
            r"matbench_discovery/models/[a-z0-9_]+/[a-z0-9]+-env", calc_spec.project
        ), model_name
        pyproject_path = f"{ROOT}/{calc_spec.project}/pyproject.toml"
        assert os.path.isfile(pyproject_path), model_name
        with open(pyproject_path, mode="rb") as file:
            pyproject = tomllib.load(file)
        project_deps = {
            *pyproject.get("project", {}).get("dependencies", []),
            *pyproject.get("tool", {}).get("uv", {}).get("override-dependencies", []),
        }
        # ingest emulates linux/amd64 for every project env (scripts/ingest_model.py)
        x86_only = ["sys_platform == 'linux' and platform_machine == 'x86_64'"]
        assert pyproject["tool"]["uv"]["environments"] == x86_only, model_name
        missing = [dep for dep in calc_spec.deps if dep not in project_deps]
        assert not missing, (
            f"{model_name}: YAML environment.dependencies {missing} are not in "
            f"{calc_spec.project}; keep display pins identical to the install project"
        )


@pytest.mark.parametrize(
    ("model_key", "variant"),
    [
        ("orb_v2", "orb-v2"),
        ("orb_v2_mptrj", "orb-mptraj-only-v2"),
        ("orb_v3", "orb-v3-conservative-inf-mpa"),
    ],
)
def test_orb_loads_without_tf32(
    monkeypatch: pytest.MonkeyPatch, model_key: str, variant: str
) -> None:
    """ORB loads the YAML's variant at float32-highest (no TF32) and brute-force kNN
    edges on ROCm.
    """
    assert f"/{variant}-20" in Model[model_key].metadata["checkpoint_url"]
    load = Mock(return_value=("model", "adapter"))
    stub_module(
        monkeypatch,
        "orb_models.forcefield.pretrained",
        ORB_PRETRAINED_MODELS={variant: load},
    )
    stub_module(
        monkeypatch,
        "orb_models.forcefield.inference.calculator",
        ORBCalculator=lambda *args, edge_method, device: (*args, edge_method, device),
    )
    for hip_version, edge_method in ((None, None), ("7.2.0", "knn_brute_force")):
        stub_module(monkeypatch, "torch", version=SimpleNamespace(hip=hip_version))
        calc = CALCULATORS[model_key].make_calc("cuda")
        load.assert_called_with(device="cuda", precision="float32-highest")
        # Warp-based knn_alchemi has no ROCm build: brute force on AMD GPUs only
        assert calc == ("model", "adapter", edge_method, "cuda")


@pytest.mark.parametrize(
    ("device", "hip_version", "task", "labels"),
    [
        ("cuda", None, "md", ("cuequivariance", "openequivariance", "torch_compile")),
        ("cuda:1", None, "discovery", ("openequivariance",)),
        ("cuda", "7.2.0", "md", ()),
        ("cpu", None, "md", ()),
    ],
)
def test_mace_accelerates_only_on_nvidia(
    monkeypatch: pytest.MonkeyPatch,
    device: str,
    hip_version: str | None,
    task: str,
    labels: tuple[str, ...],
) -> None:
    """MACE's kernels run on CUDA GPUs only (no ROCm build), and only MD is compiled."""
    mace_mp = Mock(return_value=EMT())
    stub_module(monkeypatch, "mace.calculators", mace_mp=mace_mp)
    stub_module(monkeypatch, "torch", version=SimpleNamespace(hip=hip_version))
    calc = make_calculator(Model["mace_mp_0"], device=device, task=task)
    mace_mp.assert_called_once_with(
        model="medium",
        device=device,
        default_dtype="float64",
        enable_oeq="openequivariance" in labels,
        enable_cueq="cuequivariance" in labels,
        compile_mode="default" if "torch_compile" in labels else None,
    )
    assert calc.__dict__[calculators.ACCELERATION_ATTR] == labels


@pytest.mark.parametrize("device", ["cpu", "cuda", "cuda:1", "rocm"])
@pytest.mark.parametrize(
    ("model_key", "expected"),
    [
        ("sevennet_0", {"model": "7net-0"}),
        ("sevennet_l3i5", {"model": "own.pth"}),
        ("sevennet_omni_i12", {"model": "7net-omni-i12", "modal": "mpa"}),
        ("sevennet_mf_ompa", {"model": "mf.pth", "modal": "mpa"}),
    ],
)
def test_sevennet_modality_and_kernels(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    model_key: str,
    expected: dict[str, str],
    device: str,
) -> None:
    """Multi-fidelity SevenNets run their MPtrj + sAlex head, others pass no modal, and
    only NVIDIA GPUs use the CUDA-only OpenEquivariance kernels.
    """
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", f"{tmp_path}")
    calc_cls = Mock()
    stub_module(monkeypatch, "sevenn.calculator", SevenNetCalculator=calc_cls)
    hip = "6.4" if device == "rocm" else None  # ROCm torch calls its device "cuda" too
    stub_module(monkeypatch, "torch", version=SimpleNamespace(hip=hip))
    torch_device = "cuda" if device == "rocm" else device
    model = expected["model"]
    kwargs = {"checkpoint": model} if model.endswith(".pth") else {}
    calc = CALCULATORS[model_key].make_calc(torch_device, **kwargs)
    use_oeq = device.startswith("cuda")
    calc_cls.assert_called_once_with(
        device=torch_device, enable_oeq=use_oeq, **expected
    )
    expected_label = ("openequivariance",) if use_oeq else ()
    assert vars(calc)[calculators.ACCELERATION_ATTR] == expected_label


def test_chgnet_needs_compiled_graph_builder(monkeypatch: pytest.MonkeyPatch) -> None:
    """CHGNet's warning that it falls back to its slow graph builder is an error."""

    def make_calc(use_device: str) -> None:
        """Warn like chgnet's CrystalGraphConverter without its C extension."""
        msg = f"`fast` algorithm is not available, using `legacy` on {use_device}"
        warnings.warn(msg, UserWarning, stacklevel=1)

    stub_module(monkeypatch, "chgnet.model.dynamics", CHGNetCalculator=make_calc)
    with pytest.raises(UserWarning, match="`fast` algorithm is not available"):
        CALCULATORS["chgnet_0_3_0"].make_calc("cpu")


@pytest.mark.parametrize("package", ["openequivariance", "e3nn"])
def test_bam_records_its_kernels(monkeypatch: pytest.MonkeyPatch, package: str) -> None:
    """BAM picks its tensor-product backend itself, the label follows the modules."""
    layer = type("TensorProduct", (), {"__module__": f"{package}.nn"})()
    calc = SimpleNamespace(model=SimpleNamespace(modules=lambda: [object(), layer]))
    stub_module(
        monkeypatch, "bam_torch.tase.base_calculator", RACECalculator=lambda **_: calc
    )
    CALCULATORS["bam_mp_dens"].make_calc("cuda", checkpoint="ckpt.pkl")
    assert vars(calc)[calculators.ACCELERATION_ATTR] == (
        ("openequivariance",) if package == "openequivariance" else ()
    )


AUTO_CHECKPOINT_MODELS = [
    name for name, calc_spec in CALCULATORS.items() if calc_spec.auto_checkpoint
]


@pytest.mark.parametrize("model_name", AUTO_CHECKPOINT_MODELS)
def test_auto_checkpoint_factory_and_weights_url(model_name: str) -> None:
    """Managed checkpoints are a required factory arg (no inner download) whose YAML
    checkpoint_url is a weights file download, not a repo or landing page.
    """
    params = inspect.signature(CALCULATORS[model_name].make_calc).parameters
    assert "checkpoint" in params
    assert params["checkpoint"].default is inspect.Parameter.empty
    url = urlsplit(Model[model_name].metadata["checkpoint_url"])
    host, path = url.hostname or "", url.path
    if host.endswith("figshare.com"):
        assert re.search(r"/files/\d+$", path)
        return
    weight_exts = {".ckpt", ".pkl", ".pt", ".pth", ".safetensors", ".zip"}
    assert os.path.splitext(path)[1] in weight_exts
    if host == "huggingface.co":
        assert re.search(r"/(resolve|blob)/", path)
    if host == "github.com":
        assert re.search(r"/(releases/download|raw|blob)/", path)


def test_tace_accelerates_only_with_new_enough_torch() -> None:
    """TACE's OEQ/AOTI export needs torch>=2.11, so older YAML pins must stay eager."""
    # the superseded preview keeps the eager stack its published metrics were measured
    # with (no OEQ pin, see its YAML) even though its torch pin would allow AOTI
    eager_by_choice = {"tace_oam_rra_preview"}
    accelerated = {}
    for model in Model:
        if model.family == "tace":
            spec = CALCULATORS[model]
            [torch_pin] = (dep for dep in spec.deps if dep.startswith("torch=="))
            nonlocals = inspect.getclosurevars(spec.make_calc).nonlocals
            accelerated[model.name] = nonlocals["accelerate"]
            new_torch = Version(torch_pin.removeprefix("torch==")) >= Version("2.11")
            expected = new_torch and model.name not in eager_by_choice
            assert accelerated[model.name] is expected, model.name
    assert set(accelerated.values()) == {True, False}


@pytest.mark.parametrize(
    ("model_name", "dtype", "config_path"),
    [
        # the 256-channel config matching the MPtrj weights
        (
            "alphanet_v1_mptrj",
            "float32",
            "243fe71cb96b02e934aeab13ac2b7e1a44c5c55d/pretrained/MPtrj/mp.json",
        ),
        (
            "alphanet_v1_oam",
            "float64",
            "65f8ea9330459e0106867d1c694aec4139c6cb19/pretrained/OMA/oma.json",
        ),
    ],
)
def test_alphanet_config_and_dtype(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    model_name: str,
    dtype: str,
    config_path: str,
) -> None:
    """AlphaNet gets its checkpoint's pinned config, fetched once, and the dtype."""
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", f"{tmp_path}")
    config = SimpleNamespace(from_json=lambda path: Path(path).read_text("utf-8"))
    stub_module(monkeypatch, "alphanet.config", All_Config=lambda: config)
    stub_module(monkeypatch, "alphanet.infer.calc", AlphaNetCalculator=dict)
    download = Mock(side_effect=lambda path, url: Path(path).write_text(url, "utf-8"))
    monkeypatch.setattr(calculators, "download_file", download)
    make_calc = CALCULATORS[model_name].make_calc
    for _ in range(2):
        assert make_calc("cpu", dtype=dtype, checkpoint="model.ckpt") == {
            "ckpt_path": "model.ckpt",
            "device": "cpu",
            "precision": dtype.removeprefix("float"),
            "config": f"https://raw.githubusercontent.com/zmyybc/AlphaNet/{config_path}",
        }
    download.assert_called_once()


@pytest.mark.parametrize(
    ("options", "hip", "fused", "graph"),
    [
        ({"device": "cuda", "task": "md"}, None, True, True),
        ({"device": "cuda", "task": "diatomics"}, None, True, False),
        ({"device": "cuda", "dtype": "float64"}, None, False, False),
        ({"device": "cuda"}, "7.2", False, False),  # ROCm
        ({"device": "cpu"}, None, False, False),
    ],
)
def test_alphanet_v1_5_kernels(
    options: dict[str, str],
    hip: str | None,
    fused: bool,
    graph: bool,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """AlphaNet v1.5's Triton kernels and CUDA graphs need float32 and an NVIDIA GPU."""
    torch = pytest.importorskip("torch")
    monkeypatch.setattr(torch.version, "hip", hip)
    stub_module(
        monkeypatch,
        "alphanet.infer.calc",
        AlphaNetCalculator=lambda **kwargs: SimpleNamespace(model=Mock(), **kwargs),
    )
    make_calc = CALCULATORS["alphanet_oam_v1_5"].make_calc
    calc = vars(make_calc(checkpoint="model.safetensors", **options))
    assert (calc["use_fused_ops"], calc["use_cuda_graph"]) == (fused, graph)
    assert calc["reuse_neighbors"] is (options.get("task") != "diatomics")
    labels = ("alphanet_triton",) if fused else ()
    assert calc[calculators.ACCELERATION_ATTR] == labels


@pytest.mark.parametrize("device", ["cpu", "cuda", "cuda:1"])
def test_prophet_factory_honors_requested_device(
    device: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Prophet receives the requested device before allocating its model."""
    constructor = Mock()
    stub_module(monkeypatch, "prophet", KairosCalculator=constructor)
    checkpoint = "model.pt"
    calc = CALCULATORS["prophet_oame_mbd"].make_calc(device, checkpoint=checkpoint)
    constructor.assert_called_once_with(
        model_path=checkpoint,
        use_kernel=device.startswith("cuda"),
        use_compile=False,
        device=device,
    )
    assert calc is constructor.return_value


def test_pet_factory_casts_exported_model(monkeypatch: pytest.MonkeyPatch) -> None:
    """PET casts the loaded model and advertises the requested dtype."""
    capabilities = SimpleNamespace(dtype="float32")
    model = Mock(capabilities=lambda: capabilities)
    stub_module(monkeypatch, "torch", float32="f32", float64="f64")
    load_model = Mock(return_value=model)
    stub_module(monkeypatch, "metatomic.torch", load_atomistic_model=load_model)
    calc_cls = Mock()
    stub_module(monkeypatch, "metatomic_ase", MetatomicCalculator=calc_cls)
    # stand in for the separately tested export cache
    monkeypatch.setattr(calculators, "_run_to_atomic_output", Mock())
    calculators._pet("cpu", dtype="float64", checkpoint="/ckpt/model.ckpt")  # noqa: SLF001
    load_model.assert_called_once_with("/ckpt/model.pt")
    assert capabilities.dtype == "float64"
    model.to.assert_called_once_with(dtype="f64", device="cpu")
    calc_cls.assert_called_once_with(
        model.to.return_value, device="cpu", non_conservative=False
    )


def test_matris_factory_loads_checkpoint_path(monkeypatch: pytest.MonkeyPatch) -> None:
    """MatRIS loads the YAML checkpoint by path; fast mode on CUDA, eager on ROCm."""
    stub_module(monkeypatch, "matris.applications", MatRISCalculator=dict)
    ckpt = "/ckpts/MatRIS_10M_OAM.pth.tar"
    # fast mode's JIT CUDA operators don't build with hipcc: eager torch on ROCm
    for hip_version, mode in ((None, "fast"), ("7.2.0", "torch")):
        stub_module(monkeypatch, "torch", version=SimpleNamespace(hip=hip_version))
        calc = calculators._matris("cuda", ckpt)  # noqa: SLF001
        assert calc == {"model": ckpt, "device": "cuda", "mode": mode}


@pytest.mark.parametrize("use_kernel", [True, False])
def test_atomicflow_records_its_kernels(
    use_kernel: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Cost labels name AtomicFlow's optional kernels only when it uses them."""

    def init(self: SimpleNamespace, **kwargs: str) -> None:
        self.kwargs, self.use_kernel = kwargs, use_kernel

    calc_cls = type("AtomicFlowCalculator", (), {"__init__": init})
    stub_module(monkeypatch, "torch", no_grad=lambda: lambda func: func)
    stub_module(monkeypatch, "prophet_flow.calculator", AtomicFlowCalculator=calc_cls)
    calc = calculators._atomicflow("cuda", "model.pt")  # noqa: SLF001
    assert vars(calc) == {
        "kwargs": {"checkpoint_path": "model.pt", "device": "cuda"},
        "use_kernel": use_kernel,
        calculators.ACCELERATION_ATTR: ("openequivariance",) if use_kernel else (),
    }


@pytest.mark.parametrize(
    ("task", "hip", "eqx"),
    [("md", None, True), ("md", "7.2", False), ("discovery", None, False)],
)
def test_tace_factory_acceleration_paths(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    task: str,
    hip: str | None,
    eqx: bool,
) -> None:
    """TACE exports a cached AOTI package on CUDA, with EQX kernels for TACE-OAM-L's MD
    on NVIDIA GPUs and OEQ ones otherwise; v1 and CPU stay eager.
    """
    calc_calls: list[tuple[str, dict[str, object]]] = []
    export_calls: list[tuple[list[str], str, dict[str, str], set[str]]] = []

    def tace_calc(model: str, **kwargs: object) -> SimpleNamespace:
        calc_calls.append((model, kwargs))
        return SimpleNamespace()

    stub_module(monkeypatch, "tace.interface.ase", TACEAseCalc=tace_calc)
    cuda = SimpleNamespace(get_device_capability=lambda _device: (8, 9))
    version = SimpleNamespace(hip=hip)
    stub_module(monkeypatch, "torch", cuda=cuda, version=version)

    # both set: TACE >= 0.2.5 would otherwise pick its EQX kernels over OEQ
    accel_flags = {
        "TACE_USE_OEQ": "0" if eqx else "1",
        "TACE_USE_COMPILE": "1",
        "TACE_USE_EQX": "1" if eqx else "0",
        **dict.fromkeys(("TACE_USE_LUNA", "TACE_USE_CUE", "TACE_MEMORY_FIRST"), "0"),
    }
    for flag in accel_flags:
        monkeypatch.delenv(flag, raising=False)
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", str(tmp_path))
    monkeypatch.setattr(
        calculators,
        "_run_to_atomic_output",
        lambda command, dest, **kwargs: export_calls.append(
            (
                list(command),
                dest,
                dict(kwargs["env_overrides"]),
                {*kwargs["tool_packages"]},
            )
        ),
    )
    checkpoint = str(tmp_path / "model.pt")
    Path(checkpoint).write_bytes(b"checkpoint")

    def load(
        key: str, checkpoint: str = checkpoint, device: str = "cuda"
    ) -> tuple[str, ...]:
        """Labels of the enabled acceleration paths."""
        calc = make_calculator(
            Model[key], device=device, checkpoint=checkpoint, task=task
        )
        return getattr(calc, calculators.ACCELERATION_ATTR, ())

    kernels = "tace_kernels" if eqx else "openequivariance"
    assert load("tace_oam_l") == (kernels, "torch_aot_inductor")
    suffix = "eqx" if eqx else "oeq"
    compiled = f"{tmp_path}/tace_oam_l-{HOST}-cuda-sm89-{suffix}-aoti.pt2"
    command, dest, env_overrides, tool_packages = export_calls[0]
    assert "torch" in tool_packages
    assert command[:3] == [sys.executable, "-m", "tace.scripts.export_eval"]
    assert command[-4:] == ["--backend", "aoti", "--device", "cuda"]
    assert (dest, env_overrides) == (compiled, accel_flags)
    # TACE never unsets these, so leaking them would accelerate later eager calcs
    assert accel_flags.keys().isdisjoint(os.environ)
    accelerated = {
        "device": "cuda",
        "enable_oeq": not eqx,
        "enable_compile": True,
        "enable_eqx": eqx,
        "neighborlist_backend": "vesin",
    }
    assert calc_calls == [(compiled, accelerated)]

    # a pre-compiled .pt2 and both eager paths (v1, CPU) skip the export
    packaged = str(tmp_path / "ready.pt2")
    Path(packaged).write_bytes(b"package")
    assert load("tace_oam_l", packaged) == (kernels, "torch_aot_inductor")
    assert load("tace_v1_oam_m") == load("tace_oam_l", device="cpu") == ()
    assert len(export_calls) == 1
    assert calc_calls[1:] == [
        (packaged, accelerated),
        (checkpoint, {"device": "cuda"}),
        (checkpoint, {"device": "cpu"}),
    ]
    # TECE is slower with EQX kernels
    assert load("tece_oam_rra_1_0") == ("openequivariance", "torch_aot_inductor")


@pytest.mark.parametrize(
    ("find_models", "model_file", "model_path"),
    [
        (calculators._deepmd_model_paths, "nested/model.pth", "nested/model.pth"),  # noqa: SLF001
        (calculators._alignn_model_dirs, "nested/best_model.pt", "nested"),  # noqa: SLF001
    ],
)
def test_extract_single_model(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    find_models: Callable[[str], list[str]],
    model_file: str,
    model_path: str,
) -> None:
    """ZIPs extract once per content into the cache, never next to a user's file."""
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", f"{tmp_path}/cache")
    archive_path = tmp_path / "model.zip"

    def extract(*model_files: str, weights: str = "weights") -> str:
        with zipfile.ZipFile(archive_path, mode="w") as archive:
            for name in model_files:
                archive.writestr(name, weights)
                archive.writestr(f"{os.path.dirname(name)}/config.json", "{}")
        extracted = calculators._extract_single_model(f"{archive_path}", find_models)  # noqa: SLF001
        return Path(extracted).as_posix()

    extracted = extract(model_file)
    root_dir = Path(extracted.removesuffix(f"/{model_path}"))
    assert root_dir.parent == tmp_path / "cache"
    assert (root_dir / model_file).read_text("utf-8") == "weights"
    (sentinel := root_dir / "sentinel").touch()
    calculators._extract_single_model(f"{archive_path}", find_models)  # noqa: SLF001
    assert sentinel.is_file()  # unchanged archive: cache hit, no re-extraction
    # new contents get their own folder, also after a run killed while extracting them
    updated = Path(extract(model_file, weights="new").removesuffix(f"/{model_path}"))
    assert (updated / model_file).read_text("utf-8") == "new"
    shutil.move(updated, f"{updated}.tmp")
    Path(f"{updated}.tmp/{model_file}").write_text("partial", encoding="utf-8")
    calculators._extract_single_model(f"{archive_path}", find_models)  # noqa: SLF001
    assert (updated / model_file).read_text("utf-8") == "new"
    (updated / model_file).unlink()  # HPC scratch purges delete files, not folders
    calculators._extract_single_model(f"{archive_path}", find_models)  # noqa: SLF001
    assert (updated / model_file).read_text("utf-8") == "new"
    assert sorted(os.listdir(tmp_path)) == ["cache", "model.zip"]

    installed = os.listdir(tmp_path / "cache")
    for model_files in ((), (model_file, f"other/{os.path.basename(model_file)}")):
        with pytest.raises(ValueError, match="Expected one model in"):
            extract(*model_files)
    # never installed, else a purge of the second model would make the ZIP look valid
    new_dirs = {name for name in os.listdir(tmp_path / "cache") if "." not in name}
    assert new_dirs <= set(installed)


@pytest.mark.parametrize("suffix", [".zip", ".pth"])
def test_deepmd_extracts_only_zip_downloads(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, suffix: str
) -> None:
    """A frozen .pth is a ZIP archive too, but loads as is."""
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", f"{tmp_path}/cache")
    stub_module(monkeypatch, "deepmd.calculator", DP=lambda path: path)
    checkpoint = f"{tmp_path}/model{suffix}"
    with zipfile.ZipFile(checkpoint, mode="w") as archive:
        archive.writestr("frozen.pth", b"weights")
    loaded: Any = CALCULATORS["dpa3_v1_mptrj"].make_calc("cpu", checkpoint=checkpoint)
    if suffix == ".zip":
        assert Path(loaded).read_bytes() == b"weights"
    else:
        assert loaded == checkpoint


@pytest.mark.parametrize(
    ("model_name", "hip_version", "modifier", "label"),
    [
        ("nequip_oam_l_0_1", None, "enable_OpenEquivariance", "openequivariance"),
        ("nequip_oam_xl_0_1", None, "enable_OpenEquivariance", "openequivariance"),
        ("nequip_oam_xl_0_1", "7.2.0", None, None),
        ("nequip_mp_l_0_1", None, None, None),
        ("allegro_oam_l_0_1", None, "enable_TritonContracter", "allegro_triton"),
        ("allegro_mp_l_0_1", "7.2.0", None, None),
    ],
)
def test_nequip_compiles_with_its_fastest_kernels(
    model_name: str,
    hip_version: str | None,
    modifier: str | None,
    label: str | None,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """NequIP/Allegro load AOTI .nequip.pt2s, on NVIDIA GPUs with faster kernels."""
    compile_stub, loader = Mock(), Mock(return_value=EMT())
    calc_cls = SimpleNamespace(from_compiled_model=loader)
    stub_module(monkeypatch, "nequip.integrations.ase", NequIPCalculator=calc_cls)
    cuda = SimpleNamespace(get_device_capability=lambda _device: (9, 0))
    torch_version = SimpleNamespace(hip=hip_version)
    stub_module(monkeypatch, "torch", cuda=cuda, version=torch_version)
    # fails to import unless stubbed, so other models must not need it
    monkeypatch.setitem(sys.modules, "openequivariance", None)
    if label == "openequivariance":
        stub_module(monkeypatch, "openequivariance")
    monkeypatch.setattr(calculators, "_run_to_atomic_output", compile_stub)

    calc = CALCULATORS[model_name].make_calc("cuda:1")
    (command, output_path), compile_kwargs = compile_stub.call_args
    assert command[1].startswith("nequip.net:mir-group/")
    assert command[command.index("--mode") + 1] == "aotinductor"
    modifiers = command[command.index("--target") + 2 :]
    assert modifiers == (["--modifiers", modifier] if modifier else [])
    # AOTI kernels are arch- and torch-specific, so both key the cached package
    assert output_path.endswith(f"{model_name}-{HOST}-cuda-sm90.nequip.pt2")
    assert {"nequip", "nequip-allegro", "torch"} < {*compile_kwargs["tool_packages"]}
    loader.assert_called_once_with(compile_path=output_path, device="cuda:1")
    expected = (*((label,) if label else ()), "torch_aot_inductor")
    assert getattr(calc, calculators.ACCELERATION_ATTR) == expected


@pytest.mark.parametrize(
    ("platform_version", "use_oeq"),
    [("cuda 12090", True), ("rocm 60400", False), ("cpu", False)],
)
def test_nequix_uses_cuda_kernels(
    monkeypatch: pytest.MonkeyPatch, platform_version: str, use_oeq: bool
) -> None:
    """Nequix runs and labels its OpenEquivariance kernels on NVIDIA GPUs only."""
    calc_cls = Mock()
    stub_module(monkeypatch, "nequix.calculator", NequixCalculator=calc_cls)
    backend = SimpleNamespace(platform_version=platform_version)
    stub_module(monkeypatch, "jax.extend.backend", get_backend=lambda: backend)
    monkeypatch.setattr(calculators, "_stage_checkpoint", Mock())
    calc = CALCULATORS["nequix_mp_1"].make_calc("cuda", checkpoint="/ckpt/nequix.nqx")
    assert calc_cls.call_args.kwargs["use_kernel"] is use_oeq
    expected_label = ("openequivariance",) if use_oeq else ()
    assert vars(calc)[calculators.ACCELERATION_ATTR] == expected_label


@pytest.mark.parametrize("model_name", ["dpa_4_0_1_pro_mptrj", "dpa_4_0_pro_mptrj"])
def test_dpa_4_0_checkpoint_loading(
    monkeypatch: pytest.MonkeyPatch, model_name: str
) -> None:
    """DPA-4.0.1 loads its .pt eagerly; DPA-4.0 freezes a .pt2 per OS, arch, device."""
    calc_cls = Mock(return_value=EMT())
    stub_module(monkeypatch, "deepmd.calculator", DP=calc_cls)
    freeze = Mock()
    monkeypatch.setattr(calculators, "_run_to_atomic_output", freeze)

    spec = CALCULATORS[model_name]
    calc = spec.make_calc("cpu", checkpoint="/ckpt/dpa.pt")
    assert isinstance(calc, EMT)
    if model_name == "dpa_4_0_1_pro_mptrj":  # frozen .pt2 breaks on isolated dimers
        freeze.assert_not_called()
        calc_cls.assert_called_once_with("/ckpt/dpa.pt")
        return
    assert vars(calc)[calculators.ACCELERATION_ATTR] == ("torch_aot_inductor",)
    frozen = f"/ckpt/dpa-frozen-{HOST}-cpu.pt2"
    assert freeze.call_args.args[1] == frozen
    assert freeze.call_args.kwargs["env_overrides"] == {"DEVICE": "cpu"}
    calc_cls.assert_called_once_with(frozen)
    # an existing .pt2 skips the freeze
    calc = spec.make_calc("cpu", checkpoint="/ckpt/frozen.pt2")
    assert vars(calc)[calculators.ACCELERATION_ATTR] == ("torch_aot_inductor",)
    freeze.assert_called_once()
    calc_cls.assert_called_with("/ckpt/frozen.pt2")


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

    # neither an empty output nor one of a source that changed meanwhile is cached
    def change_source(command: list[str], **_kwargs: object) -> None:
        source.write_bytes(b"written during the export")
        Path(command[-1]).write_bytes(b"output of mixed sources")

    for run, match in (
        (Mock(), "wrote no output"),
        (change_source, "Source changed while creating"),
    ):
        source.write_bytes(b"version 4")
        monkeypatch.setattr(calculators.subprocess, "run", run)
        with pytest.raises(RuntimeError, match=match):
            calculators._run_to_atomic_output(  # noqa: SLF001
                command, str(destination), source_paths=(str(source),)
            )
        assert destination.read_bytes() == b"complete"


@pytest.mark.parametrize(
    ("url", "resolved_url"),
    [
        (
            "https://example.com/model.ckpt?from=a.zip",
            "https://example.com/model.ckpt?from=a.zip",
        ),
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
    ],
)
def test_download_checkpoint_replaces_zero_byte_cache(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    url: str,
    resolved_url: str,
) -> None:
    """download_checkpoint redownloads zero-byte cached checkpoint files and raises on
    weights that don't match the YAML's checksum.
    """
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", f"{tmp_path}")
    model = Model["mace_mp_0"]
    patch_model_metadata(monkeypatch, model, {"checkpoint_url": url})

    def download_file_mock(destination_path: str, download_url: str) -> None:
        """Verify normalized URLs; the shared downloader owns authentication."""
        assert download_url == resolved_url
        Path(destination_path).write_bytes(b"checkpoint")

    monkeypatch.setattr(calculators, "download_file", download_file_mock)
    url_hash = hashlib.sha256(resolved_url.encode()).hexdigest()[:12]
    # cached under the enum name, which existing checkpoint caches use
    dest = tmp_path / f"mace_mp_0-{url_hash}.ckpt"
    dest.write_bytes(b"")

    assert Path(calculators.download_checkpoint(model)) == dest
    assert dest.read_bytes() == b"checkpoint"
    # a forced extension wins over the URL's
    forced = Path(calculators.download_checkpoint(model, ext=".pth"))
    assert forced == dest.with_suffix(".pth")

    sha256 = hashlib.sha256(b"checkpoint").hexdigest()
    metadata = {"checkpoint_url": url, "checkpoint_sha256": sha256}
    patch_model_metadata(monkeypatch, model, metadata)
    assert Path(calculators.download_checkpoint(model)) == dest
    dest.write_bytes(b"other cached weights")
    with pytest.raises(ValueError, match=r"has SHA-256 \w+, but .* YAML has"):
        calculators.download_checkpoint(model)
    dest.write_bytes(b"")  # downloaded again, but not the published weights either
    patch_model_metadata(monkeypatch, model, metadata | {"checkpoint_sha256": "0" * 64})
    with pytest.raises(ValueError, match=f"has SHA-256 {sha256}, but"):
        calculators.download_checkpoint(model)


def test_stage_checkpoint(tmp_path: Path) -> None:
    """Staging copies new weights and reuses a matching copy."""
    source, dest = tmp_path / "model.ckpt", tmp_path / "cache" / "model.ckpt"
    for weights in (b"weights-v1", b"weights-v2"):
        source.write_bytes(weights)
        calculators._stage_checkpoint(f"{source}", f"{dest}")  # noqa: SLF001
        assert dest.read_bytes() == weights
        dest_inode = os.stat(dest).st_ino
        calculators._stage_checkpoint(f"{source}", f"{dest}")  # noqa: SLF001
        assert os.stat(dest).st_ino == dest_inode  # cache hit: no os.replace


@pytest.mark.parametrize(
    ("model_name", "head", "checkpoint"),
    [
        ("mace_soyo_mptrj", "mptraj", "model.pth"),
        ("mace_soyo_oam", "salexmp", "model.pth"),
        ("mace_soyo_oam", "salexmp", "exported.pt2"),
    ],
)
def test_mace_soyo_exports_per_gpu_arch(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    model_name: str,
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
    stub_module(monkeypatch, "mace_soyo", MACESoyoCalculator=calc_cls)
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", f"{tmp_path}/fresh-cache")
    monkeypatch.setattr(calculators, "_run_to_atomic_output", exporter)
    path = f"{tmp_path}/{checkpoint}"
    with open(path, mode="wb") as file:
        file.write(b"weights")
    make_calc = CALCULATORS[model_name].make_calc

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
    """MenaCalculator stub: charge-dependent energy, stress if periodic, no caching."""

    implemented_properties: list[str] = [  # noqa: RUF012
        "energy",
        "free_energy",
        "forces",
        "stress",
    ]
    from_checkpoint_kwargs: dict[str, object] = {}  # noqa: RUF012
    csr_status = compile_status = _compile_mode = "on"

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

    @override
    def check_state(self, atoms: Atoms, tol: float = 1e-15) -> list[str]:
        """Also invalidate on info charge or u_flag changes."""
        # the real one keys its cache on u_flag too, else unflagged atoms always miss
        changes = super().check_state(atoms, tol=tol)
        old_info = {} if self.atoms is None else self.atoms.info
        if not changes and (
            self.last_charge != atoms.info.get("charge", 0)
            or old_info.get("u_flag") != atoms.info.get("u_flag")
        ):
            changes.append("info")
        return changes

    @override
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
    stub_module(monkeypatch, "lam4.calc", MenaCalculator=_FakeMenaCalc)
    stub_module(
        monkeypatch,
        "lam4.calc.runtime",
        setup_calc_compile=lambda calc, mode: setattr(calc, "compile_status", mode),
    )
    # as on a machine that can build the fused kernels on its first GPU only
    cuda_ext = SimpleNamespace(cuda_ext_enabled=lambda dev: dev == "cuda")
    cuda_ext._EXT_FAILED = {}  # noqa: SLF001
    stub_module(monkeypatch, "lam4.kernels", cuda_ext=cuda_ext)
    stub_module(
        monkeypatch,
        "lam4.registry.hubbard",  # O, F and V, Cr, Mn, Fe, Co, Ni, Mo, W
        MP_HUBBARD_ANIONS=frozenset({8, 9}),
        MP_HUBBARD_METALS=frozenset({23, 24, 25, 26, 27, 28, 42, 74}),
    )
    return lambda: CALCULATORS["mena_lam_6"].make_calc("cpu", checkpoint="ckpt.pt")


@pytest.mark.usefixtures("make_mena")
@pytest.mark.parametrize(
    ("device", "task", "compiled", "skin"),
    [
        ("cpu", "md", False, 0),
        ("cuda", "md", True, 0.6),
        ("cuda", "discovery", True, 0),  # changing cells never reuse a neighbor list
        ("cuda:1", "md", False, 0),  # no fused kernels
    ],
)
def test_mena_lam6_factory_honors_device_and_task(
    device: str, task: str, compiled: bool, skin: float
) -> None:
    """Mena-LAM-6 loads its checkpoint in strict FP32 with lot='mp' on the device and
    compiles where its fused kernels are available.
    """
    make_calc = CALCULATORS["mena_lam_6"].make_calc
    calc = make_calc(device, checkpoint="mena-lam6-v1.pt", task=task)
    assert isinstance(calc, _FakeMenaCalc)
    assert type(calc).from_checkpoint_kwargs == {
        "checkpoint": "mena-lam6-v1.pt",
        "device": device,
        "lot": "mp",
        "dtype": "float32",
        "precision": "fp32_ieee",
        "weights": "ema",
        "add_dispersion": False,
        "compile": compiled,
        "skin": skin,
    }
    assert vars(calc)[calculators.ACCELERATION_ATTR] == (
        ("mena_compiled",) if compiled else ()
    )


@pytest.mark.usefixtures("make_mena")
@pytest.mark.parametrize(
    ("cause", "reason", "recovers"),
    [
        ("csr_status", "AssertionError", False),
        ("compile_status", "parity", False),
        ("compile_status", "OutOfMemoryError", True),
        ("kernels", "libcudart.so.12 missing", False),
    ],
)
def test_mena_lam6_raises_on_fallback(cause: str, reason: str, recovers: bool) -> None:
    """A slower path that lam4 only warns about fails the calculation on CUDA, and later
    ones too unless the compiled model merely hit an error.
    """
    atoms = Atoms("Si")
    for device in ("cpu", "cuda"):
        atoms.calc = CALCULATORS["mena_lam_6"].make_calc(device, checkpoint="ckpt.pt")
        if cause == "kernels":
            failed = sys.modules["lam4.kernels"].cuda_ext._EXT_FAILED  # noqa: SLF001
            failed["lam4_cuda_csr"] = reason
        else:
            setattr(atoms.calc, cause, f"fallback: {reason}")
        if device == "cpu":
            assert atoms.get_potential_energy() == -1
        else:
            for _ in range(1 if recovers else 2):
                with pytest.raises(RuntimeError, match=rf"fell back.*{reason}"):
                    atoms.get_potential_energy()
                assert atoms.calc.results == {}
            if recovers:
                assert atoms.get_potential_energy() == -1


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
    assert isinstance(calc, _FakeMenaCalc)
    assert calc.u_flags == [expected_u_flag]
    assert "u_flag" not in atoms.info


def test_mena_lam6_cache_follows_info_changes(
    make_mena: Callable[[], Calculator],
) -> None:
    """check_state sees the u_flag copy: unchanged atoms cached, info changes not."""
    mol = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]], info={"charge": 0})
    mol.calc = calc = make_mena()
    assert mol.get_potential_energy() == mol.get_potential_energy() == -1.0
    mol.info["charge"] = 1
    assert mol.get_potential_energy() == -2.0
    assert isinstance(calc, _FakeMenaCalc)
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

    @staticmethod
    def collect(
        _outputs: tuple[object, list[object]],
    ) -> list[tuple[float, np.ndarray, np.ndarray]]:
        return [(-1.5, np.full((2, 3), 2.0), np.full(6, 3.0))]


def _race_evaluator(calc: Calculator) -> _FakeRaceEvaluator:
    """Check that the calculator uses the injected evaluator."""
    assert hasattr(calc, "evaluator")
    assert isinstance(calc.evaluator, _FakeRaceEvaluator)
    return calc.evaluator


@pytest.fixture
def make_race_v2(monkeypatch: pytest.MonkeyPatch) -> Callable[..., Calculator]:
    """Stub jax, cuequivariance_jax and race_v2 for the RACE v2 factory."""
    stub = partial(stub_module, monkeypatch)

    def make(
        device: str = "cpu",
        backend: str = "cpu",
        capability: str = "",
        tp_method: str = "",
        pad: str = "",
        **kwargs: str,
    ) -> Calculator:
        monkeypatch.setenv("RACE_V2_TP_METHOD", tp_method)
        monkeypatch.setenv("RACE_V2_PAD", pad)
        jax_device = SimpleNamespace(compute_capability=capability)
        stub("jax", devices=lambda: [jax_device], default_backend=lambda: backend)
        stub("cuequivariance_jax", segmented_polynomial=_fused_tp)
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

    monkeypatch.delenv("BAM_CORE_EXCLUSION", raising=False)
    for name in ("BAM_PREDICT_X64", "BAM_NEIGHBORS", "XLA_PYTHON_CLIENT_PREALLOCATE"):
        monkeypatch.setenv(name, "")  # restored after the factory sets them
    return make


@pytest.mark.parametrize(
    ("backend", "capability", "tp_method", "fused"),
    [
        ("cpu", "", "", False),
        ("gpu", "7.0", "", False),  # V100: no fused kernel
        ("gpu", "8.0", "", True),  # A100 (the κ runs)
        ("gpu", "12.0", "", True),
        ("gpu", "gfx90a", "", False),  # ROCm
        ("gpu", "9.0", "naive", False),
    ],
)
def test_race_v2_factory(
    backend: str,
    capability: str,
    tp_method: str,
    fused: bool,
    make_race_v2: Callable[..., Calculator],
) -> None:
    """float64 + default core exclusion, pure-JAX tensor products off Ampere+ GPUs."""
    atoms = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]], cell=[5] * 3, pbc=True)
    atoms.calc = calc = make_race_v2(
        backend=backend, capability=capability, tp_method=tp_method
    )
    assert atoms.get_potential_energy() == -1.5
    np.testing.assert_array_equal(atoms.get_forces(), np.full((2, 3), 2.0))
    np.testing.assert_array_equal(atoms.get_stress(), np.full(6, 3.0))
    evaluator = _race_evaluator(calc)
    assert evaluator.env == {
        "BAM_CORE_EXCLUSION": '{"H-H": 0.5}',
        "BAM_PREDICT_X64": "1",
    }
    assert "BAM_CORE_EXCLUSION" not in os.environ  # exported only while building
    [tp_in_call] = evaluator.tp_calls
    # the pure-JAX swap overrides whatever method race_v2 asks for
    method = "uniform_1d" if fused else "naive"
    assert tp_in_call(method="uniform_1d") == {"method": method}
    assert getattr(calc, calculators.ACCELERATION_ATTR) == (
        ("cuequivariance",) if fused else ()
    )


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
) -> None:
    """Ladder shapes by default, tight shapes per atom count that only grow."""
    calc = make_race_v2(pad=pad)
    evaluator = _race_evaluator(calc)
    positions = np.outer(range(n_atoms), [1, 0, 0])
    atoms = Atoms(f"H{n_atoms}", positions=positions, cell=[40] * 3, pbc=True)
    for n_edges in edge_counts:
        evaluator.n_edges = n_edges
        calc.calculate(atoms)
    assert evaluator.shapes == expected_shapes
    assert getattr(calc, calculators.ACCELERATION_ATTR) == (
        ("tight_padding",) if pad else ()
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
    assert _race_evaluator(make_race_v2()).env["BAM_CORE_EXCLUSION"] == "{}"
    assert os.environ["BAM_CORE_EXCLUSION"] == "{}"


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"dtype": "float32"}, "float64 only"),
        ({"device": "cuda", "backend": "cpu"}, "JAX runs on 'cpu'"),
        ({"tp_method": "fused"}, "must be naive or uniform_1d"),
    ],
)
def test_race_v2_factory_rejects_bad_setups(
    kwargs: dict[str, str], match: str, make_race_v2: Callable[..., Calculator]
) -> None:
    """float32, CUDA without a JAX GPU backend and unknown TP methods fail fast."""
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
    with pytest.raises(ValueError, match="fully periodic"):
        atoms.calc.calculate()
    with pytest.raises(ValueError, match=match):
        atoms.get_potential_energy()


class _FakeILMLIP(EMT):
    """EMT with the engine and kernel metadata provided by ilmlip."""

    engine: str
    kernels: str


@pytest.fixture
def ilmlip_stub(monkeypatch: pytest.MonkeyPatch) -> Mock:
    """Stub ilmlip.load_calculator: EMT tagged with the engine and kernels it runs."""

    def load(*_args: object, engine: str, kernels: str = "", **_kwargs: object) -> EMT:
        calc = _FakeILMLIP()
        calc.engine, calc.kernels = engine, kernels or "cpu"
        return calc

    loader = Mock(side_effect=load)
    stub_module(monkeypatch, "ilmlip", load_calculator=loader)
    return loader


@pytest.mark.parametrize(
    ("device", "dtype", "engine_kwargs", "fallback"),
    [
        ("cpu", "float32", {"engine": "cpp"}, ("torch", "cpu")),
        ("cuda", "float32", {"engine": "jax", "kernels": "fused"}, ("jax", "xla")),
        ("cuda", "float64", {"engine": "jax", "kernels": "fused"}, ("torch", "cpu")),
    ],
)
def test_ilmlip_engine_and_dtype_routing(
    ilmlip_stub: Mock,
    device: str,
    dtype: str,
    engine_kwargs: dict[str, str],
    fallback: tuple[str, str],
) -> None:
    """CPU runs C++, CUDA JAX with fused kernels; load-time engine fallbacks raise."""
    calc = calculators._ilmlip(device, checkpoint="/ckpt/s.pt", dtype=dtype)  # noqa: SLF001
    ilmlip_stub.assert_called_once_with(
        "/ckpt/s.pt", device=device, dtype=dtype, **engine_kwargs
    )
    expected = ("cuequivariance",) if device == "cuda" else None
    assert getattr(calc, calculators.ACCELERATION_ATTR, None) == expected
    assert isinstance(calc, _FakeILMLIP)
    calc.engine, calc.kernels = fallback
    ilmlip_stub.side_effect = lambda *_args, **_kwargs: calc
    with pytest.raises(RuntimeError, match=f"fell back to the {fallback[0]} engine"):
        calculators._ilmlip(device, checkpoint="/ckpt/s.pt", dtype=dtype)  # noqa: SLF001


def test_ilmlip_guarded_calculate(ilmlip_stub: Mock) -> None:
    """Matches the wrapped model; collapsed cells and mid-run XLA kernels raise."""

    class SwitchingEMT(_FakeILMLIP):
        switch = False

        @override
        def calculate(self, *args: object, **kwargs: object) -> None:
            super().calculate(*args, **kwargs)
            if self.switch:
                self.kernels = "xla"

    calc = SwitchingEMT()
    calc.engine, calc.kernels = "jax", "fused"
    ilmlip_stub.side_effect = lambda *_args, **_kwargs: calc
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

    calc.switch = True  # like ilmlip's JaxCalculator on a compile failure
    atoms.rattle(seed=0)
    with pytest.raises(
        RuntimeError, match=r"fell back to the jax engine \(kernels xla\)"
    ):
        atoms.get_potential_energy()
    assert wrapped.results == {}


class ForgetfulEMT(EMT):
    """EMT that returns only the requested property and forgets the structure, so ASE
    evaluates it again for every property.
    """

    n_evals = 0

    @override
    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: Sequence[str] = ("energy",),
        system_changes: Sequence[str] = tuple(all_changes),
    ) -> None:
        assert self.results == {}  # none of an earlier structure's may be left
        super().calculate(atoms, properties, system_changes)
        self.n_evals, self.atoms = self.n_evals + 1, None
        self.results = {key: self.results[key] for key in properties}


def assert_evaluates_once(calc: Calculator) -> ForgetfulEMT:
    """Each structure must cost the wrapped calculator one evaluation and give EMT's
    own values. Returns that calculator.
    """
    assert isinstance(calc, calculators.SingleEvaluation)
    model = calc.calculator
    assert isinstance(model, ForgetfulEMT)
    atoms = bulk("Cu", cubic=True)
    for n_evals in (1, 2):
        atoms.rattle(0.1, seed=n_evals)
        results = []
        for atoms.calc in (EMT(), calc):
            energy, stress = atoms.get_potential_energy(), atoms.get_stress()
            results.append([energy, *stress, *atoms.get_forces().ravel()])
        # EMT sums neighbors in another order after an update: 2e-14 at most
        np.testing.assert_allclose(*results, rtol=0, atol=1e-12)
        assert model.n_evals == n_evals
    return model


def test_forgetful_calculators_evaluate_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """ALIGNN-FF and MOBIUS don't repeat the model for each property."""
    module = "alignn.ff.calculators"
    stub_module(
        monkeypatch, module, AlignnAtomwiseCalculator=lambda **_: ForgetfulEMT()
    )
    module = "rune.mobius.plugin"
    stub_module(monkeypatch, module, build_calculator=lambda *_, **__: ForgetfulEMT())
    monkeypatch.setattr(calculators, "_extract_single_model", lambda path, _dirs: path)
    for loader in (calculators._alignn, calculators._rune_mobius):  # noqa: SLF001
        assert_evaluates_once(loader("cpu", "weights"))


def test_hyff_task_routing_and_budget_errors_propagate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """HyFF stays eager off CUDA MD, make_calculator routes task='md' to the labeled
    compiled fp32 engine, and its per-process engine budget error propagates.
    """

    class BudgetError(RuntimeError):
        pass

    class FakeHyFFCalculator(ForgetfulEMT):
        def __init__(self, _model_name: str, *, engine: str, **options: object) -> None:
            super().__init__()
            options.pop("weights"), options.pop("device")
            self.engine, self.options, self.eager_loaded = engine, options, False

        def _ensure_eager(self) -> None:
            self.eager_loaded = True

        @override
        def calculate(self, *args: Any, **kwargs: Any) -> None:
            if self.engine == "fast":
                raise BudgetError("attempt_limit")
            super().calculate(*args, **kwargs)

    stub_module(
        monkeypatch,
        "torch",
        backends=SimpleNamespace(
            cuda=SimpleNamespace(matmul=SimpleNamespace(allow_tf32=True)),
            cudnn=SimpleNamespace(allow_tf32=True),
        ),
        set_float32_matmul_precision=lambda _prec: None,
    )
    stub_module(monkeypatch, "hyff.calculator", HyFFCalculator=FakeHyFFCalculator)
    pkg_dir = tmp_path / "pkg_ckpts"
    for name in ("mat-pro", "mat-flash"):
        (pkg_dir / name).mkdir(parents=True)
        (pkg_dir / name / "weights.json").write_text("{}", encoding="utf-8")
    stub_module(monkeypatch, "hyff.registry", PACKAGE_CHECKPOINTS=pkg_dir)
    stub_module(
        monkeypatch,
        "hyff.weights",
        entry_path=Path,
        config_path=lambda path: path.with_suffix(".json"),
    )

    ckpt = tmp_path / "weights.safetensors"
    ckpt.write_bytes(b"weights")

    for model in (Model["hyff_mat_pro_v1_5"], Model["hyff_mat_flash_v1_5"]):
        # non-MD tasks and CPU MD stay eager and unlabeled
        for device, task in (("cuda", None), ("cuda", "phonons"), ("cpu", "md")):
            calc = calculators.make_calculator(
                model, device=device, checkpoint=str(ckpt), task=task
            )
            model_calc = assert_evaluates_once(calc)
            assert isinstance(model_calc, FakeHyFFCalculator)
            assert (model_calc.engine, model_calc.options) == ("eager", {})
            assert getattr(calc, calculators.ACCELERATION_ATTR, ()) == ()
        md_calc = calculators.make_calculator(
            model, device="cuda", checkpoint=str(ckpt), task="md"
        )
        assert isinstance(md_calc, FakeHyFFCalculator)
        assert (md_calc.engine, md_calc.options) == ("fast", {"precision": "fp32"})
        assert md_calc.eager_loaded
        assert getattr(md_calc, calculators.ACCELERATION_ATTR) == ("hyff_compiled",)

    # a full engine budget fails the run instead of silently switching to eager
    atoms = bulk("Cu", "fcc", a=3.6)
    atoms.calc = md_calc
    with pytest.raises(BudgetError, match="attempt_limit"):
        atoms.get_potential_energy()
    assert md_calc.engine == "fast"
