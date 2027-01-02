"""Registry of MLIP ASE calculators shared across benchmark tasks.

Runners layer each model's YAML calculator packages onto their own Python 3.14
env via CalcSpec.uv_run_cmd (uv run --with, or --project for override-heavy stacks
like EquFlash).
Factories import packages lazily so listing models needs only core deps.

CALCULATORS is keyed by Model enum names. Model is a StrEnum valued by those names,
so ``CALCULATORS[model]`` looks a model up by its enum member. The one non-Model key is
the 'emt' debug calculator (see CalcModel).
"""

import argparse
import contextlib
import functools
import hashlib
import inspect
import json
import os
import platform
import re
import shutil
import signal
import socket
import subprocess
import sys
import time
import tomllib
import warnings
import zipfile
from collections.abc import Callable, Iterator, Mapping, MutableMapping, Sequence
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
from typing import Any, Literal, override
from urllib.parse import urlsplit

import numpy as np
from ase import Atoms
from ase.calculators.calculator import (
    Calculator,
    PropertyNotImplementedError,
    all_changes,
)
from filelock import FileLock
from packaging.requirements import Requirement
from packaging.specifiers import SpecifierSet
from packaging.utils import canonicalize_name

from matbench_discovery import DEFAULT_CACHE_DIR, ROOT, atomic_output_path, file_digest
from matbench_discovery.enums import MODELS_DIR, Model
from matbench_discovery.remote.download import download_file
from matbench_discovery.runs import (
    detect_runtime,
    package_versions,
    run_environment,
)

# a registered model, or the YAML-less CPU EMT calculator runners use for smoke tests
type CalcModel = Model | Literal["emt"]

CHECKPOINT_DIR = f"{DEFAULT_CACHE_DIR}/model-checkpoints"
# generous: AOTInductor exports (TACE) compile every kernel ahead of time
DERIVED_ARTIFACT_TIMEOUT_SEC = 30 * 60
# attribute factories set on calculators to record the acceleration they enabled
ACCELERATION_ATTR = "mbd_acceleration"


def _with_acceleration(calculator: Calculator, *flags: str) -> Calculator:
    """Record a factory's enabled acceleration paths for the cost labels."""
    vars(calculator)[ACCELERATION_ATTR] = tuple(flags)
    return calculator


class SingleEvaluation(Calculator):
    """Get energy, forces and stress from one model evaluation, for calculators that
    otherwise repeat it for every property (2-10x per relaxation step, twice per MD
    step that records stress).
    """

    def __init__(self, calculator: Calculator) -> None:
        """Wrap a calculator."""
        super().__init__()
        self.calculator = calculator
        self.implemented_properties = calculator.implemented_properties

    @override
    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: Sequence[str] = ("energy",),
        system_changes: Sequence[str] = all_changes,
    ) -> None:
        """One evaluation of the wrapped calculator for energy, forces and stress
        (dropped for good if it raises PropertyNotImplementedError).
        """
        super().calculate(atoms, properties, system_changes)
        inner, wanted = self.calculator, {*properties, "energy", "forces", "stress"}
        while True:
            inner.results = {}  # no result of an earlier structure survives
            try:
                inner.calculate(
                    self.atoms,
                    sorted(wanted & {*self.implemented_properties}),
                    system_changes,
                )
                break
            except PropertyNotImplementedError:
                if "stress" not in self.implemented_properties:
                    raise
                # declared stress it can't compute here: stop asking for it
                self.implemented_properties = [
                    prop for prop in self.implemented_properties if prop != "stress"
                ]
        self.results = dict(inner.results)


def _is_non_empty_file(path: str) -> bool:
    """Return whether path exists and has non-zero size."""
    return os.path.isfile(path) and os.path.getsize(path) > 0


def _file_state(path: str) -> tuple[int, int, int]:
    """Return cheap fields that change whenever normal file writes occur."""
    file_stat = os.stat(path)
    return file_stat.st_size, file_stat.st_mtime_ns, file_stat.st_ctime_ns


def download_checkpoint(model: Model, ext: str | None = None) -> str:
    """Download a model's weights from its YAML checkpoint_url to a local cache
    and return the path. Normalizes HuggingFace /blob/ to /resolve/ and
    sciebo share links to direct downloads; figshare URLs are handled by
    download_file. Cached after the first call. Raises if the file, new or cached,
    doesn't match the YAML's checkpoint_sha256.

    Args:
        model: Model whose YAML carries checkpoint_url. Its enum name prefixes the
            cached file name.
        ext: Force this file extension (e.g. '.pth' for deepmd, whose loader picks
            its backend by suffix). Defaults to the extension parsed from the URL.
    """
    url = model.metadata["checkpoint_url"]
    if not url:
        raise ValueError(f"{model} has no checkpoint_url in its YAML")
    parsed = urlsplit(url)
    hostname = parsed.hostname or ""
    if hostname == "huggingface.co":
        parsed = parsed._replace(path=parsed.path.replace("/blob/", "/resolve/"))
    if hostname.endswith(".sciebo.de") and not parsed.path.endswith("/download"):
        parsed = parsed._replace(path=f"{parsed.path}/download")
    if hostname == "github.com":  # serve the raw file, not the HTML page
        parsed = parsed._replace(path=parsed.path.replace("/blob/", "/raw/"))
    url = parsed.geturl()

    suffix = ext or os.path.splitext(urlsplit(url).path)[1] or ".ckpt"
    url_hash = hashlib.sha256(url.encode()).hexdigest()[:12]
    dest = f"{CHECKPOINT_DIR}/{model.name}-{url_hash}{suffix}"
    os.makedirs(CHECKPOINT_DIR, exist_ok=True)
    # serialize concurrent same-model downloads: parallel array tasks otherwise race on
    # download_file's temp-file rename, leaving losers with a vanished .part file
    with FileLock(f"{dest}.lock"):
        if not _is_non_empty_file(dest):
            download_file(dest, url)
    if not _is_non_empty_file(dest):
        raise RuntimeError(
            f"Empty checkpoint for {model} downloaded from {url} to {dest}"
        )
    sha256 = model.metadata.get("checkpoint_sha256")
    if sha256 and (actual := file_digest(dest)) != sha256:
        raise ValueError(
            f"{dest} has SHA-256 {actual}, but {model}'s YAML has {sha256}"
        )
    return dest


def _stage_checkpoint(source: str, dest: str) -> None:
    """Atomically stage a resolved checkpoint in a framework-specific cache.

    This bypasses framework downloaders that a WAF may serve as empty files.
    """
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    with FileLock(f"{dest}.lock"):
        if _is_non_empty_file(dest) and file_digest(dest) == file_digest(source):
            return
        with atomic_output_path(dest) as tmp_dest:
            shutil.copy(source, tmp_dest)


def _native_target(device: str) -> str:
    """OS, CPU arch and device (CUDA compute capability) keying compiled-model (AOTI)
    caches, which a Linux container on a Mac or mixed-arch cluster nodes may share.
    """
    kind = device.split(":", 1)[0]
    if kind == "cuda":
        import torch

        kind += "-sm" + "".join(map(str, torch.cuda.get_device_capability(device)))
    return f"{sys.platform}-{platform.machine()}-{kind}"


def _run_to_atomic_output(
    command: Sequence[str],
    dest: str,
    *,
    source_paths: Sequence[str] = (),
    tool_packages: Sequence[str] = (),
    env_overrides: Mapping[str, str] | None = None,
    timeout_sec: int = DERIVED_ARTIFACT_TIMEOUT_SEC,
) -> None:
    """Atomically cache the {output} of command by its text, source contents and tool
    versions.

    env_overrides reach the child process only (never os.environ). They are not part
    of the cache recipe, so callers must encode them in dest to keep variants apart.
    """
    cache_dir, file_name = os.path.split(dest)
    os.makedirs(cache_dir, exist_ok=True)
    tmp_dest = f"{cache_dir}/.tmp.{file_name}"  # exporters need dest's extension
    identity_path = f"{dest}.sha256"
    tool_versions = []
    for package in tool_packages:
        try:
            tool_versions.append((package, version(package)))
        except PackageNotFoundError:
            tool_versions.append((package, "unknown"))
    # waiters hash inside the lock, so they reuse what its holder just wrote
    with FileLock(f"{dest}.lock"):
        source_states = [_file_state(path) for path in source_paths]
        recipe = (
            # the interpreter path varies per uv run; tool_packages pin the environment
            tuple("python" if arg == sys.executable else arg for arg in command),
            tuple(map(file_digest, source_paths)),
            tuple(tool_versions),
        )
        recipe_hash = hashlib.sha256(repr(recipe).encode()).hexdigest()
        if _is_non_empty_file(dest) and os.path.isfile(identity_path):
            with open(identity_path, encoding="utf-8") as file:
                if file.read() == f"{recipe_hash}\n{file_digest(dest)}":
                    return
        if os.path.isfile(tmp_dest):  # left by a killed run
            os.remove(tmp_dest)
        try:
            subprocess.run(
                [tmp_dest if arg == "{output}" else arg for arg in command],
                check=True,
                timeout=timeout_sec,
                env={**os.environ, **env_overrides} if env_overrides else None,
            )
            if not _is_non_empty_file(tmp_dest):
                raise RuntimeError(f"{' '.join(command)} wrote no output")
            if [_file_state(path) for path in source_paths] != source_states:
                raise RuntimeError(f"Source changed while creating {dest}")
            output_hash = file_digest(tmp_dest)
            os.replace(tmp_dest, dest)
            with open(identity_path, mode="w", encoding="utf-8") as file:
                file.write(f"{recipe_hash}\n{output_hash}")
        finally:
            if os.path.isfile(tmp_dest):
                os.remove(tmp_dest)


@functools.cache
def runner_provided_packages() -> frozenset[str]:
    """Canonical names of packages the shared runner environments already install.

    These are matbench-discovery plus its unconditional pyproject.toml dependencies,
    read from this checkout (which the runners install), not from possibly stale
    installed metadata. Model YAML pins of these packages
    are submission provenance only: the runners need their own (Python 3.14) versions.
    """
    with open(f"{ROOT}/pyproject.toml", mode="rb") as file:
        dependencies = tomllib.load(file)["project"]["dependencies"]
    requirements = map(Requirement, dependencies)
    return frozenset(
        {"matbench-discovery"}
        | {canonicalize_name(req.name) for req in requirements if req.marker is None}
    )


def cpu_requirement(dep: str) -> str | None:
    """CPU build of a requirement: None for CUDA-only wheels (*-cu12, *-cuda12x,
    *-cuda12-plugin), without CUDA extras (jax[cuda12]) and local versions (+cu126).
    """
    req = Requirement(dep)
    if re.search(r"-cu(da)?\d+x?(-plugin|-pjrt)?$", canonicalize_name(req.name)):
        return None
    req.extras = {
        extra
        for extra in req.extras
        if not re.match(r"(and-)?cu(da)?\d*$", extra, re.IGNORECASE)
    }
    local_cuda = r"\+[\w.]*cu\d+[\w.]*"
    req.specifier = SpecifierSet(
        re.sub(local_cuda, "", str(req.specifier), flags=re.IGNORECASE)
    )
    return str(req)


@dataclass(frozen=True)
class CalcSpec:
    """A registered MLIP calculator and its YAML-owned runtime environment."""

    make_calc: Callable[..., Calculator]
    deps: tuple[str, ...] = ()  # YAML environment.dependencies (submission provenance)
    find_links: tuple[str, ...] = ()  # uv --find-links (e.g. PyG/dgl wheel pages)
    extra_index_url: tuple[str, ...] = ()  # uv --extra-index-url entries
    project: str | None = None
    uv_config: str | None = None  # uv.toml next to the model YAML (uv --config-file)
    auto_checkpoint: bool = False
    checkpoint_ext: str | None = None
    worker_python: str | None = None  # deps go in this worker Python (_tf_worker_spec)

    def runner_deps(self, *, cpu: bool = False) -> tuple[str, ...]:
        """YAML dependencies minus packages the shared runner env already provides.

        Runners pin their own Python (>=3.14 per their PEP 723 headers) plus ase,
        numpy, pymatgen, etc. via matbench-discovery, so only model-specific
        calculator packages (incl. torch) are layered on with uv --with. cpu=True
        swaps CUDA builds for CPU ones (see cpu_requirement).
        """
        if self.worker_python:
            return ()
        provided = runner_provided_packages()
        deps = (
            dep
            for dep in self.deps
            if canonicalize_name(Requirement(dep).name) not in provided
        )
        return tuple(filter(None, map(cpu_requirement, deps))) if cpu else tuple(deps)

    def uv_run_cmd(self, script: str, *args: str) -> list[str]:
        """Uv run command that resolves this model's env and runs the script.

        With project, that pyproject owns resolution (incl. Python and
        override-dependencies); YAML dependencies stay for display only. Otherwise
        the script's PEP 723 header picks Python and core packages, and runner_deps,
        find_links and extra indexes add the model's calculator stack: CPU builds for a
        --dry-run without an NVIDIA driver (CUDA kernel wheels fail to load there).
        """
        if self.project:
            mode = ["--project", self.project, "--isolated", "python"]
        else:
            cpu = "--dry-run" in args and shutil.which("nvidia-smi") is None
            url = functools.partial(re.sub, r"(?<=[+/])cu\d+", "cpu") if cpu else str
            pairs = (
                *(("--with", dep) for dep in self.runner_deps(cpu=cpu)),
                *(("--find-links", url(link)) for link in self.find_links),
                *(("--extra-index-url", url(index)) for index in self.extra_index_url),
                *((("--config-file", self.uv_config),) if self.uv_config else ()),
            )
            mode = ["--no-project", *(tok for pair in pairs for tok in pair)]
        return ["uv", "run", *mode, script, *args]


def _runtime_calc_spec(
    make_calc: Callable[..., Calculator],
    *,
    auto_checkpoint: bool = False,
    checkpoint_ext: str | None = None,
) -> Callable[[Model], CalcSpec]:
    """Lazy CalcSpec factory that reads environment from the model YAML.

    _CalcRegistry calls it with the Model it is registered under, whose YAML needs an
    environment block. Debug-only keys like emt (no YAML) register an eager CalcSpec.
    """

    def build(model: Model) -> CalcSpec:
        """Build the CalcSpec from the model YAML's environment block."""
        environment = model.metadata["environment"]
        uv_config = f"{MODELS_DIR}/{model.family}/uv.toml"
        return CalcSpec(
            make_calc,
            deps=tuple(environment["dependencies"]),
            find_links=tuple(environment.get("find_links", ())),
            extra_index_url=tuple(environment.get("extra_index_urls", ())),
            project=environment.get("project"),
            uv_config=uv_config if os.path.isfile(uv_config) else None,
            auto_checkpoint=auto_checkpoint,
            checkpoint_ext=checkpoint_ext,
        )

    return build


def _tf_worker_spec(*worker_args: str) -> Callable[[Model], CalcSpec]:
    """Lazy spec for a TensorFlow model (its TF, Keras 2 and ase pins clash with the
    runner env): its YAML dependencies on its YAML python_version build a separate
    interpreter running models/tf_worker.py with worker_args, which WorkerCalculator
    talks to.
    """

    def build(model: Model) -> CalcSpec:
        """Build the worker command from the model YAML's environment block."""
        environment = model.metadata["environment"]
        deps = tuple(environment["dependencies"])
        worker_python = environment["python_version"]

        def make_calc(device: str) -> Calculator:
            """Start the model worker on the CPU or the first visible GPU."""
            if device not in {"cpu", "cuda"}:
                raise ValueError(
                    f"{model} worker runs on 'cpu' or 'cuda', got {device=}: pick a "
                    "GPU with CUDA_VISIBLE_DEVICES"
                )
            # TensorFlow's and-cuda extra adds the CUDA libraries its wheel lacks
            worker_deps = (
                dep.replace("tensorflow==", "tensorflow[and-cuda]==")
                if device == "cuda"
                else dep
                for dep in deps
            )
            command = [
                *("uv", "run", "--no-project", "--python", worker_python),
                *(arg for dep in worker_deps for arg in ("--with", dep)),
                *("python", f"{MODELS_DIR}/tf_worker.py", device, *worker_args),
            ]
            return WorkerCalculator(command, [Requirement(dep).name for dep in deps])

        return CalcSpec(make_calc, deps=deps, worker_python=worker_python)

    return build


def _checkpoint_spec(
    make_calc: Callable[..., Calculator],
    *,
    ext: str | None = None,
) -> Callable[[Model], CalcSpec]:
    """Lazy YAML-backed spec whose checkpoint downloads from the YAML checkpoint_url."""
    return _runtime_calc_spec(make_calc, auto_checkpoint=True, checkpoint_ext=ext)


def _named_spec(
    factory: Callable[[Model], Callable[..., Calculator]],
    spec: Callable[..., Callable[[Model], CalcSpec]] = _runtime_calc_spec,
    **spec_kwargs: str | None,
) -> Callable[[Model], CalcSpec]:
    """Lazy spec (built by spec, e.g. _checkpoint_spec) whose calculator factory
    needs the Model itself.
    """

    def build(model: Model) -> CalcSpec:
        """Build factory(model) into the CalcSpec for model."""
        return spec(factory(model), **spec_kwargs)(model)

    return build


class _CalcRegistry(MutableMapping[str, CalcSpec]):
    """Resolve lazy CalcSpec builders on first [] / .get / .items()."""

    def __init__(
        self, mapping: dict[str, CalcSpec | Callable[[Model], CalcSpec]]
    ) -> None:
        """Store resolved specs or lazy builders keyed by Model enum name."""
        self._data = mapping

    @override
    def __getitem__(self, key: str) -> CalcSpec:
        """Return the CalcSpec for key, building and caching a lazy entry once."""
        value = self._data[key]
        if not isinstance(value, CalcSpec):
            self._data[key] = value = value(Model[key])
        return value

    @override
    def __setitem__(self, key: str, value: CalcSpec) -> None:
        """Register a resolved spec under key."""
        self._data[key] = value

    @override
    def __delitem__(self, key: str) -> None:
        """Remove a registered calculator."""
        del self._data[key]

    @override
    def __contains__(self, key: object) -> bool:
        """Return whether key is registered, without building its spec."""
        return key in self._data

    @override
    def __iter__(self) -> Iterator[str]:
        """Iterate over registered keys without building their specs."""
        return iter(self._data)

    @override
    def __len__(self) -> int:
        """Return the number of registered calculators."""
        return len(self._data)


def resolve_checkpoint(model: CalcModel, checkpoint: str | None = None) -> str | None:
    """Resolve and validate an explicit or registry-managed checkpoint file."""
    spec = CALCULATORS[model]
    if checkpoint is not None:
        checkpoint = os.path.abspath(checkpoint)
        if not _is_non_empty_file(checkpoint):
            raise FileNotFoundError(f"Checkpoint file not found or empty: {checkpoint}")
        return checkpoint
    if model == "emt" or not spec.auto_checkpoint:
        return None
    return download_checkpoint(model, ext=spec.checkpoint_ext)


def resolve_device(model: CalcModel, device: str | None = None) -> str:
    """Resolve an explicit device, else 'cuda' if a GPU is visible to torch. EMT,
    TensorFlow workers (which need an explicit 'cuda') and non-torch backends without
    torch installed (JAX nequix ignores the device) get 'cpu'.
    """
    if device is not None:
        return device
    if model == "emt" or CALCULATORS[model].worker_python:
        return "cpu"
    try:
        import torch
    except ImportError:
        return "cpu"
    return "cuda" if torch.cuda.is_available() else "cpu"


def _mace(checkpoint: str) -> Callable[[str, str], Calculator]:
    """MACE-MP foundation model by name, on NVIDIA GPUs with OpenEquivariance kernels,
    in MD also compiled and with cuEquivariance ones.
    """

    def make_calc(
        device: str, dtype: str = "float64", task: str | None = None
    ) -> Calculator:
        """Load the MACE model on device in the requested dtype."""
        import torch
        from mace.calculators import mace_mp

        # the kernels are built for CUDA only; ROCm torch also reports "cuda"
        accelerate = device.startswith("cuda") and torch.version.hip is None
        # compiled MACE pads every structure to the largest one so far, which slows down
        # relaxations of many sizes (time MD systems in separate processes, too)
        compiled = accelerate and task == "md"
        calc = mace_mp(
            model=checkpoint,
            device=device,
            default_dtype=dtype,
            enable_oeq=accelerate,
            enable_cueq=compiled,
            compile_mode="default" if compiled else None,
        )
        labels = ["openequivariance"] if accelerate else []
        if compiled:
            labels = ["cuequivariance", *labels, "torch_compile"]
        return _with_acceleration(calc, *labels)

    return make_calc


def _atomicflow(device: str, checkpoint: str) -> Calculator:
    """Warm-start ASE FIRE with five force-free AtomicFlow updates."""
    import torch
    from ase.optimize import FIRE
    from prophet_flow.calculator import AtomicFlowCalculator

    from matbench_discovery.relaxation import CachedFrechetCellFilter

    class AtomicFlow(AtomicFlowCalculator):
        """Use the same checkpoint for flow and conservative refinement."""

        def relax(self, atoms: Atoms) -> tuple[int, bool]:
            """Count flow updates and FIRE steps, testing the filtered forces."""
            flow_steps = self._warm_start(atoms)
            target = CachedFrechetCellFilter(atoms)
            optimizer = FIRE(target, maxstep=0.20, logfile=None)
            max_steps = 100
            for step in range(max_steps + 1):
                forces = target.get_forces()
                fmax = float(np.linalg.norm(forces, axis=1).max())
                if not np.isfinite(fmax):
                    raise ValueError("Non-finite AtomicFlow filtered forces")
                if fmax <= 0.02:
                    return flow_steps + step, True
                if step == max_steps:
                    break
                optimizer.step()
            return flow_steps + max_steps, False

        @torch.no_grad()
        def _warm_start(self, atoms: Atoms) -> int:
            """Update the lattice and positions before differentiating the PES."""
            if self.cascade is None:
                raise ValueError("Relaxation requires the full AtomicFlow checkpoint")
            if not atoms.pbc.all() or atoms.cell.rank != 3 or not len(atoms):
                raise ValueError("AtomicFlow relaxation requires a periodic 3D crystal")
            numbers = atoms.get_atomic_numbers()
            cell = atoms.cell.array.astype(np.float32)
            frac = atoms.get_scaled_positions().astype(np.float32) % 1.0
            species = self.pes_model.map_atomic_numbers(
                torch.as_tensor(numbers, device=self.device)
            )
            result = self.cascade.relax_and_readout_batch(
                species=species,
                frac_coords=torch.as_tensor(frac, device=self.device),
                cell=torch.as_tensor(cell[None], device=self.device),
                batch=torch.zeros(len(atoms), dtype=torch.long, device=self.device),
                enable_dft_corrector=None,
            )
            if result["teacher_calls"] or result["teacher_fire_steps"]:
                raise RuntimeError(
                    "Unexpected teacher use during AtomicFlow relaxation"
                )
            final_cell = result["cell_relaxed"][0].cpu().numpy()
            final_frac = result["frac_relaxed"].cpu().numpy().astype(float) % 1.0
            energy = float(result["raw_energy_eV"].item())
            if not (
                np.isfinite(final_cell).all()
                and np.isfinite(final_frac).all()
                and np.isfinite(energy)
            ):
                raise ValueError("Non-finite AtomicFlow prediction")
            atoms.set_cell(final_cell)
            atoms.set_scaled_positions(final_frac)
            return int(self.cascade.macro_steps + self.cascade.micro_steps)

    calc = AtomicFlow(checkpoint_path=checkpoint, device=device)
    # falls back to 2x slower e3nn tensor products on ROCm and without the package
    return _with_acceleration(calc, *(("openequivariance",) if calc.use_kernel else ()))


def _rune_mobius(device: str, checkpoint: str) -> Calculator:
    """Load RUNE's Möbius calculator from its public inference checkpoint."""
    from rune.mobius.plugin import build_calculator

    return SingleEvaluation(build_calculator(checkpoint, device=device))


def _mace_soyo(head: str) -> Callable[..., Calculator]:
    """Export a MACE-SOYO checkpoint to an AOTI package once per GPU arch."""

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Export (once per GPU arch) and load the MACE-SOYO AOTI package."""
        import mace_soyo
        import torch
        from ase.build import bulk
        from ase.io import write

        if torch.device(device).type != "cuda":
            raise ValueError(f"MACE-SOYO requires CUDA, got {device=}")
        package = checkpoint
        if not checkpoint.endswith(".pt2"):
            # the exporter traces the model on an example structure (versioned by name)
            os.makedirs(CHECKPOINT_DIR, exist_ok=True)
            example = f"{CHECKPOINT_DIR}/mace-soyo-export-si-v1.extxyz"
            with FileLock(f"{example}.lock"):
                if not _is_non_empty_file(example):
                    silicon = bulk("Si", "diamond", a=5.43, cubic=True)
                    write(f"{example}.tmp", silicon, format="extxyz")
                    os.replace(f"{example}.tmp", example)
            digest = file_digest(checkpoint)
            target = _native_target(device)
            package = f"{CHECKPOINT_DIR}/mace-soyo-{digest[:16]}-{target}-fp32.pt2"
            _run_to_atomic_output(
                [
                    *(sys.executable, "-m", "mace_soyo.export.AOTI_export"),
                    *("--ckpt-path", checkpoint, "--structure-file", example),
                    *("--output-path", "{output}", "--device", device),
                    *("--dtype", "float32"),
                ],
                package,
                source_paths=(checkpoint,),
                tool_packages=(
                    *("mace-soyo", "torch", "cuequivariance", "cuequivariance-torch"),
                    *("cuequivariance-ops-torch-cu12", "nvalchemi-toolkit-ops"),
                    "warp-lang",
                ),
            )
        calc = mace_soyo.MACESoyoCalculator(
            package_path=package, head=head, device=device, use_d3=False
        )
        return _with_acceleration(calc, "cuequivariance", "torch_aot_inductor")

    return make_calc


def _orb(variant: str) -> Callable[[str], Calculator]:
    """ORB pretrained model by registry variant name."""

    def make_calc(device: str) -> Calculator:
        """Load the ORB model and move it to device."""
        import torch
        from orb_models.forcefield.inference.calculator import ORBCalculator
        from orb_models.forcefield.pretrained import ORB_PRETRAINED_MODELS

        # orb-models defaults to float32-high, i.e. TF32 matmuls on Ampere+ GPUs, which
        # round lattice vectors (and orb-models 0.4.3's float32 cdist; 0.5.4 casts to
        # float64) to 11 significant bits:
        # systematic force errors up to 0.1 eV/A and zero-force dimer gaps
        model, atoms_adapter = ORB_PRETRAINED_MODELS[variant](
            device=device, precision="float32-highest"
        )
        # the default knn_alchemi edge builder runs NVIDIA Warp kernels, which have
        # no ROCm build (ROCm torch also reports "cuda"); brute force builds the same
        # kNN graph
        edge_method = "knn_brute_force" if torch.version.hip else None
        return ORBCalculator(
            model, atoms_adapter, edge_method=edge_method, device=device
        )

    return make_calc


def _mattersim(checkpoint: str) -> Callable[[str], Calculator]:
    """MatterSim model by checkpoint name (MatterSim downloads it itself)."""

    def make_calc(device: str) -> Calculator:
        """Load the MatterSim calculator on device."""
        from mattersim.forcefield import MatterSimCalculator

        return MatterSimCalculator(load_path=checkpoint, device=device)

    return make_calc


def _sevennet_checkpoint(
    device: str, checkpoint: str, modal: str | None = "mpa"
) -> Calculator:
    """SevenNet by package model name or path, with OpenEquivariance on NVIDIA GPUs and
    (for multi-fidelity checkpoints) the MPtrj + sAlex ("mpa") head.
    """
    import torch
    from sevenn.calculator import SevenNetCalculator

    # raises without openequivariance, whose wheels are CUDA-only (ROCm torch also
    # reports "cuda"); 2-3x faster in MD than e3nn and 1.5x than cuEquivariance
    enable_oeq = device.startswith("cuda") and torch.version.hip is None
    calc = SevenNetCalculator(
        model=checkpoint,
        device=device,
        enable_oeq=enable_oeq,
        **({"modal": modal} if modal else {}),
    )
    return _with_acceleration(calc, *(("openequivariance",) if enable_oeq else ()))


def _sevennet(
    package_model: str, modal: str | None = None
) -> Callable[..., Calculator]:
    """SevenNet by package model name (or an explicit checkpoint override)."""

    def make_calc(device: str, checkpoint: str | None = None) -> Calculator:
        """Construct SevenNet by name, locking the package's own download."""
        os.makedirs(CHECKPOINT_DIR, exist_ok=True)
        with FileLock(f"{CHECKPOINT_DIR}/sevennet-{package_model}.lock"):
            return _sevennet_checkpoint(device, checkpoint or package_model, modal)

    return make_calc


def _fairchem(device: str, checkpoint: str) -> Calculator:
    """Load a fairchem v1 OCPCalculator from a resolved checkpoint."""
    from fairchem.core import OCPCalculator

    return OCPCalculator(checkpoint_path=checkpoint, cpu=device == "cpu", seed=0)


def _deepmd(device: str, checkpoint: str) -> Calculator:  # noqa: ARG001
    """Load a frozen DeePMD model, extracted from a .zip download if needed (DP picks
    the device and its backend by suffix).
    """
    from deepmd.calculator import DP

    if checkpoint.endswith(".zip"):  # .pth and .pt2 models are ZIP archives too
        checkpoint = _extract_single_model(checkpoint, _deepmd_model_paths)
    return DP(checkpoint)


def _deepmd_model_paths(extract_dir: str) -> list[str]:
    """Return frozen DeePMD artifacts recursively contained in a directory."""
    return [
        f"{root_dir}/{file_name}"
        for root_dir, _dir_names, file_names in os.walk(extract_dir)
        for file_name in file_names
        if os.path.splitext(file_name)[1] in {".pb", ".pth", ".pt2"}
    ]


def _alignn_model_dirs(extract_dir: str) -> list[str]:
    """Return directories holding an ALIGNN config.json and best_model.pt."""
    return [
        root_dir
        for root_dir, _dir_names, file_names in os.walk(extract_dir)
        if {"config.json", "best_model.pt"} <= set(file_names)
    ]


def _extract_single_model(
    archive_path: str, find_models: Callable[[str], list[str]]
) -> str:
    """Path of the one model (a file or directory located by find_models) in a ZIP,
    extracted once per archive content into the checkpoint cache, and again if a scratch
    purge deleted its files.
    """
    stem = os.path.splitext(os.path.basename(archive_path))[0]
    extract_dir = f"{CHECKPOINT_DIR}/{stem}-{file_digest(archive_path)[:16]}"
    os.makedirs(CHECKPOINT_DIR, exist_ok=True)
    with FileLock(f"{extract_dir}.lock"):
        if len(find_models(extract_dir)) != 1:
            tmp_dir = f"{extract_dir}.tmp"
            shutil.rmtree(tmp_dir, ignore_errors=True)  # left by a killed run
            os.makedirs(tmp_dir)
            with zipfile.ZipFile(archive_path) as archive:
                archive.extractall(tmp_dir)  # drops absolute and .. member paths
            if len(model_paths := find_models(tmp_dir)) != 1:
                raise ValueError(
                    f"Expected one model in {archive_path}, got {model_paths}"
                )
            shutil.rmtree(extract_dir, ignore_errors=True)
            os.replace(tmp_dir, extract_dir)
        return find_models(extract_dir)[0]


def _deepmd_freeze(device: str, checkpoint: str) -> Calculator:
    """Freeze a DeePMD training checkpoint (state dict) and load the frozen model."""
    from deepmd.calculator import DP

    if checkpoint.endswith(".pt2"):  # already exported
        return _with_acceleration(DP(checkpoint), "torch_aot_inductor")
    # deepmd 3.2's pt backend freezes to a torch-export .pt2 (not TorchScript .pth)
    # holding AOTInductor code for the device DeePMD picks from $DEVICE
    frozen = f"{os.path.splitext(checkpoint)[0]}-frozen-{_native_target(device)}.pt2"
    _run_to_atomic_output(
        ["dp", "--pt", "freeze", "-c", checkpoint, "-o", "{output}"],
        frozen,
        source_paths=(checkpoint,),
        tool_packages=("deepmd-kit", "torch"),
        env_overrides={"DEVICE": device},
    )
    return _with_acceleration(DP(frozen), "torch_aot_inductor")


def _alignn(device: str, checkpoint: str) -> Calculator:
    """Load an ALIGNN-FF checkpoint ZIP (config.json + best_model.pt)."""
    from alignn.ff.calculators import AlignnAtomwiseCalculator

    model_dir = _extract_single_model(checkpoint, _alignn_model_dirs)
    return SingleEvaluation(AlignnAtomwiseCalculator(path=model_dir, device=device))


def _deepmd_graph(backend: str, **neighbor_options: str) -> Callable[..., Calculator]:
    """Export a DPA4/DPA4C checkpoint once per GPU model and kernel policy.

    neighbor_options pick the DP neighbor builder matching the exported interface.
    """

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Export (once per GPU and kernel policy) and load a DPA4 checkpoint."""
        import torch
        from deepmd.calculator import DP
        from deepmd.pt_expt.utils.env import DEVICE

        target = torch.device(device)
        # DeePMD picks its device at import, so a mismatch would silently run elsewhere
        if (target.type, target.index or 0) != (DEVICE.type, DEVICE.index or 0):
            raise ValueError(
                f"DeePMD initialized on {DEVICE}, but {device} was requested. Request "
                "cpu with DEVICE=cpu, or pick one GPU with CUDA_VISIBLE_DEVICES and "
                "request cuda."
            )
        if checkpoint.endswith(".pt2"):  # already exported
            calc = DP(checkpoint, **neighbor_options)
            return _with_acceleration(calc, "torch_aot_inductor")
        # exports bake in GPU-tuned kernels and inference precision, so key by both
        on_gpu = target.type == "cuda"
        kernel_env = {
            key: os.environ.get(key, default) if on_gpu else "0"
            for key, default in (("DP_TRITON_INFER", "2"), ("DP_CUDA_INFER", "1"))
        } | {"DP_AMP_INFER": os.environ.get("DP_AMP_INFER", "0")}
        gpu = torch.cuda.get_device_name(target) if on_gpu else "cpu"
        gpu = re.sub(r"[^\w.-]+", "-", gpu).strip("-")
        digest = file_digest(checkpoint)
        frozen = (
            f"{CHECKPOINT_DIR}/dpa4-{digest[:16]}-{backend[2:]}-{sys.platform}-"
            f"{platform.machine()}-{gpu}-"
            f"{'-'.join(kernel_env.values())}.pt2"
        )
        _run_to_atomic_output(
            ["dp", backend, "freeze", "-c", checkpoint, "-o", "{output}"],
            frozen,
            source_paths=(checkpoint,),
            tool_packages=("deepmd-kit", "torch", "triton"),
            env_overrides=kernel_env,
            timeout_sec=3 * 60 * 60,  # first-use kernel tuning of large DPA4 models
        )
        return _with_acceleration(DP(frozen, **neighbor_options), "torch_aot_inductor")

    return make_calc


# pt exports edge_vec/nlist artifacts, pt-expt graph ones; DeepPot rejects crossings
_DPA4_GRAPH = _deepmd_graph("--pt", nlist_backend="native")
_DPA4C_GRAPH = _deepmd_graph("--pt-expt", neighbor_graph_method="cell")


def _deepmd_strict_fp32_graph(
    backend: str,
    *,
    extra_freeze_args: tuple[str, ...] = (),
    default_triton_lvl: str = "2",
    default_cuda_lvl: str = "2",
    cache_prefix: str = "dpa45",
    **dp_kwargs: object,
) -> Callable[..., Calculator]:
    """Export registered models' pinned `.pt` weights locally in strict FP32.

    Callers supplying a precompiled `.pt2` must ensure it was exported in strict FP32.
    """

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Disable TF32/AMP, freeze `.pt` -> `.pt2` once per policy, and load DP."""
        if os.environ.get("DP_AMP_INFER", "0") != "0":
            raise ValueError(f"{cache_prefix} requires DP_AMP_INFER=0")
        if os.environ.get("DP_TF32_INFER", "0") != "0":
            raise ValueError(f"{cache_prefix} requires DP_TF32_INFER=0")

        import torch
        from deepmd.calculator import DP
        from deepmd.pt_expt.utils.env import DEVICE

        target = torch.device(device)
        target_index = target.index or 0
        on_gpu = target.type == "cuda"
        if (target.type, target_index) != (DEVICE.type, DEVICE.index or 0):
            raise ValueError(
                f"DeePMD initialized on {DEVICE}, but {device} was requested. Request "
                "cpu with DEVICE=cpu, or pick one GPU with CUDA_VISIBLE_DEVICES and "
                "request cuda."
            )
        if not checkpoint.endswith(".pt2"):
            triton_lvl = (
                os.environ.get("DP_TRITON_INFER", default_triton_lvl) if on_gpu else "0"
            )
            cuda_lvl = (
                os.environ.get("DP_CUDA_INFER", default_cuda_lvl) if on_gpu else "0"
            )
            if on_gpu and int(triton_lvl) > 2:
                raise ValueError("Use DP_TRITON_INFER <= 2 to avoid fp16x3 split GEMMs")

            # The freeze subprocess bakes the kernel choices into the graph.
            kernel_env = {
                "NVIDIA_TF32_OVERRIDE": "0",
                "TORCH_ALLOW_TF32_CUBLAS_OVERRIDE": "0",
                "DP_TF32_INFER": "0",
                "DP_AMP_INFER": "0",
                "DP_CUTILE_INFER": "0",
                "DP_CUTE_INFER": "0",
                "DP_TRITON_INFER": triton_lvl,
                "DP_CUDA_INFER": cuda_lvl,
            }
            if not on_gpu:
                kernel_env["DEVICE"] = "cpu"

            gpu = torch.cuda.get_device_name(target_index) if on_gpu else "cpu"
            gpu = re.sub(r"[^\w.-]+", "-", gpu).strip("-")
            digest = file_digest(checkpoint)
            frozen = (
                f"{CHECKPOINT_DIR}/{cache_prefix}-{digest[:16]}-{backend[2:]}-"
                f"{sys.platform}-{platform.machine()}-{gpu}-"
                f"t{triton_lvl}-c{cuda_lvl}-a0-tf32off.pt2"
            )
            _run_to_atomic_output(
                [
                    *("dp", backend, "freeze", *extra_freeze_args),
                    *("-c", checkpoint, "-o", "{output}"),
                ],
                frozen,
                source_paths=(checkpoint,),
                tool_packages=("deepmd-kit", "torch", "triton"),
                env_overrides=kernel_env,
                timeout_sec=3 * 60 * 60,
            )
            checkpoint = frozen

        # AOTI loads on the current GPU unless the archive itself selects CPU.
        with torch.cuda.device(target_index) if on_gpu else contextlib.nullcontext():
            calc = DP(checkpoint, **dp_kwargs)
            actual = calc.dp.deep_eval._device  # noqa: SLF001
            if (actual.type, actual.index or 0) != (target.type, target_index):
                mismatch = ValueError(
                    f"DeePMD .pt2 loaded on {actual}, but {device} was requested"
                )
                close = getattr(calc.dp, "close", None)
                if callable(close):
                    try:
                        close()
                    except Exception as exc:
                        raise mismatch from exc
                raise mismatch

        # Synchronize legacy TF32 flags before setting per-backend IEEE precision.
        torch.set_float32_matmul_precision("highest")
        torch.backends.cudnn.allow_tf32 = False
        if hasattr(torch.backends.cuda.matmul, "fp32_precision") and hasattr(
            torch.backends.cudnn, "fp32_precision"
        ):
            torch.backends.cuda.matmul.fp32_precision = "ieee"
            torch.backends.cudnn.fp32_precision = "ieee"
        else:
            torch.backends.cuda.matmul.allow_tf32 = False
        return _with_acceleration(calc, "torch_aot_inductor")

    return make_calc


_DPA45_GRAPH = _deepmd_strict_fp32_graph(
    "--pt-expt",
    extra_freeze_args=("--single-rank",),
    default_triton_lvl="2",
    default_cuda_lvl="2",
    cache_prefix="dpa45",
    neighbor_graph_method="auto",
)
_DPA40_STRICT_GRAPH = _deepmd_strict_fp32_graph(
    "--pt",
    default_triton_lvl="1",
    default_cuda_lvl="1",
    cache_prefix="dpa40",
    nlist_backend="native",
)


def _tace(
    model: Model, *, accelerate: bool = True, eqx_md: bool = False
) -> Callable[..., Calculator]:
    """TACE from a checkpoint, AOTI-exported per GPU arch unless accelerate=False. MD of
    large cells can use TACE's own EQX kernels, which are slower on small ones.
    """

    def make_calc(device: str, checkpoint: str, task: str | None = None) -> Calculator:
        """Load TACE eagerly on CPU, else export (cached) and load its AOTI package."""
        import torch
        from tace.interface.ase import TACEAseCalc

        # the kernels need a GPU, so CPU runs stay on the eager path
        if not accelerate or not device.startswith("cuda"):
            return TACEAseCalc(checkpoint, device=device)
        # EQX kernels are NVIDIA-only; ROCm torch also reports "cuda"
        eqx = eqx_md and task == "md" and torch.version.hip is None
        kernels = "eqx" if eqx else "oeq"

        compiled = checkpoint
        if not checkpoint.endswith(".pt2"):  # else already exported
            # Rebuild the cached package when the source or toolchain changes. The
            # exported graph is compute-capability specific.
            target = _native_target(device)
            compiled = f"{CHECKPOINT_DIR}/{model.name}-{target}-{kernels}-aoti.pt2"
            _run_to_atomic_output(
                [
                    sys.executable,
                    "-m",
                    "tace.scripts.export_eval",
                    "-m",
                    checkpoint,
                    "-o",
                    "{output}",
                    "--backend",
                    "aoti",
                    "--device",
                    device,
                ],
                compiled,
                source_paths=(checkpoint,),
                tool_packages=("tace", "torch", "openequivariance"),
                # the export script only reads acceleration flags from the env, while
                # TACEAseCalc takes them as kwargs. Keep them out of our own process:
                # TACE never unsets them, which would silently accelerate later calcs.
                # EQX (the default since TACE 0.2.5) outranks OEQ and NVRTC-compiles
                # against the host CUDA toolkit: name both explicitly.
                env_overrides={
                    "TACE_USE_OEQ": f"{int(not eqx)}",
                    "TACE_USE_COMPILE": "1",
                    "TACE_USE_EQX": f"{int(eqx)}",
                    # not in the cache recipe, so the user's settings must not reach it
                    **dict.fromkeys(
                        ("TACE_USE_LUNA", "TACE_USE_CUE", "TACE_MEMORY_FIRST"), "0"
                    ),
                },
            )
        calc = TACEAseCalc(
            compiled,
            device=device,
            enable_oeq=not eqx,
            enable_compile=True,
            enable_eqx=eqx,
            neighborlist_backend="vesin",
        )
        label = "tace_kernels" if eqx else "openequivariance"
        return _with_acceleration(calc, label, "torch_aot_inductor")

    return make_calc


def _hienet(device: str, checkpoint: str) -> Calculator:
    """Load HIENet from a resolved checkpoint."""
    from hienet.hienet_calculator import HIENetCalculator

    return HIENetCalculator(model=checkpoint, device=device)


def _prophet(device: str, checkpoint: str) -> Calculator:
    """Load Prophet on the runner-selected device."""
    from prophet import KairosCalculator

    use_kernel = device.startswith("cuda")
    calc = KairosCalculator(
        model_path=checkpoint, use_kernel=use_kernel, use_compile=False, device=device
    )
    return _with_acceleration(calc, *(("prophet_kernels",) if use_kernel else ()))


def _nequip(model: Model) -> Callable[[str], Calculator]:
    """NequIP/Allegro calculator from the model's nequip.net registry entry."""

    def make_calc(device: str) -> Calculator:
        """Load the registry model from its cached AOTI compilation."""
        import torch
        from nequip.integrations.ase import NequIPCalculator

        url = model.metadata["checkpoint_url"]
        registry = f"nequip.net:{url.split('nequip.net/models/')[-1]}"
        # OpenEquivariance is 2-5x faster than e3nn, Allegro's Triton kernel 1.1x faster
        # than its default. Both need an NVIDIA GPU (ROCm torch also reports "cuda").
        # NequIP-MP-L's package predates them. With OpenEquivariance every evaluation
        # leaves 1-2.6 kB of GPU memory per atom allocated (nequip 0.19.2, torch 2.15),
        # so relax all of WBM in several processes.
        modifier = label = None
        if device.startswith("cuda") and torch.version.hip is None:
            if model.name.startswith("nequip_oam"):
                import openequivariance  # noqa: F401 - registers its custom ops

                modifier, label = "enable_OpenEquivariance", "openequivariance"
            elif model.name.startswith("allegro"):
                modifier, label = "enable_TritonContracter", "allegro_triton"
        # nequip-compile fetches the registry model and compiles it (needs a GPU) to a
        # .nequip.pt2 that from_compiled_model loads. aotinductor because torch>=2.10
        # dropped TorchScript compilation and older torch's TorchScript breaks on
        # Python 3.14 annotations (torch<2.10 AOTI lacked the aten._linalg_det c-shim,
        # miscompiling atomic_energy on the OAM models). Cache + lock: builds once per
        # GPU arch, since the exported kernels are compute-capability specific.
        compiled = f"{CHECKPOINT_DIR}/{model.name}-{_native_target(device)}.nequip.pt2"
        _run_to_atomic_output(
            [
                *("nequip-compile", registry, "{output}", "--mode", "aotinductor"),
                *("--device", device, "--target", "ase"),
                *(("--modifiers", modifier) if modifier else ()),
            ],
            compiled,
            tool_packages=("nequip", "nequip-allegro", "torch", "openequivariance"),
        )
        calc = NequIPCalculator.from_compiled_model(
            compile_path=compiled, device=device
        )
        labels = filter(None, (label, "torch_aot_inductor"))
        return _with_acceleration(calc, *labels)

    return make_calc


def _eqnorm(model_variant: str) -> Callable[..., Calculator]:
    """EqNorm variant loaded from our staged checkpoint."""

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Stage checkpoint where EqNorm looks for it and load the calculator."""
        from eqnorm.calculator import EqnormCalculator

        # EqnormCalculator downloads via the wget package, which figshare's WAF serves
        # as 0 bytes (-> torch.load EOFError), so stage our checkpoint where it looks
        dest = os.path.expanduser(f"~/.cache/eqnorm/{model_variant}.pt")
        _stage_checkpoint(checkpoint, dest)
        return EqnormCalculator(
            model_name="eqnorm", model_variant=model_variant, device=device
        )

    return make_calc


def _nequix(model: Model) -> Callable[..., Calculator]:
    """Nequix (JAX backend) loaded from our staged checkpoint."""

    def make_calc(
        device: str,  # noqa: ARG001 - jax picks the device
        checkpoint: str,
    ) -> Calculator:
        """Stage checkpoint and load it with the JAX Nequix calculator."""
        from jax.extend.backend import get_backend
        from nequix.calculator import NequixCalculator

        # NequixCalculator auto-downloads by name via figshare (WAF can serve 0 bytes);
        # stage our checkpoint and pass model_path so it loads ours directly.
        dest = os.path.expanduser(f"~/.cache/nequix/{model.name}.nqx")
        _stage_checkpoint(checkpoint, dest)
        # OpenEquivariance's JAX extension is built for CUDA: CPU and ROCm use e3nn-jax
        enable_oeq = get_backend().platform_version.startswith("cuda")
        calc = NequixCalculator(model_path=dest, backend="jax", use_kernel=enable_oeq)
        return _with_acceleration(calc, *(("openequivariance",) if enable_oeq else ()))

    return make_calc


def _matris(device: str, checkpoint: str) -> Calculator:
    """Load a MatRIS checkpoint file as an ASE calculator on device."""
    import torch
    from matris.applications import MatRISCalculator

    # matris>=1.0 MatRIS.load() takes a checkpoint path (older versions only took
    # registered names resolved in ~/.cache/matris). Its default "fast" mode JIT-builds
    # CUDA operators with nvcc-only flags that hipcc rejects, so ROCm runs eager torch
    mode = "torch" if torch.version.hip else "fast"
    return MatRISCalculator(model=checkpoint, device=device, mode=mode)


def _alphanet(model: Model, *, config_url: str) -> Callable[..., Calculator]:
    """AlphaNet from a checkpoint plus its commit-pinned architecture config."""

    def make_calc(device: str, checkpoint: str, dtype: str = "float64") -> Calculator:
        """Fetch the cached config and load AlphaNet in the requested precision."""
        from alphanet.config import All_Config
        from alphanet.infer.calc import AlphaNetCalculator

        # AlphaNet needs an architecture config json (not bundled in the weights) that
        # matches the checkpoint; use the model-specific commit-pinned upstream config
        config_hash = hashlib.sha256(config_url.encode()).hexdigest()[:12]
        config_path = f"{CHECKPOINT_DIR}/{model.name}-config-{config_hash}.json"
        os.makedirs(CHECKPOINT_DIR, exist_ok=True)
        with FileLock(f"{config_path}.lock"):
            if not _is_non_empty_file(config_path):
                download_file(config_path, config_url)
        config = All_Config().from_json(config_path)
        return AlphaNetCalculator(
            ckpt_path=checkpoint,
            device=device,
            precision={"float32": "32", "float64": "64"}[dtype],
            config=config,
        )

    return make_calc


def _pet(device: str, checkpoint: str, dtype: str = "float64") -> Calculator:
    """Export PET's metatrain checkpoint and load it as a metatomic calculator."""
    import torch
    from metatomic.torch import load_atomistic_model
    from metatomic_ase import MetatomicCalculator

    # PET ships a metatrain .ckpt that must be exported to a TorchScript .pt before
    # metatomic can load it; cache the export and lock it against parallel tasks
    pt_file = f"{os.path.splitext(checkpoint)[0]}.pt"
    # The temp name must end in .pt: mtt appends .pt otherwise, writing elsewhere.
    _run_to_atomic_output(
        ["mtt", "export", checkpoint, "-o", "{output}"],
        pt_file,
        source_paths=(checkpoint,),
        tool_packages=("metatrain", "upet"),
    )
    model = load_atomistic_model(pt_file)
    model.capabilities().dtype = dtype
    model = model.to(
        dtype={"float32": torch.float32, "float64": torch.float64}[dtype],
        device=device,
    )
    return MetatomicCalculator(model, device=device, non_conservative=False)


def _chgnet(device: str) -> Calculator:
    """Load the CHGNet calculator bundled with the chgnet package."""
    from chgnet.model.dynamics import CHGNetCalculator

    with warnings.catch_warnings():
        # chgnet only warns when its compiled graph builder can't be imported and then
        # runs MD 1.5x slower with the Python one
        warnings.filterwarnings("error", message="`fast` algorithm is not available")
        return CHGNetCalculator(use_device=device)


def _kill_worker(worker: subprocess.Popen[str]) -> int:
    """SIGKILL the worker's process group (uv run forks the model interpreter, so
    killing uv alone would orphan it) and return its exit code.
    """
    # a reaped worker's pid may name another group by now; an unreaped one's group
    # may be gone (macOS raises EPERM when only its zombie leader is left)
    if worker.returncode is None and sys.platform == "win32":  # no process groups
        worker.kill()
    elif worker.returncode is None:
        with contextlib.suppress(ProcessLookupError, PermissionError):
            os.killpg(worker.pid, signal.SIGKILL)
    return worker.wait()


class WorkerCalculator(Calculator):
    """Energy, forces and stress from a model served by a worker process in its own
    interpreter, one JSON line per structure each way (see _tf_worker_spec).
    ``versions`` holds the worker's Python and ``packages`` versions (a respawned
    worker must match them), ``all_versions`` those of everything installed there,
    ``worker_gpu`` its GPU's name (None on CPU),
    ``max_rss`` and ``max_gpu_mem`` the peak raw ru_maxrss (KiB on Linux, bytes on
    macOS) and VRAM (bytes) its worker processes reported (None where they report none).
    """

    implemented_properties = ["energy", "free_energy", "forces", "stress"]  # noqa: RUF012

    def __init__(self, command: Sequence[str], packages: Sequence[str]) -> None:
        """Start the worker, raising here (not per structure) if it can't load."""
        super().__init__()
        self.command, self.packages = command, packages
        self.max_rss: int | None = None
        self.max_gpu_mem: int | None = None
        self.worker_gpu: str | None = None
        self.all_versions: dict[str, str] = {}
        self.restart_error: RuntimeError | None = None
        self.worker, self.versions = self._start()

    def _track_memory(self, reply: Mapping[str, Any]) -> None:
        """Fold a reply's memory peaks into the running ones."""
        for key in ("max_rss", "max_gpu_mem"):
            if key in reply:
                setattr(self, key, max(getattr(self, key) or 0, reply[key]))

    def _start(self) -> tuple[subprocess.Popen[str], dict[str, str]]:
        """Launch the worker and wait for the ready line it sends once loaded."""
        worker = subprocess.Popen(
            self.command,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
            start_new_session=True,  # its own process group for _kill_worker
        )
        # EOF ("") and non-JSON raise JSONDecodeError (a ValueError), a missing
        # package KeyError
        try:
            ready = json.loads(worker.stdout.readline() if worker.stdout else "")
            installed = {canonicalize_name(k): v for k, v in ready["versions"].items()}
            versions = {
                name: installed[canonicalize_name(name)]
                for name in ("python", *self.packages)
            }
        except (AttributeError, KeyError, TypeError, ValueError) as exc:
            exit_code = _kill_worker(worker)
            raise RuntimeError(
                f"model worker failed to start (exit {exit_code}): {exc!r}"[:2000]
            ) from None
        self._track_memory(ready)
        self.all_versions = ready["versions"]
        self.worker_gpu = ready.get("gpu")
        return worker, versions

    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: Sequence[str] = ("energy",),
        system_changes: Sequence[str] = all_changes,
    ) -> None:
        """Send the structure to the worker and read back its results."""
        super().calculate(atoms, properties, system_changes)
        if self.restart_error is not None:  # no respawn per structure after it
            raise self.restart_error
        if self.worker.poll() is not None:  # a crash (e.g. OOM kill) fails only the
            self.worker, versions = self._start()  # structure it hit, not later ones
            if versions != self.versions:  # one run, one environment
                _kill_worker(self.worker)
                self.restart_error = RuntimeError(
                    f"model worker restarted with {versions}, not {self.versions}"
                )
                raise self.restart_error
        worker, structure = self.worker, self.atoms
        if worker.stdin is None or worker.stdout is None or structure is None:
            raise RuntimeError("calculate() needs atoms and a worker with pipes")
        request = {
            "numbers": structure.numbers.tolist(),
            "positions": structure.positions.tolist(),
            "cell": structure.cell.array.tolist(),
            "pbc": structure.pbc.tolist(),
        }
        try:
            worker.stdin.write(json.dumps(request) + "\n")
            worker.stdin.flush()
            if not (reply := worker.stdout.readline()):
                raise RuntimeError(f"model worker exited with code {worker.wait()}")
            result = json.loads(reply)
        except BaseException:  # a half-read reply would shift every later result
            _kill_worker(worker)
            raise
        self._track_memory(result)
        if "error" in result:  # raised like an in-process model error
            raise RuntimeError(f"model worker: {result['error']}")
        self.results = {
            "energy": result["energy"],
            "free_energy": result["energy"],
            "forces": np.array(result["forces"]),
            "stress": np.array(result["stress"]),
        }


def _equflash(device: str, checkpoint: str) -> Calculator:
    """Load EquFlash's UCalculator (an ASE Calculator) from a torch .pt checkpoint."""
    from GGNN.common.calculator import UCalculator

    return UCalculator(checkpoint_path=checkpoint, cpu=device == "cpu")


def _bam(device: str, checkpoint: str) -> Calculator:
    """Load BAM-torch's RACECalculator from a resolved .pkl checkpoint."""
    from bam_torch.tase.base_calculator import RACECalculator

    calc = RACECalculator(model=checkpoint, device=device)
    # the checkpoint's config picks the backend, e3nn if its package is missing
    backends = {
        type(module).__module__.split(".")[0] for module in calc.model.modules()
    }
    return _with_acceleration(calc, *({"openequivariance"} & backends))


def _mena_lam6(device: str, checkpoint: str, task: str | None = None) -> Calculator:
    """Load Mena-LAM-6 in strict FP32 with lot="mp", picking each structure's PBE or
    PBE+U source by MP2020's composition rule (O or F with V, Cr, Mn, Fe, Co, Ni, Mo or
    W) instead of MenaCalculator's coordination heuristic, so stretched oxides keep the
    +U source. Per-atom +U masks stay coordination-based, as in training. Any
    user-supplied atoms.info["u_flag"] is overridden.

    On CUDA with a toolkit to build lam4's fused kernels, the model is also compiled and
    MD reuses neighbor lists (labeled ``mena_compiled``). lam4 only warns when one of
    these fails at run time and continues with a slower path, which raises here.
    """
    from lam4.calc import MenaCalculator
    from lam4.calc.runtime import setup_calc_compile
    from lam4.kernels import cuda_ext
    from lam4.registry.hubbard import MP_HUBBARD_ANIONS, MP_HUBBARD_METALS

    def with_u_flag(atoms: Atoms) -> Atoms:
        atoms_copy = atoms.copy()  # never carries atoms' calculator
        numbers = set(atoms_copy.numbers.tolist())
        is_u = bool(numbers & MP_HUBBARD_ANIONS) and bool(numbers & MP_HUBBARD_METALS)
        atoms_copy.info["u_flag"] = int(is_u)
        return atoms_copy

    compiled = device.startswith("cuda") and cuda_ext.cuda_ext_enabled(dev=device)

    class MenaMP2020Calculator(MenaCalculator):
        def check_state(self, atoms: Atoms, tol: float = 1e-15) -> list[str]:
            return super().check_state(with_u_flag(atoms), tol=tol)

        def calculate(
            self,
            atoms: Atoms | None = None,
            properties: Sequence[str] = ("energy",),
            system_changes: Sequence[str] = tuple(all_changes),
        ) -> None:
            atoms = None if atoms is None else with_u_flag(atoms)
            super().calculate(atoms, properties, system_changes)
            failed = cuda_ext._EXT_FAILED  # noqa: SLF001
            status = f"{self.csr_status}, {self.compile_status}"
            if compiled and (failed or "fallback" in status):
                self.results = {}
                # an error in the compiled model, e.g. running out of memory, says
                # nothing about later structures, unlike missing or inaccurate kernels
                if not (failed or "parity" in status or "fallback" in self.csr_status):
                    setup_calc_compile(self, mode=self._compile_mode)
                raise RuntimeError(
                    f"lam4 fell back to slower kernels: {status} {failed}"
                )

    calc = MenaMP2020Calculator.from_checkpoint(
        checkpoint,
        device=device,
        lot="mp",
        dtype="float32",
        precision="fp32_ieee",
        weights="ema",
        add_dispersion=False,
        compile=compiled,
        skin=0.6 if compiled and task == "md" else 0,
    )
    return _with_acceleration(calc, *(("mena_compiled",) if compiled else ()))


ILMLIP_MIN_VOLUME = 2.0  # Å^3 per atom, below any solid at ambient pressure


def _ilmlip(device: str, checkpoint: str, dtype: str = "float64") -> Calculator:
    """ILMlip model from a checkpoint: the compiled C++ engine on the CPU (OpenMP
    threads, OMP_NUM_THREADS if set), the JAX engine with fused cuEquivariance
    kernels on CUDA. float32 is plain float32 on both (no TF32).

    ilmlip falls back to a slower engine or to XLA kernels with a warning when the
    requested ones can't run (e.g. no C++ compiler, no cuEquivariance), at load time
    or when a fused kernel fails to compile during a calculation, so a fallback raises
    here instead and drops that calculation's results. A cell that collapses below
    ILMLIP_MIN_VOLUME per atom raises, so a relaxation running away into a collapse
    fails instead of growing its neighbor lists without bound.
    """
    from ilmlip import load_calculator as load_ilmlip_calculator

    engine, kernels = ("cpp", "cpu") if device == "cpu" else ("jax", "fused")
    jax_kwargs = {"kernels": kernels} if engine == "jax" else {}
    calc = load_ilmlip_calculator(
        checkpoint, device=device, engine=engine, dtype=dtype, **jax_kwargs
    )

    def check_no_fallback() -> None:
        if (calc.engine, getattr(calc, "kernels", None)) != (engine, kernels):
            calc.results = {}
            raise RuntimeError(
                f"ilmlip fell back to the {calc.engine} engine "
                f"(kernels {getattr(calc, 'kernels', None)}) on {device}"
            )

    check_no_fallback()
    calculate = calc.calculate

    def guarded(atoms: Atoms | None = None, *args: object, **kwargs: object) -> None:
        """Raise for a collapsed periodic cell or an engine/kernel fallback during
        the calculation, else calculate as usual.
        """
        if atoms is not None and atoms.pbc.all():
            volume = atoms.get_volume() / len(atoms)
            if volume < ILMLIP_MIN_VOLUME:
                raise RuntimeError(f"cell collapsed to {volume:.3g} Å^3 per atom")
        calculate(atoms, *args, **kwargs)
        check_no_fallback()

    calc.calculate = guarded
    return _with_acceleration(calc, "cuequivariance") if kernels == "fused" else calc


def _race_v2(device: str, checkpoint: str, dtype: str = "float64") -> Calculator:
    """Load the RACE v2 JAX model (BAM_V2) from a .pkl checkpoint as an ASE calculator
    on race_v2's RaceEvaluator (the evaluator of the authors' relaxations and MD), in
    float64 with core exclusion on (the package table unless BAM_CORE_EXCLUSION is set)
    and fully periodic cells only. JAX picks the device; device="cuda" without a JAX GPU
    backend raises. Padding: atoms to a multiple of 16, edges to the ladder
    1024 * 2^k * {1, 1.5}, or RACE_V2_PAD=tight (structure + 6 %, one shape per atom
    count, for MD). The tensor products use the fused cuEquivariance kernel on GPUs of
    compute capability >= 8 and pure JAX otherwise (RACE_V2_TP_METHOD=naive|uniform_1d
    overrides). Acceleration labels: cuequivariance, tight_padding.
    """
    if dtype != "float64":
        raise ValueError(f"RACE v2 runs in float64 only, got {dtype=}")
    method = os.getenv("RACE_V2_TP_METHOD", "")
    if method not in {"", "naive", "uniform_1d"}:
        raise ValueError(
            f"RACE_V2_TP_METHOD must be naive or uniform_1d, got {method!r}"
        )
    os.environ.setdefault("BAM_NEIGHBORS", "vesin")
    os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
    os.environ["BAM_PREDICT_X64"] = "1"

    import jax

    # start the CUDA backend first: it loads the NVIDIA libraries (libnvrtc) that the
    # cuEquivariance kernel library links against
    jax_device = jax.devices()[0]
    backend = jax.default_backend()
    if device.split(":", 1)[0] in {"cuda", "gpu"} and backend != "gpu":
        raise ValueError(
            f"RACE v2 got {device=} but JAX runs on {backend!r}: install a CUDA build "
            "of jax (jax[cuda13]) or select the CPU with JAX_PLATFORMS=cpu"
        )

    import cuequivariance_jax as cuex
    from race_v2.data import stream_data
    from race_v2.data.loaders import fixed_collate_fn
    from race_v2.inference import relax_batched
    from race_v2.inference.predict import DEFAULT_CORE_EXCLUSION

    if not method:
        try:  # the fused kernel needs CUDA compute capability >= 8 (not V100)
            fast = backend == "gpu" and float(jax_device.compute_capability) >= 8
        except ValueError:  # e.g. ROCm gfx90a
            fast = False
        method = "uniform_1d" if fast else "naive"
    # race_v2 never passes a method, so the pure-JAX path is swapped in process-wide;
    # a later fused calculator in that process would run naive while labeled fused
    tensor_product = getattr(cuex.segmented_polynomial, "__name__", "")
    swapped = tensor_product == "naive_tensor_product"
    if method == "uniform_1d" and swapped:
        raise ValueError("a pure-JAX RACE v2 calculator already runs in this process")
    if method == "naive" and not swapped:
        fused = cuex.segmented_polynomial

        def naive_tensor_product(*args: object, **kwargs: object) -> object:
            return fused(*args, **{**kwargs, "method": "naive"})

        cuex.segmented_polynomial = naive_tensor_product

    tight = os.getenv("RACE_V2_PAD", "ladder") == "tight"
    ladder = relax_batched._rung  # noqa: SLF001

    class RACEv2JaxCalculator(Calculator):
        """Energy, forces and stress of one structure from the jitted JAX model."""

        implemented_properties = ["energy", "free_energy", "forces", "stress"]  # noqa: RUF012

        def __init__(self, checkpoint_path: str) -> None:
            super().__init__()
            # the evaluator's Predictor reads the core exclusion from the environment
            # once; export the package default only for that read, a caller's wins
            caller_table = os.environ.get("BAM_CORE_EXCLUSION")
            if not caller_table:
                os.environ["BAM_CORE_EXCLUSION"] = json.dumps(DEFAULT_CORE_EXCLUSION)
            try:
                self.evaluator = relax_batched.RaceEvaluator(
                    checkpoint_path, max_graphs=2
                )
            finally:
                if not caller_table:
                    os.environ.pop("BAM_CORE_EXCLUSION")
            if self.evaluator.dtype != np.float64:
                raise RuntimeError("RACE v2 evaluator is not float64")
            self.prepare = self.evaluator.prepare_fn()
            self.tight_shapes: dict[int, tuple[int, int]] = {}

        def padded_shape(self, n_atoms: int, n_edges: int) -> tuple[int, int]:
            """Padded (atoms, edges) of the compiled call incl. a spare node."""
            n_pad = -(-(n_atoms + 1) // 16) * 16
            if not tight:
                return n_pad, ladder(max(n_edges, 1), 1024)
            shape = self.tight_shapes.get(n_atoms)
            if shape is None or n_edges > shape[1]:
                shape = (n_pad, max(512, -(-int(n_edges * 1.06) // 512) * 512))
                self.tight_shapes[n_atoms] = shape
            return shape

        def calculate(
            self,
            atoms: Atoms | None = None,
            properties: Sequence[str] = ("energy",),
            system_changes: Sequence[str] = all_changes,
        ) -> None:
            """Evaluate the structure in one padded, compiled model call."""
            super().calculate(atoms, properties, system_changes)
            if self.atoms is None or not self.atoms.pbc.all():
                # race_v2's payload needs the image shifts and stress of a 3D cell
                raise ValueError(
                    "RACE v2 calculator takes fully periodic cells only: set "
                    "atoms.pbc=True and a cell (with vacuum around a molecule)"
                )
            evaluator = self.evaluator
            try:
                payload = self.prepare(self.atoms)
            except KeyError as exc:
                raise ValueError(
                    f"element Z={exc.args[0]} is not in the model's atomic_numbers"
                ) from exc
            shape = self.padded_shape(
                int(payload["n_node"][0]), int(payload["n_edge"][0])
            )
            # RaceEvaluator's own batching steps, which race_v2 has no public API for
            arrays = {key: val for key, val in payload.items() if key != "numbers"}
            arrays = stream_data._cast(arrays, evaluator.dtype)  # noqa: SLF001
            graph = stream_data._to_graph(arrays)  # noqa: SLF001
            batch = fixed_collate_fn([graph], evaluator.max_graphs, *shape)
            output = evaluator._step(batch)  # noqa: SLF001
            [(energy, forces, stress)] = evaluator.collect(
                (output, [payload["numbers"]])
            )
            self.results = {
                "energy": energy,
                "free_energy": energy,
                "forces": forces,
                "stress": stress,
            }

    calc = RACEv2JaxCalculator(checkpoint)
    # cuEquivariance falls back to pure JAX off CUDA, so the fused kernel only runs
    # (and is only labeled) on a GPU backend
    flags = ("cuequivariance",) if method == "uniform_1d" and backend == "gpu" else ()
    return _with_acceleration(calc, *flags, *(("tight_padding",) if tight else ()))


def _hyff(model_name: str) -> Callable[..., Calculator]:
    """HyFF v1.5 ASE calculator in strict FP32 (TF32 disabled).

    Loads weights from the resolved ``checkpoint`` (auto-downloaded from the YAML
    ``checkpoint_url`` or overridden via ``--checkpoint``). When the safetensors file
    has no sibling architecture JSON (as in the shared checkpoint cache), stages the
    model's packaged ``weights.json`` alongside it so ``hyff`` validates its config
    and SHA-256. Disables TF32 so CUDA runs match strict IEEE float32, and loads the
    eager model at construction so ``runs.detect_runtime`` reports device and dtype.
    All non-MD tasks stay on ``engine="eager"`` for deterministic, shard-independent
    evaluation. CUDA MD runs (``task="md"``) use ``hyff``'s compiled fixed-cell engine
    with ``precision="fp32"``, labeled ``hyff_compiled``. ``hyff`` builds at most two
    compiled engines per process (one per system), so MD runs one system per process
    (``scripts/run_md.py --systems <name>``): a third system raises
    ``CompiledEngineProcessLimitError`` rather than mixing engines within a run.
    """

    def make_calc(device: str, checkpoint: str, task: str | None = None) -> Calculator:
        """Instantiate a strict-FP32 ``HyFFCalculator`` on ``device``."""
        import torch
        from hyff.calculator import HyFFCalculator
        from hyff.registry import PACKAGE_CHECKPOINTS
        from hyff.weights import config_path, entry_path

        os.environ.setdefault("NVIDIA_TF32_OVERRIDE", "0")
        os.environ.setdefault("TORCH_ALLOW_TF32_CUBLAS_OVERRIDE", "0")
        torch.backends.cuda.matmul.allow_tf32 = False
        torch.backends.cudnn.allow_tf32 = False
        torch.set_float32_matmul_precision("highest")

        selected = entry_path(checkpoint)
        sidecar = config_path(selected)
        if not sidecar.is_file():
            _stage_checkpoint(
                str(PACKAGE_CHECKPOINTS / model_name / "weights.json"),
                str(sidecar),
            )

        if task != "md" or not device.startswith("cuda"):
            calc = HyFFCalculator(
                model_name, weights=str(selected), engine="eager", device=device
            )
            return SingleEvaluation(calc)

        calc = HyFFCalculator(
            model_name,
            weights=str(selected),
            engine="fast",
            device=device,
            precision="fp32",
        )
        calc._ensure_eager()  # noqa: SLF001 - lets runs.detect_runtime read device/dtype
        return _with_acceleration(calc, "hyff_compiled")

    return make_calc


def _emt(device: str) -> Calculator:  # noqa: ARG001 - CPU only, debug model
    """Load ASE's EMT calculator (debug model, CPU only)."""
    from ase.calculators.emt import EMT

    return EMT()


# each config must come from the commit that matches its checkpoint: MPtrj/mp.json
# later changed to a smaller (176-channel, 4-layer) architecture than the MPtrj weights.
# The matching 243fe71 config predates the current AlphaNet config schema (its model,
# data and train sections carry keys like pos_require_grad, force, stress that
# AlphaConfig now rejects), so the YAML pins alphanet_v1_mptrj to that commit.
# _alphanet can't run it: its AlphaNetCalculator takes a built model, not a checkpoint
_ALPHANET_RAW = "https://raw.githubusercontent.com/zmyybc/AlphaNet"
_ALPHANET_MPTRJ_CONFIG = (
    f"{_ALPHANET_RAW}/243fe71cb96b02e934aeab13ac2b7e1a44c5c55d/pretrained/MPtrj/mp.json"
)
_ALPHANET_OAM_CONFIG = (
    f"{_ALPHANET_RAW}/65f8ea9330459e0106867d1c694aec4139c6cb19/pretrained/OMA/oma.json"
)


CALCULATORS: _CalcRegistry = _CalcRegistry(
    {
        "atomicflow": _checkpoint_spec(_atomicflow, ext=".pt"),
        "mace_soyo_mptrj": _checkpoint_spec(_mace_soyo("mptraj"), ext=".pth"),
        "mace_soyo_oam": _checkpoint_spec(_mace_soyo("salexmp"), ext=".pth"),
        "mace_mp_0": _runtime_calc_spec(_mace("medium")),
        "mace_mpa_0": _runtime_calc_spec(_mace("medium-mpa-0")),
        "mobius_oam": _checkpoint_spec(_rune_mobius, ext=".pt"),
        "orb_v2": _runtime_calc_spec(_orb("orb-v2")),
        "orb_v3": _runtime_calc_spec(_orb("orb-v3-conservative-inf-mpa")),
        "orb_v2_mptrj": _runtime_calc_spec(_orb("orb-mptraj-only-v2")),
        "mattersim_v1_5m": _runtime_calc_spec(_mattersim("mattersim-v1.0.0-5m.pth")),
        "sevennet_0": _runtime_calc_spec(_sevennet("7net-0")),
        "sevennet_l3i5": _runtime_calc_spec(_sevennet("7net-l3i5")),
        "sevennet_mf_ompa": _checkpoint_spec(_sevennet_checkpoint),
        "sevennet_omni_i12": _runtime_calc_spec(
            _sevennet("7net-omni-i12", modal="mpa")
        ),
        "grace_2l_oam": _tf_worker_spec("grace", "GRACE-2L-OAM"),
        "grace_1l_oam": _tf_worker_spec("grace", "GRACE-1L-OAM"),
        "grace_2l_oam_l": _tf_worker_spec("grace", "GRACE-2L-OMAT-large-ft-AM"),
        "grace_3l_oam_l": _tf_worker_spec("grace", "GRACE-3L-OMAT-large-ft-AM"),
        "grace_2l_mptrj": _tf_worker_spec("grace", "GRACE-2L-MP-r6"),
        "chgnet_0_3_0": _runtime_calc_spec(_chgnet),
        "hienet": _checkpoint_spec(_hienet),
        "prophet_oame_mbd": _checkpoint_spec(_prophet, ext=".pt"),
        "nequip_mp_l_0_1": _named_spec(_nequip),
        "nequip_oam_l_0_1": _named_spec(_nequip),
        "nequip_oam_xl_0_1": _named_spec(_nequip),
        "allegro_mp_l_0_1": _named_spec(_nequip),
        "allegro_oam_l_0_1": _named_spec(_nequip),
        "matris_10m_oam": _checkpoint_spec(_matris),
        "matris_10m_mp": _checkpoint_spec(_matris),
        "eqnorm_mptrj": _checkpoint_spec(_eqnorm("eqnorm-mptrj"), ext=".pt"),
        "nequix_mp_1": _named_spec(_nequix, _checkpoint_spec, ext=".nqx"),
        "nequix_mp_1_pft": _named_spec(_nequix, _checkpoint_spec, ext=".nqx"),
        "pet_oam_xl_1_0_0": _checkpoint_spec(_pet),
        "alphanet_v1_mptrj": _named_spec(
            functools.partial(_alphanet, config_url=_ALPHANET_MPTRJ_CONFIG),
            _checkpoint_spec,
        ),
        "alphanet_v1_oam": _named_spec(
            functools.partial(_alphanet, config_url=_ALPHANET_OAM_CONFIG),
            _checkpoint_spec,
        ),
        "m3gnet": _tf_worker_spec("m3gnet"),
        "alignn_ff_mptrj": _checkpoint_spec(_alignn, ext=".zip"),
        "eqv2_s_dens_mp": _checkpoint_spec(_fairchem),
        "eqv2_m_omat_salex_mp": _checkpoint_spec(_fairchem),
        "esen_30m_oam": _checkpoint_spec(_fairchem),
        "esen_30m_mp": _checkpoint_spec(_fairchem),
        "equiformer_v3_mp": _checkpoint_spec(_fairchem),
        "equiformer_v3_oam": _checkpoint_spec(_fairchem),
        # superseded TACE models keep the eager stack their metrics were published
        # with (tace_v1_oam_m's torch 2.9.1 also predates the torch>=2.11 AOTI export)
        "tace_v1_oam_m": _named_spec(
            functools.partial(_tace, accelerate=False), _checkpoint_spec
        ),
        "tace_oam_rra_preview": _named_spec(
            functools.partial(_tace, accelerate=False), _checkpoint_spec
        ),
        "tace_oam_l": _named_spec(
            functools.partial(_tace, eqx_md=True), _checkpoint_spec
        ),
        "tece_oam_rra_1_0": _named_spec(_tace, _checkpoint_spec),
        "bam_mp_core": _checkpoint_spec(_bam, ext=".pkl"),
        "bam_mp_dens": _checkpoint_spec(_bam, ext=".pkl"),
        "race_v2_1_9m_oam_replay": _checkpoint_spec(_race_v2, ext=".pkl"),
        "race_v2_2_12m_oam": _checkpoint_spec(_race_v2, ext=".pkl"),
        # figshare URLs have no extension, but DP picks its backend by it
        "dpa_3_1_mptrj": _checkpoint_spec(_deepmd, ext=".pth"),
        "dpa_3_1_3m_ft": _checkpoint_spec(_deepmd, ext=".pth"),
        "dpa3_v2_mptrj": _checkpoint_spec(_deepmd, ext=".pth"),
        "dpa3_v2_openlam": _checkpoint_spec(_deepmd, ext=".pth"),
        "dpa3_v1_mptrj": _checkpoint_spec(_deepmd, ext=".zip"),
        "dpa3_v1_openlam": _checkpoint_spec(_deepmd, ext=".zip"),
        "dpa_4_0_pro_mptrj": _checkpoint_spec(_deepmd_freeze, ext=".pt"),
        # eager .pt (plain _deepmd, no freeze) for every task: its registered
        # diatomics ran the eager checkpoint and deepmd 3.2's frozen .pt2 (see
        # _deepmd_freeze) shape-guards nall != nloc, failing on ghost-free isolated
        # dimers (NB its 2026-09-05 kappa harmonic run used the frozen .pt2)
        "dpa_4_0_1_pro_mptrj": _checkpoint_spec(_deepmd, ext=".pt"),
        "dpa_4_0_1_pro_physmuon_mptrj": _checkpoint_spec(
            _DPA40_STRICT_GRAPH, ext=".pt"
        ),
        "dpa_4_1_air_oam": _checkpoint_spec(_DPA4_GRAPH, ext=".pt"),
        "dpa_4_1_max_oam": _checkpoint_spec(_DPA4_GRAPH, ext=".pt"),
        "dpa_4_1_max_oam_pft": _checkpoint_spec(_DPA4_GRAPH, ext=".pt"),
        "dpa_4_1c_air_oam": _checkpoint_spec(_DPA4C_GRAPH, ext=".pt"),
        "dpa_4_5_plus_physmuon_mptrj": _checkpoint_spec(_DPA45_GRAPH, ext=".pt"),
        "dpa_4_5_pro_physmuon_oam": _checkpoint_spec(_DPA45_GRAPH, ext=".pt"),
        "equflash_29m_oam": _checkpoint_spec(_equflash, ext=".pt"),
        "equflashv2_45m_oam": _checkpoint_spec(_equflash, ext=".pt"),
        "mena_lam_6": _checkpoint_spec(_mena_lam6, ext=".pt"),
        "ilmlip_s_oam_mpa": _checkpoint_spec(_ilmlip, ext=".pt"),
        "ilmlip_xl_oam_mpa": _checkpoint_spec(_ilmlip, ext=".pt"),
        "ilmlip_xxl_oam_mpa": _checkpoint_spec(_ilmlip, ext=".pt"),
        "hyff_mat_pro_v1_5": _checkpoint_spec(_hyff("mat-pro"), ext=".safetensors"),
        "hyff_mat_flash_v1_5": _checkpoint_spec(_hyff("mat-flash"), ext=".safetensors"),
        # Eager: no Model YAML / environment; do not wrap with _runtime_calc_spec.
        "emt": CalcSpec(_emt),
    }
)


def model_key_of(model: CalcModel) -> str:
    """Hyphenated YAML model_key of a calculator model ('emt' for the debug model)."""
    return model if model == "emt" else model.key


def resolve_calculator(
    model_ref: str, *, task: str, archived_reasons: Mapping[str, str] | None = None
) -> CalcModel:
    """Resolve a Model enum name, model_key or 'emt' to a registered calculator model.

    Raises:
        ValueError: If the reference names no model, a model archived for this task
            (archived_reasons maps Model enum names to reasons), or one without a
            registered calculator.
    """
    if model_ref == "emt":
        return "emt"
    try:
        model = Model.from_ref(model_ref)
    except ValueError:
        raise ValueError(
            f"Unknown model {model_ref!r}, pick from {sorted(CALCULATORS)} or "
            "register it in matbench_discovery/calculators.py"
        ) from None
    if archived_reasons and (reason := archived_reasons.get(model)):
        raise ValueError(f"{model} is archived for {task}: {reason}")
    if model not in CALCULATORS:
        raise ValueError(
            f"{model} has no ASE calculator in matbench_discovery/calculators.py"
        )
    return model


def resolve_cli_calculator(
    parser: argparse.ArgumentParser,
    model_ref: str | None,
    *,
    list_models: bool = False,
    task: str,
    write_yaml: bool = False,
    archived_reasons: Mapping[str, str] | None = None,
) -> CalcModel | None:
    """Shared-runner CLI preamble: print the registry or resolve --model.

    Returns None after printing one name: deps line per registered calculator
    for --list-models. Otherwise resolves the model reference via
    resolve_calculator, exiting via parser.error when the model is missing,
    archived for this task (per archived_reasons), or not registered, or when
    write_yaml is set for the emt debug calculator, which has no YAML.
    """
    if list_models:
        for model_name, spec in CALCULATORS.items():
            if archived_reasons and model_name in archived_reasons:
                continue
            print(
                f"{model_name}: {', '.join(spec.runner_deps()) or '(core deps only)'}"
            )
        return None
    if not model_ref:
        parser.error("--model is required (or pass --list-models)")
    try:
        model = resolve_calculator(
            model_ref, task=task, archived_reasons=archived_reasons
        )
    except ValueError as exc:
        parser.error(f"{exc}, see --list-models")
    if write_yaml and model == "emt":
        parser.error("--write-yaml needs a submitted model, emt has no YAML")
    return model


def make_calculator(
    model: CalcModel,
    device: str | None = None,
    dtype: str | None = None,
    checkpoint: str | None = None,
    task: str | None = None,
) -> Calculator:
    """Instantiate the ASE calculator for a registered model.

    Args:
        model: Registered calculator model (see resolve_calculator).
        device: 'cuda' or 'cpu'. Defaults to auto-detection (cuda if torch sees a GPU,
            except the CPU-only 'emt' debug model).
        dtype: Floating-point precision ('float64' or 'float32'), None for the
            factory's own default. Only factories that declare a dtype parameter
            (MACE, AlphaNet, PET, ...) take one; the others run at their package's
            precision and reject any explicit dtype, which they would ignore.
        checkpoint: Explicit local model artifact for factories that support one.
        task: Optional benchmark task name (e.g. 'md'), forwarded only to factories
            that declare a ``task`` parameter.

    Returns:
        Calculator: The model's ASE calculator.
    """
    device = resolve_device(model, device)
    calc_spec = CALCULATORS[model]
    checkpoint = resolve_checkpoint(model, checkpoint)
    factory_params = inspect.signature(calc_spec.make_calc).parameters
    kwargs: dict[str, str] = {}
    if dtype is not None:
        if "dtype" not in factory_params:
            raise ValueError(
                f"{model} calculator has no dtype option, so {dtype=} would be "
                "ignored: omit it to run at the package's own precision"
            )
        kwargs["dtype"] = dtype
    # Pass optional runtime values only to factories that explicitly declare them.
    if checkpoint is not None:
        if "checkpoint" not in factory_params:
            raise ValueError(
                f"{model} does not support an explicit checkpoint override"
            )
        kwargs["checkpoint"] = checkpoint
    if task is not None and "task" in factory_params:
        kwargs["task"] = task
    return calc_spec.make_calc(device, **kwargs)


def load_calculator(
    model: CalcModel,
    device: str | None = None,
    dtype: str | None = None,
    checkpoint: str | None = None,
    task: str | None = None,
) -> tuple[Calculator, dict[str, Any]]:
    """make_calculator() plus the per-process run provenance every task runner
    records with its costs: where the model actually runs (runs.detect_runtime),
    acceleration flags, the wall time to load the model, including a checksum of its
    weights and the export of compiled kernels that aren't cached yet (lazy JIT warm-up
    stays in the tasks' steady-state run time), package versions, host/Slurm identity
    and the rest of runs.run_environment.

    Raises:
        ValueError: If a torch model's weights are not on the requested device type
            or not in the requested dtype (for factories that take a dtype), or a model
            enabled TF32 matmuls.
    """
    device = resolve_device(model, device)
    calc_spec = CALCULATORS[model]
    dtype_param = inspect.signature(calc_spec.make_calc).parameters.get("dtype")
    if dtype_param is not None and dtype is None:  # the factory's own default
        default = dtype_param.default
        if not isinstance(default, str):
            raise TypeError(f"{model} factory needs a str dtype default: {default!r}")
        dtype = default
    load_start = time.perf_counter()
    checkpoint = resolve_checkpoint(model, checkpoint)
    # Verify the same file was loaded that we hashed. Package-managed weights
    # without a checkpoint path are identified by the model and package versions.
    weights = (_file_state(checkpoint), file_digest(checkpoint)) if checkpoint else None
    calculator = make_calculator(
        model, device=device, dtype=dtype, checkpoint=checkpoint, task=task
    )
    load_time_sec = round(time.perf_counter() - load_start, 2)
    runtime: dict[str, Any] = {
        "cost_source": "runner",
        **detect_runtime(calculator, requested_device=device),
    }
    if task == "md":
        runtime["model_key"] = model_key_of(model)
    if weights and checkpoint:
        state, digest = weights
        if _file_state(checkpoint) != state:
            raise RuntimeError(f"Checkpoint changed during load: {checkpoint}")
        runtime["checkpoint_sha256"] = digest
    if runtime["backend"] == "torch" and runtime["device"] != device.split(":", 1)[0]:
        raise ValueError(
            f"{model} weights are on {runtime['device']!r} but {device=} was "
            "requested: the calculator factory ignores the device"
        )
    if dtype_param is not None:
        if runtime.get("dtype", dtype) != dtype:
            raise ValueError(
                f"{model} weights are {runtime['dtype']} but {dtype=} was requested"
            )
        runtime["dtype"] = dtype
    if "torch" in sys.modules:  # TF32 (Ampere+) shifts forces, see _orb
        import torch

        matmul = torch.backends.cuda.matmul
        # get_float32_matmul_precision() raises once the newer API set TF32
        if (
            matmul.fp32_precision == "tf32"
            if hasattr(matmul, "fp32_precision")
            else matmul.allow_tf32
        ):
            raise ValueError(
                f"{model} enabled TF32 float32 matmuls: load it at full precision"
            )
    runtime |= {
        "acceleration": list(getattr(calculator, ACCELERATION_ATTR, ())),
        "load_time_sec": load_time_sec,
        "n_processes": 1,
        "hostname": socket.gethostname(),
        **run_environment(),
    }
    for env_key in ("SLURM_JOB_ID", "SLURM_ARRAY_TASK_ID"):
        if env_value := os.getenv(env_key):
            runtime[env_key.casefold()] = env_value
    model_packages = (Requirement(dep).name for dep in calc_spec.deps)
    runtime["versions"] = package_versions(
        (
            *("ase", "numpy", "pymatgen", "torch", "jax", "scipy"),
            # kappa: seekpath alone fixes the band path, labels and q-point sampling
            *("matbench-discovery", "phonopy", "phono3py", "seekpath", "spglib"),
            *("moyopy", *model_packages),
        )
    )
    if isinstance(calculator, WorkerCalculator):  # the model's own environment
        runtime["worker_versions"] = calculator.versions
        runtime["worker_packages"] = calculator.all_versions
    print(
        f"Loaded {model} on {runtime['hardware']} ({runtime['device']}, "
        f"{runtime.get('dtype', 'dtype n/a')}) in {load_time_sec} s"
    )
    return calculator, runtime
