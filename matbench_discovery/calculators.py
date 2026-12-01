"""Registry of MLIP ASE calculators shared across benchmark tasks.

Runners layer each model's YAML calculator packages onto their own Python 3.14
env via CalcSpec.uv_run_cmd (uv run --with, or --project for override-heavy stacks
like EquFlash).
Factories import packages lazily so listing models needs only core deps.

Registry keys are Model enum names so metrics write to the right YAML.
"""

import argparse
import contextlib
import functools
import hashlib
import inspect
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
import zipfile
from collections.abc import Callable, Iterator, Mapping, MutableMapping, Sequence
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
from typing import Any
from urllib.parse import urlsplit

from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from filelock import FileLock

from matbench_discovery import DEFAULT_CACHE_DIR, ROOT, file_digest

CHECKPOINT_DIR = f"{DEFAULT_CACHE_DIR}/md-checkpoints"
# runner --dtype default; factories without a dtype parameter only accept this value
DEFAULT_DTYPE = "float64"
# generous: AOTInductor exports (TACE) compile every kernel ahead of time
DERIVED_ARTIFACT_TIMEOUT_SEC = 30 * 60
# attribute factories set on calculators to record the acceleration they enabled
ACCELERATION_ATTR = "mbd_acceleration"


def _with_acceleration(calculator: Calculator, *flags: str) -> Calculator:
    """Record a factory's enabled acceleration paths for the cost labels."""
    vars(calculator)[ACCELERATION_ATTR] = tuple(flags)
    return calculator


def _is_non_empty_file(path: str) -> bool:
    """Return whether path exists and has non-zero size."""
    return os.path.isfile(path) and os.path.getsize(path) > 0


def _file_state(path: str) -> tuple[int, int, int]:
    """Return cheap fields that change whenever normal file writes occur."""
    file_stat = os.stat(path)
    return file_stat.st_size, file_stat.st_mtime_ns, file_stat.st_ctime_ns


def _stable_file_sha256(path: str) -> tuple[str, tuple[int, int, int]]:
    """Hash a file outside locks and reject concurrent mutation."""
    state = _file_state(path)
    digest = file_digest(path)
    if _file_state(path) != state:
        raise RuntimeError(f"File changed while hashing: {path}")
    return digest, state


def _cached_file_sha256(path: str) -> tuple[str, tuple[int, int, int]] | None:
    """Hash an existing cache entry, tolerating a concurrent atomic replacement."""
    try:
        return _stable_file_sha256(path) if _is_non_empty_file(path) else None
    except FileNotFoundError, RuntimeError:
        return None


def download_checkpoint(model_key: str, ext: str | None = None) -> str:
    """Download a model's weights from its YAML checkpoint_url to a local cache
    and return the path. Normalizes HuggingFace /blob/ to /resolve/ and
    sciebo share links to direct downloads; figshare URLs are handled by
    download_file. Cached after the first call.

    Args:
        model_key: Model enum name whose YAML carries checkpoint_url.
        ext: Force this file extension (e.g. '.pth' for deepmd, whose loader picks
            its backend by suffix). Defaults to the extension parsed from the URL.
    """
    from matbench_discovery.enums import Model
    from matbench_discovery.remote.download import download_file

    url = Model.from_ref(model_key).metadata["checkpoint_url"]
    if not url:
        raise ValueError(f"{model_key} has no checkpoint_url in its YAML")
    parsed = urlsplit(url)
    hostname = parsed.hostname or ""
    if hostname == "huggingface.co":
        parsed = parsed._replace(path=parsed.path.replace("/blob/", "/resolve/"))
    if hostname.endswith(".sciebo.de") and not parsed.path.endswith("/download"):
        parsed = parsed._replace(path=f"{parsed.path}/download")
    if hostname == "github.com":  # serve the raw file, not the HTML page
        parsed = parsed._replace(path=parsed.path.replace("/blob/", "/raw/"))
    url = parsed.geturl()

    ext = ext or os.path.splitext(url.split("?")[0])[1] or ".ckpt"
    url_hash = hashlib.sha256(url.encode()).hexdigest()[:12]
    dest = f"{CHECKPOINT_DIR}/{model_key}-{url_hash}{ext}"
    os.makedirs(CHECKPOINT_DIR, exist_ok=True)
    # serialize concurrent same-model downloads: parallel array tasks otherwise race on
    # download_file's temp-file rename, leaving losers with a vanished .part file
    with FileLock(f"{dest}.lock"):
        if os.path.isfile(dest) and not _is_non_empty_file(dest):
            os.remove(dest)
        if not _is_non_empty_file(dest):
            download_file(dest, url)
    if not _is_non_empty_file(dest):
        raise RuntimeError(
            f"Empty checkpoint for {model_key} downloaded from {url} to {dest}"
        )
    return dest


def _stage_checkpoint(source: str, dest: str) -> None:
    """Atomically stage a resolved checkpoint in a framework-specific cache.

    This bypasses framework downloaders that a WAF may serve as empty files.
    """
    source_hash, source_state = _stable_file_sha256(source)
    cached_dest = _cached_file_sha256(dest)
    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    with FileLock(f"{dest}.lock"):
        if _file_state(source) != source_state:
            raise RuntimeError(f"Source changed while staging {dest}")
        if (
            cached_dest is not None
            and _is_non_empty_file(dest)
            and _file_state(dest) == cached_dest[1]
            and cached_dest[0] == source_hash
        ):
            return
        tmp_dest = f"{dest}.tmp"
        shutil.copy(source, tmp_dest)
        if _file_state(source) != source_state:
            os.remove(tmp_dest)
            raise RuntimeError(f"Source changed while staging {dest}")
        os.replace(tmp_dest, dest)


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
    """Atomically cache output by command, source contents, and tool versions.

    env_overrides reach the child process only (never os.environ). They are not part
    of the cache recipe, so callers must encode them in dest to keep variants apart.
    """
    if command.count("{output}") != 1:
        raise ValueError("Atomic output command must contain one {output} placeholder")
    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    tmp_dest = f"{os.path.dirname(dest) or '.'}/.tmp.{os.path.basename(dest)}"
    identity_path = f"{dest}.sha256"
    source_identities = tuple(
        (path, *_stable_file_sha256(path)) for path in source_paths
    )
    tool_versions = []
    for package in tool_packages:
        try:
            tool_versions.append((package, version(package)))
        except PackageNotFoundError:
            tool_versions.append((package, "unknown"))
    recipe = (
        # the interpreter path varies per uv run; tool_packages pin the environment
        tuple("python" if arg == sys.executable else arg for arg in command),
        tuple(digest for _path, digest, _state in source_identities),
        tuple(tool_versions),
    )
    recipe_hash = hashlib.sha256(repr(recipe).encode()).hexdigest()
    with FileLock(f"{dest}.lock"):
        # read inside the lock so a waiter reuses what the lock holder just wrote
        cached_dest = _cached_file_sha256(dest)
        if any(
            _file_state(path) != state for path, _digest, state in source_identities
        ):
            raise RuntimeError(f"Source changed while creating {dest}")
        if (
            cached_dest is not None
            and _is_non_empty_file(dest)
            and _file_state(dest) == cached_dest[1]
            and os.path.isfile(identity_path)
        ):
            with open(identity_path, encoding="utf-8") as file:
                if file.read() == f"{recipe_hash}\n{cached_dest[0]}":
                    return
        if os.path.isfile(tmp_dest):
            os.remove(tmp_dest)
        try:
            rendered_command = [
                tmp_dest if argument == "{output}" else argument for argument in command
            ]
            subprocess.run(
                rendered_command,
                check=True,
                timeout=timeout_sec,
                env={**os.environ, **env_overrides} if env_overrides else None,
            )
            if not _is_non_empty_file(tmp_dest):
                command_text = " ".join(rendered_command)
                raise RuntimeError(f"{command_text=} wrote no output to {tmp_dest}")
            if any(
                _file_state(path) != state for path, _digest, state in source_identities
            ):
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
    from packaging.requirements import Requirement
    from packaging.utils import canonicalize_name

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
    from packaging.requirements import Requirement
    from packaging.specifiers import SpecifierSet
    from packaging.utils import canonicalize_name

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
    requires_checkpoint: bool = False
    auto_checkpoint: bool = False
    checkpoint_ext: str | None = None
    worker: bool = False  # deps install in the model's own interpreter (_worker_spec)

    def runner_deps(self, *, cpu: bool = False) -> tuple[str, ...]:
        """YAML dependencies minus packages the shared runner env already provides.

        Runners pin their own Python (>=3.14 per their PEP 723 headers) plus ase,
        numpy, pymatgen, etc. via matbench-discovery, so only model-specific
        calculator packages (incl. torch) are layered on with uv --with. cpu=True
        swaps CUDA builds for CPU ones (see cpu_requirement).
        """
        from packaging.requirements import Requirement
        from packaging.utils import canonicalize_name

        if self.worker:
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
    model_key: str,
    make_calc: Callable[..., Calculator],
    *,
    requires_checkpoint: bool = False,
    auto_checkpoint: bool = False,
    checkpoint_ext: str | None = None,
) -> Callable[[], CalcSpec]:
    """Lazy CalcSpec factory that reads environment from the model YAML.

    model_key must be a Model enum name with an environment block.
    Debug-only keys like emt (no YAML) must register an eager CalcSpec.
    """

    def build() -> CalcSpec:
        """Build the CalcSpec from the model YAML's environment block."""
        from matbench_discovery.enums import MODELS_DIR, Model

        model = Model[model_key]
        environment = model.metadata["environment"]
        uv_config = f"{MODELS_DIR}/{model.family}/uv.toml"
        return CalcSpec(
            make_calc,
            deps=tuple(environment["dependencies"]),
            find_links=tuple(environment.get("find_links", ())),
            extra_index_url=tuple(environment.get("extra_index_urls", ())),
            project=environment.get("project"),
            uv_config=uv_config if os.path.isfile(uv_config) else None,
            requires_checkpoint=requires_checkpoint,
            auto_checkpoint=auto_checkpoint,
            checkpoint_ext=checkpoint_ext,
        )

    return build


def _worker_spec(model_key: str, script: str) -> Callable[[], CalcSpec]:
    """Lazy spec for a model whose stack can't install on the runners' Python (e.g.
    TensorFlow has no cp314 wheels): its YAML python_version and dependencies build a
    separate interpreter running script (relative to MODELS_DIR), which
    WorkerCalculator talks to.
    """

    def build() -> CalcSpec:
        """Build the worker command from the model YAML's environment block."""
        from matbench_discovery.enums import MODELS_DIR, Model

        environment = Model[model_key].metadata["environment"]
        deps = tuple(environment["dependencies"])
        command = [
            *("uv", "run", "--no-project", "--python", environment["python_version"]),
            *(arg for dep in deps for arg in ("--with", dep)),
            *("python", f"{MODELS_DIR}/{script}"),
        ]

        def make_calc(device: str) -> Calculator:
            """Start the model worker (CPU only)."""
            if device != "cpu":
                raise ValueError(
                    f"{model_key} runs in a CPU-only worker, got {device=}"
                )
            return WorkerCalculator(command)

        return CalcSpec(make_calc, deps=deps, worker=True)

    return build


def _checkpoint_spec(
    model_key: str,
    make_calc: Callable[..., Calculator],
    *,
    ext: str | None = None,
    requires_checkpoint: bool = False,
) -> Callable[[], CalcSpec]:
    """Lazy YAML-backed spec with auto-download or required-checkpoint flags."""
    return _runtime_calc_spec(
        model_key,
        make_calc,
        requires_checkpoint=requires_checkpoint,
        auto_checkpoint=not requires_checkpoint,
        checkpoint_ext=ext,
    )


def _named_spec(
    factory: Callable[[str], Callable[..., Calculator]],
    model_key: str,
    *,
    checkpoint: bool = False,
    ext: str | None = None,
    requires_checkpoint: bool = False,
) -> Callable[[], CalcSpec]:
    """Register factory(model_key) under the same YAML-backed key."""
    if checkpoint:
        return _checkpoint_spec(
            model_key,
            factory(model_key),
            ext=ext,
            requires_checkpoint=requires_checkpoint,
        )
    return _runtime_calc_spec(model_key, factory(model_key))


class _CalcRegistry(MutableMapping[str, CalcSpec]):
    """Resolve lazy CalcSpec builders on first [] / .get / iteration."""

    def __init__(self, mapping: dict[str, CalcSpec | Callable[[], CalcSpec]]) -> None:
        """Store resolved specs or lazy builders keyed by calculator key."""
        self._data = dict(mapping)

    def __getitem__(self, key: str) -> CalcSpec:
        """Return the CalcSpec for key, building and caching a lazy entry once."""
        value = self._data[key]
        if not isinstance(value, CalcSpec):
            self._data[key] = value = value()
        return value

    def __setitem__(self, key: str, value: CalcSpec | Callable[[], CalcSpec]) -> None:
        """Register a resolved spec or lazy builder under key."""
        self._data[key] = value

    def __delitem__(self, key: str) -> None:
        """Remove a registered calculator key."""
        del self._data[key]

    def __contains__(self, key: object) -> bool:
        """Return whether key is registered, without building its spec."""
        return key in self._data

    def __iter__(self) -> Iterator[str]:
        """Iterate over registered keys without building their specs."""
        return iter(self._data)

    def __len__(self) -> int:
        """Return the number of registered calculator keys."""
        return len(self._data)


def resolve_checkpoint(model_key: str, checkpoint: str | None = None) -> str | None:
    """Resolve and validate an explicit or registry-managed checkpoint file."""
    spec = CALCULATORS[resolve_calculator_key(model_key)]
    if checkpoint is not None:
        checkpoint = os.path.abspath(checkpoint)
        if not _is_non_empty_file(checkpoint):
            raise FileNotFoundError(f"Checkpoint file not found or empty: {checkpoint}")
        return checkpoint
    if spec.requires_checkpoint:
        raise ValueError(f"{model_key} requires an explicit checkpoint")
    if spec.auto_checkpoint:
        return download_checkpoint(model_key, ext=spec.checkpoint_ext)
    return None


def resolve_device(model_key: str, device: str | None = None) -> str:
    """Resolve an explicit device, else 'cuda' if a GPU is visible to torch. Non-torch
    backends (TensorFlow GRACE, JAX nequix) have no torch installed and ignore the
    device, so they get 'cpu' rather than failing on the import.
    """
    if device is not None:
        return device
    if model_key == "emt":
        return "cpu"
    try:
        import torch
    except ImportError:
        return "cpu"
    return "cuda" if torch.cuda.is_available() else "cpu"


def _mace(checkpoint: str, head: str | None = None) -> Callable[[str, str], Calculator]:
    """MACE-MP foundation model by name, with cuEquivariance on CUDA."""

    def make_calc(device: str, dtype: str = "float64") -> Calculator:
        """Load the MACE model on device in the requested dtype."""
        from mace.calculators import mace_mp

        kwargs: dict[str, Any] = {"head": head} if head else {}
        enable_cueq = device == "cuda"
        calc = mace_mp(
            model=checkpoint,
            device=device,
            default_dtype=dtype,
            enable_cueq=enable_cueq,
            **kwargs,
        )
        return _with_acceleration(calc, *(("cuequivariance",) if enable_cueq else ()))

    return make_calc


def _rune_mobius() -> Callable[[str, str], Calculator]:
    """RUNE Möbius calculator backed by the public inference checkpoint."""

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Load the checkpoint through RUNE's ASE calculator interface."""
        from rune.mobius.plugin import build_calculator

        return build_calculator(checkpoint, device=device)

    return make_calc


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
            digest, _state = _stable_file_sha256(checkpoint)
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
        from orb_models.forcefield.calculator import ORBCalculator
        from orb_models.forcefield.pretrained import ORB_PRETRAINED_MODELS

        model = ORB_PRETRAINED_MODELS[variant]()
        model.to(device)
        return ORBCalculator(model, device=device)

    return make_calc


def _mattersim(checkpoint: str) -> Callable[[str], Calculator]:
    """MatterSim model by checkpoint name (MatterSim downloads it itself)."""

    def make_calc(device: str) -> Calculator:
        """Load the MatterSim calculator on device."""
        from mattersim.forcefield import MatterSimCalculator

        return MatterSimCalculator(load_path=checkpoint, device=device)

    return make_calc


def _sevennet(model: str, modal: str | None = None) -> Callable[..., Calculator]:
    """SevenNet by package model name (or an explicit checkpoint override)."""

    def make_calc(device: str, checkpoint: str | None = None) -> Calculator:
        """Construct SevenNet by name, locking the package's own download."""
        from sevenn.calculator import SevenNetCalculator

        kwargs = {"modal": modal} if modal else {}
        os.makedirs(CHECKPOINT_DIR, exist_ok=True)
        with FileLock(f"{CHECKPOINT_DIR}/sevennet-{model}.lock"):
            return SevenNetCalculator(
                model=checkpoint or model, device=device, **kwargs
            )

    return make_calc


def _sevennet_from_url(modal: str | None = None) -> Callable[..., Calculator]:
    """SevenNet from a required registry checkpoint (no package download to lock)."""

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Construct SevenNet from the registry-downloaded YAML checkpoint_url."""
        from sevenn.calculator import SevenNetCalculator

        kwargs = {"modal": modal} if modal else {}
        return SevenNetCalculator(model=checkpoint, device=device, **kwargs)

    return make_calc


def _grace(model_name: str) -> Callable[[str], Calculator]:
    """GRACE foundation model by name (TensorFlow picks the device)."""

    def make_calc(device: str) -> Calculator:  # noqa: ARG001 - TF picks the device
        """Load the GRACE calculator."""
        from tensorpotential.calculator import grace_fm

        return grace_fm(model_name)

    return make_calc


def _fairchem(device: str, checkpoint: str) -> Calculator:
    """Load a fairchem v1 OCPCalculator from a resolved checkpoint."""
    from fairchem.core import OCPCalculator

    return OCPCalculator(checkpoint_path=checkpoint, cpu=device == "cpu", seed=0)


def _deepmd(device: str, checkpoint: str) -> Calculator:  # noqa: ARG001
    """Load a frozen DeePMD model (DP picks the device and its backend by suffix)."""
    from deepmd.calculator import DP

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
    """Safely and atomically extract a ZIP holding exactly one model, as located by
    find_models (a file or a directory), and return its extracted path.
    """
    extract_dir = f"{os.path.splitext(archive_path)[0]}-extracted"
    tmp_extract_dir = f"{extract_dir}.tmp"
    archive_identity = ":".join(map(str, _file_state(archive_path)))
    identity_path = f"{extract_dir}/.archive-stat"
    tmp_identity_path = f"{tmp_extract_dir}/.archive-stat"
    with FileLock(f"{extract_dir}.lock"):
        existing_paths = find_models(extract_dir)
        if len(existing_paths) == 1 and os.path.isfile(identity_path):
            with open(identity_path, encoding="utf-8") as file:
                if file.read() == archive_identity:
                    return os.path.normpath(existing_paths[0])

        # a run stopped between creating and marking the temp folder leaves it empty
        if (
            os.path.isdir(tmp_extract_dir)
            and not os.path.islink(tmp_extract_dir)
            and not os.listdir(tmp_extract_dir)
        ):
            os.rmdir(tmp_extract_dir)
        # only replace folders this loader created, which always hold .archive-stat
        for dir_path, marker_path in (
            (extract_dir, identity_path),
            (tmp_extract_dir, tmp_identity_path),
        ):
            if os.path.lexists(dir_path) and not os.path.isfile(marker_path):
                raise ValueError(
                    f"Refusing to replace {dir_path}: it lacks the .archive-stat "
                    "marker of folders this loader creates. Delete it if it is a "
                    "stale cache."
                )

        shutil.rmtree(tmp_extract_dir, ignore_errors=True)
        os.makedirs(tmp_extract_dir)
        try:
            # mark the temporary folder before filling it, so an interrupted run
            # leaves a folder the next run may replace
            with open(tmp_identity_path, mode="w", encoding="utf-8") as file:
                file.write(archive_identity)
            with zipfile.ZipFile(archive_path) as archive:
                real_extract_dir = os.path.realpath(tmp_extract_dir)
                for member in archive.infolist():
                    target_path = os.path.realpath(
                        f"{tmp_extract_dir}/{member.filename}"
                    )
                    common_path = os.path.commonpath((real_extract_dir, target_path))
                    if common_path != real_extract_dir:
                        raise ValueError(
                            f"Unsafe path {member.filename!r} in {archive_path}"
                        )
                archive.extractall(tmp_extract_dir)

            model_paths = find_models(tmp_extract_dir)
            if len(model_paths) != 1:
                raise ValueError(
                    f"Expected one model in {archive_path}, got {model_paths}"
                )
            relative_model_path = os.path.relpath(model_paths[0], tmp_extract_dir)
            # rewrite the marker in case the archive shipped its own .archive-stat
            with open(tmp_identity_path, mode="w", encoding="utf-8") as file:
                file.write(archive_identity)
            shutil.rmtree(extract_dir, ignore_errors=True)
            os.replace(tmp_extract_dir, extract_dir)
            return os.path.normpath(f"{extract_dir}/{relative_model_path}")
        finally:
            shutil.rmtree(tmp_extract_dir, ignore_errors=True)


def _deepmd_archive(device: str, checkpoint: str) -> Calculator:  # noqa: ARG001
    """Extract a DeePMD model archive when needed and load its frozen artifact."""
    from deepmd.calculator import DP

    if zipfile.is_zipfile(checkpoint):
        checkpoint = _extract_single_model(checkpoint, _deepmd_model_paths)
    return DP(checkpoint)


def _deepmd_freeze(device: str, checkpoint: str) -> Calculator:
    """Freeze a DeePMD training checkpoint (state dict) and load the frozen model."""
    from deepmd.calculator import DP

    if checkpoint.endswith(".pt2"):
        return DP(checkpoint)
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
    return DP(frozen)


def _alignn(device: str, checkpoint: str) -> Calculator:
    """Load an ALIGNN-FF checkpoint ZIP (config.json + best_model.pt)."""
    from alignn.ff.calculators import AlignnAtomwiseCalculator

    model_dir = _extract_single_model(checkpoint, _alignn_model_dirs)
    return AlignnAtomwiseCalculator(path=model_dir, device=device)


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
        if checkpoint.endswith(".pt2"):
            return DP(checkpoint, **neighbor_options)
        # exports bake in GPU-tuned kernels and inference precision, so key by both
        on_gpu = target.type == "cuda"
        kernel_env = {
            key: os.environ.get(key, default) if on_gpu else "0"
            for key, default in (("DP_TRITON_INFER", "2"), ("DP_CUDA_INFER", "1"))
        } | {"DP_AMP_INFER": os.environ.get("DP_AMP_INFER", "0")}
        gpu = torch.cuda.get_device_name(target) if on_gpu else "cpu"
        gpu = re.sub(r"[^\w.-]+", "-", gpu).strip("-")
        digest, _state = _stable_file_sha256(checkpoint)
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
        return DP(frozen, **neighbor_options)

    return make_calc


# pt exports edge_vec/nlist artifacts, pt-expt graph ones; DeepPot rejects crossings
_DPA4_GRAPH = _deepmd_graph("--pt", nlist_backend="native")
_DPA4C_GRAPH = _deepmd_graph("--pt-expt", neighbor_graph_method="cell")


def _tace(model_key: str, *, accelerate: bool = True) -> Callable[..., Calculator]:
    """TACE from a checkpoint, AOTI-exported per GPU arch unless accelerate=False."""

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Load TACE eagerly on CPU, else export (cached) and load its AOTI package."""
        from tace.interface.ase import TACEAseCalc

        # OpenEquivariance kernels are CUDA-only, so CPU runs stay on the eager path
        if not accelerate or not device.startswith("cuda"):
            return TACEAseCalc(checkpoint, device=device)

        # A user-supplied .pt2 is already deployable. Otherwise export from scratch.
        # Cache the package outside benchmark timing and rebuild it when the source
        # or toolchain changes. The exported graph is compute-capability specific.
        compiled = checkpoint
        if not checkpoint.endswith(".pt2"):
            target = _native_target(device)
            compiled = f"{CHECKPOINT_DIR}/{model_key}-{target}-oeq-aoti.pt2"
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
                env_overrides={"TACE_USE_OEQ": "1", "TACE_USE_COMPILE": "1"},
            )
        calc = TACEAseCalc(
            compiled, device=device, enable_oeq=True, enable_compile=True
        )
        return _with_acceleration(calc, "openequivariance", "torch_aot_inductor")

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


def _nequip(
    model_key: str, *, compile_aoti: bool = True
) -> Callable[[str], Calculator]:
    """NequIP/Allegro calculator from the model's nequip.net registry entry.

    compile_aoti=False evaluates the saved model eagerly (no nequip-compile), for
    models whose AOTI package crashes: no torch release ships a CUDA c-shim for
    aten._linalg_det, and NequIP-OAM-XL's proxy-executor fallback dies with SIGFPE.
    """

    def make_calc(device: str) -> Calculator:
        """Load the registry model eagerly or from its cached AOTI compilation."""
        from nequip.integrations.ase import NequIPCalculator

        from matbench_discovery.enums import Model

        url = Model.from_ref(model_key).metadata["checkpoint_url"]
        registry = f"nequip.net:{url.split('nequip.net/models/')[-1]}"
        if not compile_aoti:
            # private nequip API, but the only eager loader for saved/registry models
            return NequIPCalculator._from_saved_model(  # noqa: SLF001
                registry, device=device, compile_mode="eager"
            )
        # nequip-compile fetches the registry model and compiles it (needs a GPU) to a
        # .nequip.pt2 that from_compiled_model loads. aotinductor because torch>=2.10
        # dropped TorchScript compilation and older torch's TorchScript breaks on
        # Python 3.14 annotations (torch<2.10 AOTI lacked the aten._linalg_det c-shim,
        # miscompiling atomic_energy on the OAM models). Cache + lock: builds once per
        # GPU arch, since the exported kernels are compute-capability specific.
        compiled = f"{CHECKPOINT_DIR}/{model_key}-{_native_target(device)}.nequip.pt2"
        _run_to_atomic_output(
            [
                "nequip-compile",
                registry,
                "{output}",
                "--mode",
                "aotinductor",
                "--device",
                device,
                "--target",
                "ase",
            ],
            compiled,
            tool_packages=("nequip", "torch"),
        )
        calc = NequIPCalculator.from_compiled_model(
            compile_path=compiled, device=device
        )
        return _with_acceleration(calc, "torch_aot_inductor")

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


def _nequix(model_key: str) -> Callable[..., Calculator]:
    """Nequix (JAX backend) loaded from our staged checkpoint."""

    def make_calc(
        device: str,  # noqa: ARG001 - jax picks the device
        checkpoint: str,
    ) -> Calculator:
        """Stage checkpoint and load it with the JAX Nequix calculator."""
        from nequix.calculator import NequixCalculator

        # NequixCalculator auto-downloads by name via figshare (WAF can serve 0 bytes);
        # stage our checkpoint and pass model_path so it loads ours directly.
        # use_kernel=False avoids the openequivariance extension (installed separately)
        dest = os.path.expanduser(f"~/.cache/nequix/{model_key}.nqx")
        _stage_checkpoint(checkpoint, dest)
        return NequixCalculator(model_path=dest, backend="jax", use_kernel=False)

    return make_calc


def _matris(model: str, cache_name: str) -> Callable[..., Calculator]:
    """MatRIS by registered name, loading our checkpoint staged in its cache."""

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Stage checkpoint in MatRIS's cache and load the calculator on device."""
        from matris.applications import MatRISCalculator

        # MatRIS.load() only takes a registered model name and resolves it to
        # ~/.cache/matris/<cache_name> (its built-in figshare downloader serves 0 bytes
        # behind a WAF), so stage our YAML checkpoint there before constructing the calc
        _stage_checkpoint(
            checkpoint, os.path.expanduser(f"~/.cache/matris/{cache_name}")
        )
        return MatRISCalculator(model=model, device=device)

    return make_calc


def _alphanet(model_key: str, config_url: str) -> Callable[..., Calculator]:
    """AlphaNet from a checkpoint plus its commit-pinned architecture config."""

    def make_calc(device: str, checkpoint: str, dtype: str = "float64") -> Calculator:
        """Fetch the cached config and load AlphaNet in the requested precision."""
        from alphanet.config import All_Config
        from alphanet.infer.calc import AlphaNetCalculator

        from matbench_discovery.remote.download import download_file

        # AlphaNet needs an architecture config json (not bundled in the weights) that
        # matches the checkpoint; use the model-specific commit-pinned upstream config
        config_hash = hashlib.sha256(config_url.encode()).hexdigest()[:12]
        config_path = f"{CHECKPOINT_DIR}/{model_key}-config-{config_hash}.json"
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
    from metatomic.torch.ase_calculator import MetatomicCalculator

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
    """Energy, forces and stress from a model served by a CPU-only worker process in
    its own interpreter, one JSON line per structure each way (see _worker_spec).
    """

    implemented_properties = ["energy", "free_energy", "forces", "stress"]  # noqa: RUF012

    def __init__(self, command: Sequence[str]) -> None:
        """Start the worker, raising here (not per structure) if it can't load."""
        super().__init__()
        self.command = command
        self.worker = self._start()

    def _start(self) -> subprocess.Popen[str]:
        """Launch the worker and wait for the ready line it sends once loaded."""
        worker = subprocess.Popen(
            self.command,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
            env={**os.environ, "CUDA_VISIBLE_DEVICES": ""},  # runner labels say CPU
            start_new_session=True,  # its own process group for _kill_worker
        )
        if worker.stdout is None or worker.stdout.readline() != '{"ready": true}\n':
            exit_code = _kill_worker(worker)
            raise RuntimeError(f"model worker failed to start (exit {exit_code})")
        return worker

    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: Sequence[str] = ("energy",),
        system_changes: Sequence[str] = all_changes,
    ) -> None:
        """Send the structure to the worker and read back its results."""
        import json

        import numpy as np

        super().calculate(atoms, properties, system_changes)
        if self.worker.poll() is not None:  # a crash (e.g. OOM kill) fails only the
            self.worker = self._start()  # structure it hit, not every later one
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

    return RACECalculator(model=checkpoint, device=device)


def _mena_lam6(device: str, checkpoint: str) -> Calculator:
    """Load Mena-LAM-6 in strict FP32 with lot="mp", picking each structure's PBE or
    PBE+U source by MP2020's composition rule (O or F with V, Cr, Mn, Fe, Co, Ni, Mo or
    W) instead of MenaCalculator's coordination heuristic, so stretched oxides keep the
    +U source. Per-atom +U masks stay coordination-based, as in training. Any
    user-supplied atoms.info["u_flag"] is overridden.
    """
    from lam4.calc import MenaCalculator
    from lam4.registry.hubbard import MP_HUBBARD_ANIONS, MP_HUBBARD_METALS

    def with_u_flag(atoms: Atoms) -> Atoms:
        atoms_copy = atoms.copy()  # never carries atoms' calculator
        numbers = set(atoms_copy.numbers.tolist())
        is_u = bool(numbers & MP_HUBBARD_ANIONS) and bool(numbers & MP_HUBBARD_METALS)
        atoms_copy.info["u_flag"] = int(is_u)
        return atoms_copy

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

    return MenaMP2020Calculator.from_checkpoint(
        checkpoint,
        device=device,
        lot="mp",
        dtype="float32",
        precision="fp32_ieee",
        weights="ema",
        add_dispersion=False,
        compile=False,
    )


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
    from ilmlip import load_calculator

    engine, kernels = ("cpp", "cpu") if device == "cpu" else ("jax", "fused")
    jax_kwargs = {"kernels": kernels} if engine == "jax" else {}
    calc = load_calculator(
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
    import json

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
            "of jax (jax[cuda12]) or select the CPU with JAX_PLATFORMS=cpu"
        )

    import cuequivariance_jax as cuex
    import cuequivariance_jax.segmented_polynomials.segmented_polynomial as seg_poly
    import numpy as np
    from ase.calculators.calculator import Calculator as AseCalculator
    from ase.calculators.calculator import all_changes
    from jax._src.interpreters import partial_eval
    from race_v2.data.loaders import fixed_collate_fn
    from race_v2.data.stream_data import _cast, _to_graph
    from race_v2.inference import relax_batched
    from race_v2.inference.predict import DEFAULT_CORE_EXCLUSION

    # jax 0.12 calls DCE rules with (used_outputs, live_inputs, eqn), but
    # cuequivariance-jax 0.13 registers a (used_outputs, eqn) rule (0.14 ships both)
    dce_rule = partial_eval.dce_rules[seg_poly.segmented_polynomial_p]
    if len(inspect.signature(dce_rule).parameters) == 2:
        partial_eval.dce_rules[seg_poly.segmented_polynomial_p] = (
            lambda used_outputs, _live_inputs, eqn: dce_rule(used_outputs, eqn)
        )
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

    class RACEv2JaxCalculator(AseCalculator):
        """Energy, forces and stress of one structure from the jitted JAX model."""

        implemented_properties = ("energy", "free_energy", "forces", "stress")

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
            if not self.atoms.pbc.all():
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
            graph = _to_graph(
                _cast(
                    {k: v for k, v in payload.items() if k != "numbers"},
                    evaluator.dtype,
                )
            )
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


def _hyff(model_name: str) -> Callable[[str, str], Calculator]:
    """HyFF v1.5 ASE calculator in strict FP32 (TF32 disabled).

    Loads weights from the resolved ``checkpoint`` (auto-downloaded from the YAML
    ``checkpoint_url`` or overridden via ``--checkpoint``). When the safetensors file
    has no sibling architecture JSON (as in the shared checkpoint cache), stages the
    model's packaged ``weights.json`` alongside it so ``hyff`` validates its config
    and SHA-256. Disables TF32 so CUDA runs match strict IEEE float32, guards
    ``hyff``'s flagship path against zero-edge structures (e.g. dimers at the 6 Å
    cutoff) and Triton 3.6's Hopper pipelining bug in FP16x3 ``FrozenProjection``,
    and loads the eager model at construction so ``runs.detect_runtime`` reports
    device and dtype. On CUDA, long fixed-cell periodic trajectories (e.g. NVT MD)
    automatically promote to ``hyff``'s compiled fixed-cell engine after 256
    consecutive calls on the same system (with ``precision="fp32"`` for ``mat-pro``),
    falling back cleanly to eager if the per-process compiled-engine budget is
    exhausted.
    """

    def make_calc(device: str, checkpoint: str) -> Calculator:
        """Instantiate a strict-FP32 ``HyFFCalculator`` on ``device``."""
        import numpy as np
        import torch
        from hyff.calculator import HyFFCalculator
        from hyff.models import edge_kernels
        from hyff.models.flagship import kernels as flagship_kernels
        from hyff.models.flagship import model as flagship_model
        from hyff.registry import PACKAGE_CHECKPOINTS
        from hyff.weights import config_path, entry_path

        os.environ.setdefault("NVIDIA_TF32_OVERRIDE", "0")
        os.environ.setdefault("TORCH_ALLOW_TF32_CUBLAS_OVERRIDE", "0")
        torch.backends.cuda.matmul.allow_tf32 = False
        torch.backends.cudnn.allow_tf32 = False
        torch.set_float32_matmul_precision("highest")

        # hyff 1.5.0 reshapes [0, -1] on zero-edge graphs (e.g. 6.0 Å dimers); guard
        # both empty-edge sites idempotently without changing non-empty graphs
        if not getattr(edge_kernels.compact, "_mbd_zero_edge_guard", False):
            orig_compact = edge_kernels.compact

            def safe_compact(
                dense: torch.Tensor,
                lmax: int,
                mmax: int,
                index: torch.Tensor | None = None,
            ) -> torch.Tensor:
                if dense.shape[0] != 0:
                    return orig_compact(dense, lmax, mmax, index)
                if index is None:
                    index = edge_kernels.compact_index(lmax, mmax).to(dense.device)
                return dense.flatten(1).index_select(1, index)

            vars(safe_compact)["_mbd_zero_edge_guard"] = True
            edge_kernels.compact = safe_compact

        orig_edge_path = flagship_model.V2Block._edge_path  # noqa: SLF001
        if not getattr(orig_edge_path, "_mbd_zero_edge_guard", False):

            def safe_edge_path(
                block: flagship_model.V2Block,
                x: torch.Tensor,
                sn: torch.Tensor,
                edge: Mapping[str, torch.Tensor],
                n_atoms: int,
            ) -> torch.Tensor:
                if edge["src"].shape[0] == 0:
                    return x.new_zeros(
                        n_atoms, (block.lmax + 1) ** 2, block.edge_channels
                    )
                return orig_edge_path(block, x, sn, edge, n_atoms)

            vars(safe_edge_path)["_mbd_zero_edge_guard"] = True
            flagship_model.V2Block._edge_path = safe_edge_path  # noqa: SLF001

        # Triton 3.6's Hopper pipeliner miscompiles num_stages=3 in flagship's
        # FP16x3 FrozenProjection kernel; evaluate strict-FP32 projections with
        # exact IEEE FP32 cuBLAS matmul instead.
        orig_proj_fwd = flagship_kernels.FrozenProjection.forward
        if not getattr(orig_proj_fwd, "_mbd_fp32_matmul_guard", False):

            def safe_proj_forward(
                proj: flagship_kernels.FrozenProjection, x: torch.Tensor
            ) -> torch.Tensor:
                if proj.fast:
                    return orig_proj_fwd(proj, x)
                out = torch.matmul(x, proj.direct)
                return out if proj.bias is None else out + proj.bias

            vars(safe_proj_forward)["_mbd_fp32_matmul_guard"] = True
            flagship_kernels.FrozenProjection.forward = safe_proj_forward

        selected = entry_path(checkpoint)
        sidecar = config_path(selected)
        if not sidecar.is_file():
            _stage_checkpoint(
                str(PACKAGE_CHECKPOINTS / model_name / "weights.json"),
                str(sidecar),
            )

        class _HyFFAdaptiveCalculator(HyFFCalculator):
            """Start eager (zero setup on variable-structure tasks) and promote long
            fixed-cell periodic trajectories on CUDA to hyff's compiled fast engine.
            """

            _promote_after = 256

            def __init__(self) -> None:
                super().__init__(
                    model_name, weights=str(selected), engine="eager", device=device
                )
                self._fast_options: dict[str, Any] = (
                    {"precision": "fp32"} if "pro" in model_name else {}
                )
                self._same_fixed_key: tuple[bytes, bytes, float, int] | None = None
                self._same_fixed_count = 0
                self._fast_blocked_keys: set[tuple[bytes, bytes, float, int]] = set()

            def calculate(
                self,
                atoms: Atoms | None = None,
                properties: Sequence[str] = ("energy",),
                system_changes: Sequence[str] = all_changes,
            ) -> None:
                target = atoms if atoms is not None else self.atoms
                if self.device.startswith("cuda") and target is not None:
                    charge, multiplicity, periodic = self.system_state(target)
                    if periodic:
                        fixed_key = (
                            np.ascontiguousarray(
                                target.numbers, dtype=np.int64
                            ).tobytes(),
                            np.ascontiguousarray(
                                target.cell.array, dtype=np.float64
                            ).tobytes(),
                            charge,
                            multiplicity,
                        )
                        if fixed_key == self._same_fixed_key:
                            self._same_fixed_count += 1
                        else:
                            if self.engine == "fast":
                                self.close()
                                self.engine = "eager"
                                self.options = {}
                            self._same_fixed_key = fixed_key
                            self._same_fixed_count = 1
                        if (
                            self.engine == "eager"
                            and self._same_fixed_count >= self._promote_after
                            and fixed_key not in self._fast_blocked_keys
                        ):
                            self.options = dict(self._fast_options)
                            self.engine = "fast"
                            try:
                                super().calculate(atoms, properties, system_changes)
                            except RuntimeError:
                                self.close()
                                self.engine = "eager"
                                self.options = {}
                                self._fast_blocked_keys.add(fixed_key)
                            else:
                                return
                    else:
                        if self.engine == "fast":
                            self.close()
                            self.engine = "eager"
                            self.options = {}
                        self._same_fixed_key = None
                        self._same_fixed_count = 0
                super().calculate(atoms, properties, system_changes)

        return _HyFFAdaptiveCalculator()

    return make_calc


def _emt(device: str) -> Calculator:  # noqa: ARG001 - CPU only, debug model
    """Load ASE's EMT calculator (debug model, CPU only)."""
    from ase.calculators.emt import EMT

    return EMT()


_ALPHANET_PRETRAINED = (
    "https://raw.githubusercontent.com/zmyybc/AlphaNet/"
    "65f8ea9330459e0106867d1c694aec4139c6cb19/pretrained"
)


def _deepmd_spec(
    model_key: str,
    make_calc: Callable[..., Calculator] = _deepmd,
    *,
    ext: str = ".pth",
) -> Callable[[], CalcSpec]:
    """YAML-backed DeePMD spec with managed checkpoint download.

    DP selects its backend by file suffix, so force ext (figshare URLs are
    extensionless and would otherwise save as '.ckpt').
    """
    return _checkpoint_spec(model_key, make_calc, ext=ext)


CALCULATORS: _CalcRegistry = _CalcRegistry(
    {
        "mace_soyo_mptrj": _checkpoint_spec(
            "mace_soyo_mptrj", _mace_soyo("mptraj"), ext=".pth"
        ),
        "mace_soyo_oam": _checkpoint_spec(
            "mace_soyo_oam", _mace_soyo("salexmp"), ext=".pth"
        ),
        "mace_mp_0": _runtime_calc_spec("mace_mp_0", _mace("medium")),
        "mace_mpa_0": _runtime_calc_spec("mace_mpa_0", _mace("medium-mpa-0")),
        "mobius_oam": _checkpoint_spec("mobius_oam", _rune_mobius(), ext=".pt"),
        "orb_v2": _runtime_calc_spec("orb_v2", _orb("orb-v2")),
        "orb_v3": _runtime_calc_spec("orb_v3", _orb("orb-v3-conservative-inf-mpa")),
        "orb_v2_mptrj": _runtime_calc_spec("orb_v2_mptrj", _orb("orb-mptraj-only-v2")),
        "mattersim_v1_5m": _runtime_calc_spec(
            "mattersim_v1_5m", _mattersim("mattersim-v1.0.0-5m.pth")
        ),
        "sevennet_0": _runtime_calc_spec("sevennet_0", _sevennet("7net-0")),
        "sevennet_l3i5": _runtime_calc_spec("sevennet_l3i5", _sevennet("7net-l3i5")),
        "sevennet_mf_ompa": _checkpoint_spec(
            "sevennet_mf_ompa",
            _sevennet_from_url(modal="mpa"),
        ),
        "sevennet_omni_i12": _runtime_calc_spec(
            "sevennet_omni_i12", _sevennet("7net-omni-i12", modal="mpa")
        ),
        "grace_2l_oam": _runtime_calc_spec("grace_2l_oam", _grace("GRACE-2L-OAM")),
        "grace_1l_oam": _runtime_calc_spec("grace_1l_oam", _grace("GRACE-1L-OAM")),
        "grace_2l_oam_l": _runtime_calc_spec(
            "grace_2l_oam_l", _grace("GRACE-2L-OMAT-large-ft-AM")
        ),
        "grace_3l_oam_l": _runtime_calc_spec(
            "grace_3l_oam_l", _grace("GRACE-3L-OMAT-large-ft-AM")
        ),
        "grace_2l_mptrj": _runtime_calc_spec(
            "grace_2l_mptrj", _grace("GRACE-2L-MP-r6")
        ),
        "chgnet_0_3_0": _runtime_calc_spec("chgnet_0_3_0", _chgnet),
        "hienet": _checkpoint_spec("hienet", _hienet),
        "prophet_oame_mbd": _checkpoint_spec("prophet_oame_mbd", _prophet, ext=".pt"),
        "nequip_mp_l_0_1": _named_spec(_nequip, "nequip_mp_l_0_1"),
        "nequip_oam_l_0_1": _named_spec(_nequip, "nequip_oam_l_0_1"),
        # eager: its AOTI package SIGFPEs in the aten._linalg_det proxy fallback
        "nequip_oam_xl_0_1": _runtime_calc_spec(
            "nequip_oam_xl_0_1", _nequip("nequip_oam_xl_0_1", compile_aoti=False)
        ),
        "allegro_mp_l_0_1": _named_spec(_nequip, "allegro_mp_l_0_1"),
        "allegro_oam_l_0_1": _named_spec(_nequip, "allegro_oam_l_0_1"),
        "matris_10m_oam": _checkpoint_spec(
            "matris_10m_oam", _matris("matris_10m_oam", "MatRIS_10M_OAM.pth.tar")
        ),
        "matris_10m_mp": _checkpoint_spec(
            "matris_10m_mp", _matris("matris_10m_mp", "MatRIS_10M_MP.pth.tar")
        ),
        "eqnorm_mptrj": _checkpoint_spec(
            "eqnorm_mptrj", _eqnorm("eqnorm-mptrj"), ext=".pt"
        ),
        "nequix_mp_1": _named_spec(_nequix, "nequix_mp_1", checkpoint=True, ext=".nqx"),
        "nequix_mp_1_pft": _named_spec(
            _nequix, "nequix_mp_1_pft", checkpoint=True, ext=".nqx"
        ),
        "pet_oam_xl_1_0_0": _checkpoint_spec("pet_oam_xl_1_0_0", _pet),
        "alphanet_v1_mptrj": _checkpoint_spec(
            "alphanet_v1_mptrj",
            _alphanet("alphanet_v1_mptrj", f"{_ALPHANET_PRETRAINED}/MPtrj/mp.json"),
        ),
        "alphanet_v1_oam": _checkpoint_spec(
            "alphanet_v1_oam",
            _alphanet("alphanet_v1_oam", f"{_ALPHANET_PRETRAINED}/OMA/oma.json"),
        ),
        "m3gnet": _worker_spec("m3gnet", "m3gnet/tf_worker.py"),
        "alignn_ff_mptrj": _checkpoint_spec("alignn_ff_mptrj", _alignn, ext=".zip"),
        "eqv2_s_dens_mp": _checkpoint_spec("eqv2_s_dens_mp", _fairchem),
        "eqv2_m_omat_salex_mp": _checkpoint_spec("eqv2_m_omat_salex_mp", _fairchem),
        "esen_30m_oam": _checkpoint_spec("esen_30m_oam", _fairchem),
        "esen_30m_mp": _checkpoint_spec("esen_30m_mp", _fairchem),
        "equiformer_v3_mp": _checkpoint_spec(
            "equiformer_v3_mp", _fairchem, requires_checkpoint=True
        ),
        "equiformer_v3_oam": _checkpoint_spec(
            "equiformer_v3_oam", _fairchem, requires_checkpoint=True
        ),
        # superseded TACE models keep the eager stack their metrics were published
        # with: their torch 2.9.1 pins predate the torch>=2.11 AOTI export needs
        "tace_v1_oam_m": _checkpoint_spec(
            "tace_v1_oam_m", _tace("tace_v1_oam_m", accelerate=False)
        ),
        "tace_oam_rra_preview": _checkpoint_spec(
            "tace_oam_rra_preview", _tace("tace_oam_rra_preview", accelerate=False)
        ),
        "tace_oam_l": _named_spec(_tace, "tace_oam_l", checkpoint=True),
        "tece_oam_rra_1_0": _named_spec(_tace, "tece_oam_rra_1_0", checkpoint=True),
        "bam_mp_core": _checkpoint_spec("bam_mp_core", _bam, ext=".pkl"),
        "bam_mp_dens": _checkpoint_spec("bam_mp_dens", _bam, ext=".pkl"),
        "race_v2_1_9m_oam_replay": _checkpoint_spec(
            "race_v2_1_9m_oam_replay", _race_v2, ext=".pkl"
        ),
        "dpa_3_1_mptrj": _deepmd_spec("dpa_3_1_mptrj"),
        "dpa_3_1_3m_ft": _deepmd_spec("dpa_3_1_3m_ft"),
        "dpa3_v2_mptrj": _deepmd_spec("dpa3_v2_mptrj"),
        "dpa3_v2_openlam": _deepmd_spec("dpa3_v2_openlam"),
        "dpa3_v1_mptrj": _deepmd_spec("dpa3_v1_mptrj", _deepmd_archive, ext=".zip"),
        "dpa3_v1_openlam": _deepmd_spec("dpa3_v1_openlam", _deepmd_archive, ext=".zip"),
        "dpa_4_0_pro_mptrj": _deepmd_spec(
            "dpa_4_0_pro_mptrj", _deepmd_freeze, ext=".pt"
        ),
        # eager .pt (plain _deepmd, no freeze) for every task: its registered
        # diatomics ran the eager checkpoint and deepmd 3.2's frozen .pt2 (see
        # _deepmd_freeze) shape-guards nall != nloc, failing on ghost-free isolated
        # dimers (NB its 2026-09-05 kappa harmonic run used the frozen .pt2)
        "dpa_4_0_1_pro_mptrj": _deepmd_spec("dpa_4_0_1_pro_mptrj", ext=".pt"),
        "dpa_4_1_air_oam": _deepmd_spec("dpa_4_1_air_oam", _DPA4_GRAPH, ext=".pt"),
        "dpa_4_1_max_oam": _deepmd_spec("dpa_4_1_max_oam", _DPA4_GRAPH, ext=".pt"),
        "dpa_4_1_max_oam_pft": _deepmd_spec(
            "dpa_4_1_max_oam_pft", _DPA4_GRAPH, ext=".pt"
        ),
        "dpa_4_1c_air_oam": _deepmd_spec("dpa_4_1c_air_oam", _DPA4C_GRAPH, ext=".pt"),
        "equflash_29m_oam": _checkpoint_spec("equflash_29m_oam", _equflash, ext=".pt"),
        "equflashv2_45m_oam": _checkpoint_spec(
            "equflashv2_45m_oam", _equflash, ext=".pt"
        ),
        "mena_lam_6": _checkpoint_spec("mena_lam_6", _mena_lam6, ext=".pt"),
        "ilmlip_s_oam_mpa": _checkpoint_spec("ilmlip_s_oam_mpa", _ilmlip, ext=".pt"),
        "ilmlip_xl_oam_mpa": _checkpoint_spec("ilmlip_xl_oam_mpa", _ilmlip, ext=".pt"),
        "ilmlip_xxl_oam_mpa": _checkpoint_spec(
            "ilmlip_xxl_oam_mpa", _ilmlip, ext=".pt"
        ),
        "hyff_mat_pro_v1_5": _checkpoint_spec(
            "hyff_mat_pro_v1_5", _hyff("mat-pro"), ext=".safetensors"
        ),
        "hyff_mat_flash_v1_5": _checkpoint_spec(
            "hyff_mat_flash_v1_5", _hyff("mat-flash"), ext=".safetensors"
        ),
        # Eager: no Model YAML / environment; do not wrap with _runtime_calc_spec.
        "emt": CalcSpec(_emt),
    }
)


def _model_ref_key(model_ref: str) -> str:
    """Resolve a Model ref to its registry key, preserving debug-only keys."""
    from matbench_discovery.enums import Model

    try:
        return Model.from_ref(model_ref).name
    except ValueError:
        return model_ref


def resolve_calculator_key(model_ref: str) -> str:
    """Resolve a Model ref or debug key to a registered calculator key."""
    model_key = _model_ref_key(model_ref)
    if model_key not in CALCULATORS:
        raise ValueError(
            f"Unknown model {model_ref!r}, pick from {sorted(CALCULATORS)} or "
            "register it in matbench_discovery/calculators.py"
        )
    return model_key


def resolve_cli_calculator(
    parser: argparse.ArgumentParser,
    model_ref: str | None,
    *,
    list_models: bool = False,
    archived_reasons: Mapping[str, str] | None = None,
    task: str = "task",
) -> str | None:
    """Shared-runner CLI preamble: print the registry or resolve --model.

    Returns None after printing one key: deps line per registered calculator
    for --list-models. Otherwise resolves the model reference to a calculator
    key, exiting via parser.error when the model is missing, archived for this
    task (per archived_reasons), or not registered.
    """
    if list_models:
        for model_key, spec in CALCULATORS.items():
            if archived_reasons and model_key in archived_reasons:
                continue
            print(f"{model_key}: {', '.join(spec.runner_deps()) or '(core deps only)'}")
        return None
    if not model_ref:
        parser.error("--model is required (or pass --list-models)")

    model_key = _model_ref_key(model_ref)
    if archived_reasons and (reason := archived_reasons.get(model_key)):
        parser.error(f"{model_key} {task} is archived: {reason}")
    try:
        return resolve_calculator_key(model_key)
    except ValueError as exc:
        parser.error(f"{exc}, see --list-models")


def load_calculator(
    model_key: str,
    device: str | None = None,
    dtype: str = DEFAULT_DTYPE,
    checkpoint: str | None = None,
) -> Calculator:
    """Instantiate the ASE calculator for a registered model.

    Args:
        model_key: Key into CALCULATORS (a Model enum name).
        device: 'cuda' or 'cpu'. Defaults to auto-detection (cuda if torch sees a GPU,
            except the CPU-only 'emt' debug model).
        dtype: Floating-point precision ('float64' or 'float32'). Passed to
            factories that declare a dtype parameter (MACE, AlphaNet, PET). Others
            keep their package default and reject any non-default dtype, so a
            recorded float32 run can't silently have run at package precision.
        checkpoint: Explicit local model artifact for factories that support one.

    Returns:
        Calculator: The model's ASE calculator.
    """
    model_key = resolve_calculator_key(model_key)
    device = resolve_device(model_key, device)
    calc_spec = CALCULATORS[model_key]
    checkpoint = resolve_checkpoint(model_key, checkpoint)
    factory_params = inspect.signature(calc_spec.make_calc).parameters
    kwargs: dict[str, str] = {}
    if "dtype" in factory_params:
        kwargs["dtype"] = dtype
    elif dtype != DEFAULT_DTYPE:
        raise ValueError(
            f"{model_key} calculator has no dtype option, so {dtype=} would be "
            f"ignored; only the package default ({DEFAULT_DTYPE=}) is supported"
        )
    # Pass optional runtime values only to factories that explicitly declare them.
    if checkpoint is not None:
        if "checkpoint" not in factory_params:
            raise ValueError(
                f"{model_key} does not support an explicit checkpoint override"
            )
        kwargs["checkpoint"] = checkpoint
    return calc_spec.make_calc(device, **kwargs)


def load_calculator_with_runtime(
    model_key: str,
    device: str | None = None,
    dtype: str = DEFAULT_DTYPE,
    checkpoint: str | None = None,
) -> tuple[Calculator, dict[str, Any]]:
    """load_calculator() plus the per-process run provenance every task runner
    records with its costs: where the model actually runs (runs.detect_runtime),
    acceleration flags, the factory call's wall time (lazy JIT warm-up stays in the
    tasks' steady-state run time), package versions and host/Slurm identity.

    Raises:
        ValueError: If a torch model's weights are not on the requested device type
            or not in the requested dtype (for factories that take a dtype).
    """
    from packaging.requirements import Requirement

    from matbench_discovery.runs import detect_runtime, package_versions

    model_key = resolve_calculator_key(model_key)
    device = resolve_device(model_key, device)
    load_start = time.perf_counter()
    calculator = load_calculator(
        model_key, device=device, dtype=dtype, checkpoint=checkpoint
    )
    load_time_sec = round(time.perf_counter() - load_start, 2)
    runtime: dict[str, Any] = {
        "cost_source": "runner",
        **detect_runtime(calculator, requested_device=device),
    }
    if runtime["backend"] == "torch" and runtime["device"] != device.split(":", 1)[0]:
        raise ValueError(
            f"{model_key} weights are on {runtime['device']!r} but {device=} was "
            "requested: the calculator factory ignores the device"
        )
    calc_spec = CALCULATORS[model_key]
    if "dtype" in inspect.signature(calc_spec.make_calc).parameters:
        if runtime.get("dtype", dtype) != dtype:
            raise ValueError(
                f"{model_key} weights are {runtime['dtype']} but {dtype=} was requested"
            )
        runtime["dtype"] = dtype
    runtime |= {
        "acceleration": list(getattr(calculator, ACCELERATION_ATTR, ())),
        "load_time_sec": load_time_sec,
        "n_processes": 1,
        "hostname": socket.gethostname(),
    }
    for env_key in ("SLURM_JOB_ID", "SLURM_ARRAY_TASK_ID"):
        if env_value := os.getenv(env_key):
            runtime[env_key.casefold()] = env_value
    model_packages = (Requirement(dep).name for dep in calc_spec.deps)
    runtime["versions"] = package_versions(
        (
            *("ase", "numpy", "pymatgen", "torch", "jax", "tensorflow", "scipy"),
            # kappa: seekpath alone fixes the band path, labels and q-point sampling
            *("matbench-discovery", "phonopy", "phono3py", "seekpath", "spglib"),
            *("moyopy", *model_packages),
        )
    )
    print(
        f"Loaded {model_key} on {runtime['hardware']} ({runtime['device']}, "
        f"{runtime.get('dtype', 'dtype n/a')}) in {load_time_sec} s"
    )
    return calculator, runtime
