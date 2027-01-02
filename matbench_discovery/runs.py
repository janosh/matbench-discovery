"""Run provenance: hardware, memory and environment, resume checks and sharding."""

import glob
import hashlib
import importlib.metadata
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import traceback
import types
from collections.abc import Iterable, Mapping, Sequence, Sized
from typing import TYPE_CHECKING, Any, Final

from matbench_discovery import PKG_DIR, ROOT
from matbench_discovery.enums import Key

if TYPE_CHECKING:
    from ase import Atoms

    from matbench_discovery.calculators import CalcModel

# where the timed work ran: merged units must agree on each, and resumed work must
# match the sessions before it (plus their package versions)
RUN_LABEL_KEYS: Final = ("hardware", "device", "dtype", "acceleration", "backend")
# environment variables that tune threads, kernels and allocators or that model loaders
# read. No bare TF_ or NVIDIA_: Terraform's tokens and NVIDIA_API_KEY start with them
TUNING_ENV_PREFIXES: Final = (
    *("OMP_", "MKL_", "OPENBLAS_", "CUDA_", "HIP_", "ROCR_", "XLA_", "JAX_"),
    *("TORCH_", "PYTORCH_", "TF_ENABLE_", "TF_FORCE_", "TF_GPU_", "TF_XLA_"),
    "NVIDIA_TF32_OVERRIDE",
    *("BAM_", "DP_", "EQX_", "HYFF_", "ILMLIP_", "LAM4_", "MACE_", "RACE_V2_"),
    *("SEVENNET_", "TACE_"),
)
# absolute POSIX and Windows paths in JSON text, folders with spaces included, but not
# URLs or units such as eV/A
LOCAL_PATH: Final = re.compile(
    r"(?:(?<![\w.:/])|(?<=\\[nrt])|(?<=file://))/(?:[\w.@+-][\w.@+ ()=-]*/)+[\w.@+-]+"
    r"|\b[A-Za-z]:(?:\\\\|/(?!/))(?:[^\"\\/]*(?:\\\\|/))*[^\"\\/\s]*"
)


def detect_hardware(device: str) -> str:
    """Name of the torch-style ``device`` (e.g. ``cuda:1``) as
    torch.cuda.get_device_name spells it, ``CPU (<arch>)`` for CPUs.

    Raises:
        ValueError: If a CUDA device is requested but torch sees no GPU.
    """
    if not device.startswith("cuda"):
        return f"CPU ({platform.processor() or platform.machine()})"
    import torch

    if not torch.cuda.is_available():
        raise ValueError(f"{device=} requested but torch.cuda.is_available() is False")
    return torch.cuda.get_device_name(torch.device(device))


def source_digest() -> str:
    """Hash of the package's own modules, which tells what commit a copy without git
    history is, or that it was edited.
    """
    hasher = hashlib.sha256()
    paths = glob.glob("**/*.py", root_dir=PKG_DIR, recursive=True)
    for path in sorted(path.replace(os.sep, "/") for path in paths):
        if not re.match(r"models/.*/", path):  # submitters' own scripts, never run
            with open(f"{PKG_DIR}/{path}", mode="rb") as file:
                hasher.update(f"{path}\n".encode() + file.read())
    return hasher.hexdigest()


def run_environment() -> dict[str, Any]:
    """What sets a run's speed and memory besides its model, GPU and run labels: the
    benchmark's code (``source_digest``, plus in a checkout its ``git_commit``, which
    ends in -dirty if any tracked file was edited), all ``packages`` except those
    installed from a folder or over SSH, which may be private, ``env_vars``
    (TUNING_ENV_PREFIXES, without paths) and, on Linux, the ``cpu`` and ``gpu_driver``.
    """
    packages: dict[str, str] = {}
    for dist in importlib.metadata.distributions():
        origin = json.loads(dist.read_text("direct_url.json") or "{}").get("url", "")
        # conda packages can name the folder they were built in
        is_conda = (dist.read_text("INSTALLER") or "").strip() == "conda"
        name = dist.metadata.get("Name")  # None for broken installs
        # Python imports the first of several versions
        if name and (is_conda or not origin.startswith(("file:", "ssh:"))):
            packages.setdefault(name, dist.version)
    env_vars: dict[str, str] = {}
    for key, value in os.environ.items():
        if key.startswith(TUNING_ENV_PREFIXES):
            parts = value.split() if key.endswith("_FLAGS") else [value]
            if parts := [part for part in parts if not re.search(r"[/\\]", part)]:
                env_vars[key] = " ".join(parts)
    environment: dict[str, Any] = {
        "source_digest": source_digest(),
        "packages": packages,
        "env_vars": env_vars,
    }
    # exists: .git is a file in worktrees. Without it git would report a parent repo
    if os.path.exists(f"{ROOT}/.git") and shutil.which("git"):
        command = ["git", "-C", ROOT, "describe", "--always", "--abbrev=40", "--dirty"]
        command += ["--exclude=*"]  # the commit, not the closest tag
        commit = subprocess.run(command, capture_output=True, text=True, check=False)
        if commit.returncode == 0:
            environment["git_commit"] = commit.stdout.strip()
    for key, path, pattern in (
        ("cpu", "/proc/cpuinfo", r"model name\s*: (.+)"),
        ("gpu_driver", "/proc/driver/nvidia/version", r"Kernel Module.*?\s(\d[\d.]+)"),
        ("gpu_driver", "/sys/module/amdgpu/version", r"(\S+)"),
    ):
        if os.path.isfile(path):
            with open(path, encoding="utf-8") as file:
                if match := re.search(pattern, file.read()):
                    environment[key] = match[1]
    return environment


def _torch_runtime(obj: object) -> dict[str, str] | None:
    """Device, dtype and hardware of the first floating-point torch parameter or
    buffer reachable from ``obj`` (breadth-first over attributes and container
    items), None when no torch module is reachable.
    """
    if "torch" not in sys.modules:  # never import torch for JAX models
        return None
    import torch

    skip_types = (str, bytes, int, float, type, types.ModuleType, types.FunctionType)
    seen: set[int] = set()
    frontier: list[object] = [obj]
    for _depth in range(5):  # obj plus up to 4 attribute/container hops
        next_frontier: list[object] = []
        for item in frontier:
            if id(item) in seen or isinstance(item, skip_types) or len(seen) > 20_000:
                continue
            seen.add(id(item))
            if isinstance(item, torch.nn.Module):
                for tensor in (*item.parameters(), *item.buffers()):
                    if tensor.is_floating_point():
                        return {
                            "backend": "torch",
                            "device": tensor.device.type,
                            "torch_device": str(tensor.device),
                            "dtype": str(tensor.dtype).removeprefix("torch."),
                            "hardware": detect_hardware(str(tensor.device)),
                        }
            elif isinstance(item, dict):
                next_frontier.extend(item.values())
            elif isinstance(item, list | tuple):
                next_frontier.extend(item)
            elif hasattr(item, "__dict__") and not isinstance(item, torch.Tensor):
                next_frontier.extend(vars(item).values())
        frontier = next_frontier
    return None


def detect_runtime(calculator: object, *, requested_device: str) -> dict[str, str]:
    """Backend, device, hardware and (when known) dtype and ``torch_device`` a
    calculator actually runs on.

    Torch models are located through their parameters (so a factory ignoring the
    requested device is labeled truthfully), JAX models through JAX's first visible
    GPU. Unreachable torch modules fall back to backend ``torch_probe`` labeled by
    the requested device (memory_peaks later requires measured VRAM to back a GPU
    label). TensorFlow models run in a worker process that names its GPU
    (WorkerCalculator.worker_gpu); on CPU they label ``none``.
    """
    if worker_gpu := getattr(calculator, "worker_gpu", None):
        return {"backend": "tensorflow", "device": "cuda", "hardware": worker_gpu}
    if (torch_runtime := _torch_runtime(calculator)) is not None:
        return torch_runtime
    backend = "jax" if "jax" in sys.modules else ""
    if backend:
        import jax

        if gpus := [dev for dev in jax.devices() if dev.platform == "gpu"]:
            return {"backend": "jax", "device": "gpu", "hardware": gpus[0].device_kind}
    elif requested_device.startswith("cuda"):
        return {
            "backend": "torch_probe",
            "device": "cuda",
            "torch_device": requested_device,
            "hardware": detect_hardware(requested_device),
        }
    return {
        "backend": backend or "none",
        "device": "cpu",
        "hardware": detect_hardware("cpu"),
    }


def _is_torch_cuda_run(runtime: Mapping[str, Any]) -> bool:
    """Whether torch's CUDA caching-allocator counters measure this run's VRAM."""
    return runtime.get("backend") in {"torch", "torch_probe"} and str(
        runtime.get("device", "")
    ).startswith("cuda")


def reset_gpu_peak_memory(runtime: Mapping[str, Any]) -> None:
    """Reset a torch CUDA run's peak-VRAM counter so memory_peaks() measures only
    work after this point (e.g. one rollout of a multi-system process).
    """
    if not _is_torch_cuda_run(runtime):
        return
    try:
        import torch

        torch.cuda.reset_peak_memory_stats(runtime.get("torch_device"))
    except Exception:  # noqa: BLE001, S110 - a broken CUDA runtime fails the run itself
        pass


def memory_peaks(
    runtime: Mapping[str, Any], calculator: object, *, succeeded: bool
) -> dict[str, float]:
    """Peak memory in GB (1e9 bytes, 3 decimals): ``max_rss_gb``, the host RSS
    high-water mark since process start plus, for a model worker (runtime records
    ``worker_versions``), the worker's peak (calculator.max_rss; a sum of two
    high-water marks, so an upper bound), omitted where neither reports RSS
    (Windows); and ``max_gpu_mem_gb``, the peak allocated VRAM: for torch CUDA runs on
    ``torch_device`` since the last reset_gpu_peak_memory(), for JAX and a model worker
    (calculator.max_gpu_mem) since the process started. Torch CUDA runs add
    ``gpu_mem_in_use_gb``, everything the GPU holds right after the work: also torch's
    cache, the CUDA context and other libraries' memory, but any other process, too.

    Raises:
        ValueError: If ``succeeded`` (a failed unit may never touch the GPU) but a
            torch CUDA or TensorFlow run allocated no VRAM: the model is not on its
            labeled GPU.
            Or if a worker run's calculator has no max_rss (not the worker).
    """
    mem: dict[str, float] = {}
    if "worker_versions" in runtime and not hasattr(calculator, "max_rss"):
        raise ValueError(f"model worker run got non-worker calculator {calculator!r}")
    raw_rss = getattr(calculator, "max_rss", None) or 0
    try:
        import resource

        raw_rss += resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except ImportError:
        pass
    if raw_rss:
        # ru_maxrss unit is bytes on macOS but KiB on Linux
        factor = 1 if sys.platform == "darwin" else 1024
        mem["max_rss_gb"] = round(raw_rss * factor / 1e9, 3)
    if runtime.get("backend") == "tensorflow":
        worker_gpu_mem = getattr(calculator, "max_gpu_mem", None) or 0
        mem["max_gpu_mem_gb"] = round(worker_gpu_mem / 1e9, 3)
    elif _is_torch_cuda_run(runtime):
        try:
            import torch

            if torch.cuda.is_available():
                torch_device = runtime.get("torch_device")
                peak = torch.cuda.max_memory_allocated(torch_device)
                mem["max_gpu_mem_gb"] = round(peak / 1e9, 3)
                n_free, n_total = torch.cuda.mem_get_info(torch_device)
                mem["gpu_mem_in_use_gb"] = round((n_total - n_free) / 1e9, 3)
        except Exception:
            if succeeded:  # a failed unit still needs its original error recorded
                raise
    else:
        if runtime.get("backend") == "jax" and runtime.get("device") == "gpu":
            import jax

            gpu = next(dev for dev in jax.devices() if dev.platform == "gpu")
            # None if XLA_PYTHON_CLIENT_ALLOCATOR picks one that keeps no counts
            if peak := (gpu.memory_stats() or {}).get("peak_bytes_in_use"):
                mem["max_gpu_mem_gb"] = round(peak / 1e9, 3)
        return mem
    if succeeded and not mem.get("max_gpu_mem_gb", 0) > 0:
        raise ValueError(
            f"Run labeled {runtime.get('hardware')!r} on device "
            f"{runtime.get('device')!r} ({runtime.get('backend')} backend) allocated "
            f"no CUDA memory ({mem}) despite successful work: the model is not "
            "running on that GPU"
        )
    return mem


def check_resume_labels(
    previous: Mapping[str, Any], runtime: Mapping[str, Any], context: str
) -> None:
    """Require work resumed by ``runtime`` to share the run labels and (runner and
    model worker) package versions of the session that wrote ``previous``: a summed
    cost over two GPUs, precisions or environments describes neither.

    Raises:
        ValueError: Naming the differing labels (before, now).
    """
    keys = (
        *RUN_LABEL_KEYS,
        "model_key",
        "checkpoint_sha256",
        "versions",
        "worker_versions",
    )
    labels = [{key: meta.get(key) for key in keys} for meta in (previous, runtime)]
    # JSON-normalized: stored labels round-tripped through JSON (tuples -> lists)
    before, now = json.loads(json.dumps(labels, default=str))
    if diff := {
        key: (before[key], now[key]) for key in keys if before[key] != now[key]
    }:
        raise ValueError(
            f"{context}: cannot resume under different run labels (before, now): "
            f"{diff}; use the original model and environment or a new output directory"
        )


def error_info(exc: BaseException) -> dict[str, str]:
    """Message and traceback of an error for published files: local paths are cut to
    file names.
    """
    info = {
        "message": f"{type(exc).__name__}: {exc}",
        "traceback": "".join(traceback.format_exception(exc)),
    }
    text = json.dumps(info, ensure_ascii=False)
    return json.loads(
        LOCAL_PATH.sub(lambda path: re.split(r"[/\\]", path[0])[-1], text)
    )


def package_versions(package_names: Iterable[str]) -> dict[str, str]:
    """Return installed versions for Python and the requested packages."""
    versions = {"python": sys.version.split()[0]}
    for package_name in sorted(set(package_names)):
        try:
            versions[package_name] = importlib.metadata.version(package_name)
        except importlib.metadata.PackageNotFoundError:
            continue
    return versions


def shard_selection(n_shards: int | None, shard_index: int | None) -> tuple[int, int]:
    """Validate the explicit ``--n-shards``/``--shard-index`` pair (default: one shard
    over the whole dataset).

    Raises:
        ValueError: On an out-of-range selection, or a Slurm array task without an
            explicit shard index (every task would otherwise run the whole dataset).
    """
    n_shards = 1 if n_shards is None else n_shards
    if n_shards < 1:
        raise ValueError(f"n_shards must be positive, got {n_shards}")
    if shard_index is None:
        if n_shards > 1 or os.getenv("SLURM_ARRAY_TASK_ID"):
            raise ValueError(
                "--shard-index is required with --n-shards > 1 and in Slurm arrays, "
                "e.g. --n-shards 10 --shard-index $SLURM_ARRAY_TASK_ID"
            )
        shard_index = 0
    if not 0 <= shard_index < n_shards:
        raise ValueError(
            f"shard_index must be in [0, {n_shards - 1}], got {shard_index}"
        )
    return n_shards, shard_index


def model_supports_elements(model: CalcModel, symbols: Iterable[str]) -> bool:
    """Whether model can evaluate a structure with these element symbols, used
    by the runners' dry runs to pick structures the EMT debug model handles. The model
    registry declares no supported elements, so all other models count as universal.
    """
    emt_elements = {"H", "Al", "Ni", "Cu", "Pd", "Ag", "Pt", "Au"}
    return model != "emt" or emt_elements.issuperset(symbols)


def partition_material_ids(
    items_by_id: Mapping[str, Sized], n_shards: int
) -> list[list[str]]:
    """Deterministically balance sized items across shards by total length."""
    if n_shards < 1:
        raise ValueError(f"n_shards must be positive, got {n_shards}")
    if n_shards > len(items_by_id):
        raise ValueError(
            f"n_shards ({n_shards}) cannot exceed structures ({len(items_by_id)})"
        )
    shards: list[list[str]] = [[] for _ in range(n_shards)]
    shard_sizes = [0] * n_shards
    for item_id, item in sorted(
        items_by_id.items(), key=lambda pair: (-len(pair[1]), pair[0])
    ):
        shard_idx = min(range(n_shards), key=lambda idx: (shard_sizes[idx], idx))
        shards[shard_idx].append(item_id)
        shard_sizes[shard_idx] += len(item)
    return shards


def material_id_hash(material_ids: Sequence[str]) -> str:
    """Return an order-independent digest for a material-ID collection."""
    joined_ids = "\n".join(sorted(map(str, material_ids)))
    return hashlib.sha256(joined_ids.encode()).hexdigest()


def material_id_from_atoms(atoms: Atoms) -> str:
    """Extract the material ID from an ASE Atoms info mapping."""
    material_id = atoms.info.get(str(Key.mat_id))
    if not isinstance(material_id, str) or not material_id:
        raise ValueError(f"No {Key.mat_id} in Atoms.info keys {sorted(atoms.info)}")
    return material_id
