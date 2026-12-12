"""Run provenance: hardware and memory detection, resume checks and sharding."""

import hashlib
import importlib.metadata
import json
import os
import platform
import sys
import types
from collections.abc import Iterable, Mapping, Sequence, Sized
from typing import TYPE_CHECKING, Any, Final

from matbench_discovery.enums import Key

if TYPE_CHECKING:
    from ase import Atoms

    from matbench_discovery.calculators import CalcModel

# where the timed work ran: merged units must agree on each, and resumed work must
# match the sessions before it (plus their package versions)
RUN_LABEL_KEYS: Final = ("hardware", "device", "dtype", "acceleration", "backend")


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
    # broad except: a broken CUDA runtime (e.g. driver mismatch mid-job) raises
    # RuntimeError, which must not crash the rollout this instruments
    try:
        import torch

        torch.cuda.reset_peak_memory_stats(runtime.get("torch_device"))
    except Exception:  # noqa: BLE001, S110
        pass


def memory_peaks(
    runtime: Mapping[str, Any], calculator: object, *, succeeded: bool
) -> dict[str, float]:
    """Peak memory in GB (1e9 bytes, 3 decimals): ``max_rss_gb``, the host RSS
    high-water mark since process start plus, for a model worker (runtime records
    ``worker_versions``), the worker's peak (calculator.max_rss; a sum of two
    high-water marks, so an upper bound), omitted where neither reports RSS
    (Windows); and ``max_gpu_mem_gb``, the peak allocated VRAM: for torch CUDA runs on
    ``torch_device`` since the last reset_gpu_peak_memory() (torch's counter reads 0
    for JAX), for a model worker since it started (calculator.max_gpu_mem).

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
        # broad except like reset_gpu_peak_memory: memory introspection failing (broken
        # CUDA runtime) must not crash a run after a multi-hour rollout
        try:
            import torch

            if torch.cuda.is_available():
                peak = torch.cuda.max_memory_allocated(runtime.get("torch_device"))
                mem["max_gpu_mem_gb"] = round(peak / 1e9, 3)
        except Exception:  # noqa: BLE001, S110
            pass
    else:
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


# Element sets of calculator models (keyed by Model enum name or "emt") restricted to
# part of the periodic table (the model registry declares no supported elements);
# other models count as universal.
RESTRICTED_MODEL_ELEMENTS: Final[dict[str, frozenset[str]]] = {
    "emt": frozenset({"H", "Al", "Ni", "Cu", "Pd", "Ag", "Pt", "Au"}),
}


def model_supports_elements(model: CalcModel, symbols: Iterable[str]) -> bool:
    """Whether model can evaluate a structure with these element symbols, used
    by the runners' dry runs to pick structures a restricted debug model handles.
    """
    elements = RESTRICTED_MODEL_ELEMENTS.get(model)
    return elements is None or set(symbols) <= elements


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
