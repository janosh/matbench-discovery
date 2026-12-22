"""Tests for runtime detection, memory peaks and resume-label checks."""

import sys
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

from matbench_discovery import runs


def fake_jax(*device_specs: tuple[str, str]) -> SimpleNamespace:
    """Stub jax module exposing devices as (platform, device_kind) pairs."""
    devices = [
        SimpleNamespace(platform=platform, device_kind=kind)
        for platform, kind in device_specs
    ]
    return SimpleNamespace(devices=lambda: devices)


CPU_LABEL = {"device": "cpu", "hardware": "hw-cpu"}


@pytest.mark.parametrize(
    ("modules", "requested_device", "expected"),
    [
        # no reachable torch weights: labeled by the requested device
        (
            {},
            "cuda",
            {
                "backend": "torch_probe",
                "device": "cuda",
                "torch_device": "cuda",
                "hardware": "hw-cuda",
            },
        ),
        ({}, "cpu", {"backend": "none"} | CPU_LABEL),
        (
            {"jax": fake_jax(("cpu", "cpu"), ("gpu", "NVIDIA H100"))},
            "cuda",
            {"backend": "jax", "device": "gpu", "hardware": "NVIDIA H100"},
        ),
        # JAX without a GPU runs on CPU whatever device was requested
        ({"jax": fake_jax(("cpu", "cpu"))}, "cuda", {"backend": "jax"} | CPU_LABEL),
    ],
)
def test_detect_runtime_without_torch_weights(
    monkeypatch: pytest.MonkeyPatch,
    modules: dict[str, SimpleNamespace],
    requested_device: str,
    expected: dict[str, str],
) -> None:
    """JAX uses its first GPU, else the requested device labels the run."""
    monkeypatch.delitem(sys.modules, "jax", raising=False)
    monkeypatch.setattr(runs, "detect_hardware", lambda device: f"hw-{device}")
    with patch.dict(sys.modules, modules):
        runtime = runs.detect_runtime(object(), requested_device=requested_device)
        assert runtime == expected


@pytest.mark.parametrize(
    ("runtime", "expected_gpu_gb", "succeeded_raises"),
    [
        # non-torch backends never report torch's (meaningless) CUDA counter
        ({"backend": "jax", "device": "gpu"}, None, False),
        ({"backend": "torch", "device": "cpu"}, None, False),
        ({"backend": "torch", "device": "cuda", "torch_device": "cuda:1"}, 2.5, False),
        # a failed unit may not have touched the GPU, but a torch GPU label
        # without VRAM after successful work raises
        ({"backend": "torch_probe", "device": "cuda"}, 0.0, True),
        ({"backend": "torch", "device": "cuda"}, 0.0, True),
    ],
)
def test_memory_peaks(
    runtime: dict[str, str], expected_gpu_gb: float | None, succeeded_raises: bool
) -> None:
    """Peaks report RSS + VRAM, reject GPU labels w/o VRAM; only CUDA resets VRAM."""
    allocated = Mock(return_value=(expected_gpu_gb or 0) * 1e9)
    reset = Mock()
    cuda = SimpleNamespace(
        is_available=lambda: True,
        max_memory_allocated=allocated,
        reset_peak_memory_stats=reset,
    )
    with patch.dict(sys.modules, torch=SimpleNamespace(cuda=cuda)):
        runs.reset_gpu_peak_memory(runtime)
        mem = runs.memory_peaks(runtime, None, succeeded=False)
        # a worker run must get the worker calculator, else its RSS goes unrecorded
        with pytest.raises(ValueError, match="model worker run got non-worker"):
            runs.memory_peaks(runtime | {"worker_versions": {}}, None, succeeded=False)
        if succeeded_raises:
            with pytest.raises(ValueError, match="allocated no CUDA memory"):
                runs.memory_peaks(runtime, None, succeeded=True)
        else:
            assert runs.memory_peaks(runtime, None, succeeded=True) == mem
    assert mem.get("max_gpu_mem_gb") == expected_gpu_gb
    if expected_gpu_gb is None:
        reset.assert_not_called()
    else:
        allocated.assert_called_with(runtime.get("torch_device"))
        reset.assert_called_once_with(runtime.get("torch_device"))
        # a broken CUDA runtime must neither read as a model that skipped its GPU nor
        # replace the error of a unit that already failed
        allocated.side_effect = RuntimeError("driver mismatch")
        with patch.dict(sys.modules, torch=SimpleNamespace(cuda=cuda)):
            with pytest.raises(RuntimeError, match="driver mismatch"):
                runs.memory_peaks(runtime, None, succeeded=True)
            failed_mem = runs.memory_peaks(runtime, None, succeeded=False)
        assert "max_gpu_mem_gb" not in failed_mem
    if sys.platform != "win32":  # Windows lacks the resource module
        # a pytest process peaks at 10s-1000s of MB: KiB/bytes mix-ups land outside
        assert 0.01 < mem["max_rss_gb"] < 64


@pytest.mark.skipif(sys.platform == "win32", reason="Windows lacks resource module")
@pytest.mark.parametrize(
    ("platform", "ru_maxrss", "worker_rss", "expected_gb"),
    [
        ("darwin", 3_000_000_000, None, 3.0),
        ("linux", 3_000_000, None, 3.072),
        # a model worker's raw peak adds to the runner's, in the same units
        ("darwin", 3_000_000_000, 1_000_000_000, 4.0),
        ("linux", 3_000_000, 1_000_000, 4.096),
    ],
)
def test_memory_peaks_rss_units(
    monkeypatch: pytest.MonkeyPatch,
    platform: str,
    ru_maxrss: int,
    worker_rss: int | None,
    expected_gb: float,
) -> None:
    """ru_maxrss is read as bytes on macOS and KiB on Linux, worker peaks added."""
    import resource

    usage = SimpleNamespace(ru_maxrss=ru_maxrss)
    monkeypatch.setattr(resource, "getrusage", lambda _who: usage)
    monkeypatch.setattr(sys, "platform", platform)
    runtime: dict[str, object] = {"backend": "none"}
    calculator: object = object()
    if worker_rss is not None:
        runtime["worker_versions"] = {"python": "3.11.9"}
        calculator = SimpleNamespace(max_rss=worker_rss)
    assert runs.memory_peaks(runtime, calculator, succeeded=True) == {
        "max_rss_gb": expected_gb
    }


def test_worker_gpu_label_needs_gpu_memory() -> None:
    """A TensorFlow worker labels its GPU, which successful work must have used."""
    calculator = SimpleNamespace(worker_gpu="NVIDIA A100", max_rss=1, max_gpu_mem=0)
    runtime = runs.detect_runtime(calculator, requested_device="cuda")
    assert runtime == {
        "backend": "tensorflow",
        "device": "cuda",
        "hardware": "NVIDIA A100",
    }
    with pytest.raises(ValueError, match="allocated no CUDA memory"):
        runs.memory_peaks(runtime, calculator, succeeded=True)
    calculator.max_gpu_mem = 2_500_000_000
    mem = runs.memory_peaks(runtime, calculator, succeeded=True)
    assert mem["max_gpu_mem_gb"] == 2.5


@pytest.mark.parametrize(
    "changed",
    [
        {"hardware": "NVIDIA A100"},
        {"versions": {"ase": "2"}},
        {"worker_versions": {"tensorflow": "2.16.2"}},
        {"dtype": None},
    ],
)
def test_check_resume_labels(changed: dict[str, object]) -> None:
    """Resumed work must share every run label of the session before it."""
    runtime = {"hardware": "NVIDIA H200", "dtype": "float32", "versions": {"ase": "1"}}
    runs.check_resume_labels(runtime, runtime | {"load_time_sec": 0.0}, "ctx")
    with pytest.raises(ValueError, match=f"ctx: cannot resume .*{next(iter(changed))}"):
        runs.check_resume_labels(runtime, runtime | changed, "ctx")
