"""Tests for runtime detection, memory peaks and resume-label checks."""

import sys
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

from matbench_discovery import runs


def test_detect_runtime_probe_fallback(monkeypatch: pytest.MonkeyPatch) -> None:
    """Calculators without reachable torch weights get the requested device."""
    for framework in ("jax", "tensorflow"):
        monkeypatch.delitem(sys.modules, framework, raising=False)
    monkeypatch.setattr(runs, "detect_hardware", lambda _device: "NVIDIA H200")
    assert runs.detect_runtime(object(), requested_device="cuda") == {
        "backend": "torch_probe",
        "device": "cuda",
        "torch_device": "cuda",
        "hardware": "NVIDIA H200",
    }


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
    """memory_peaks reports RSS + weight-device VRAM, rejecting GPU labels w/o VRAM."""
    allocated = Mock(return_value=(expected_gpu_gb or 0) * 1e9)
    cuda = SimpleNamespace(is_available=lambda: True, max_memory_allocated=allocated)
    with patch.dict(sys.modules, torch=SimpleNamespace(cuda=cuda)):
        mem = runs.memory_peaks(runtime, succeeded=False)
        if succeeded_raises:
            with pytest.raises(ValueError, match="allocated no CUDA memory"):
                runs.memory_peaks(runtime, succeeded=True)
        else:
            assert runs.memory_peaks(runtime, succeeded=True) == mem
    assert mem.get("max_gpu_mem_gb") == expected_gpu_gb
    if expected_gpu_gb is not None:
        allocated.assert_called_with(runtime.get("torch_device"))
    if sys.platform != "win32":  # Windows lacks the resource module
        assert mem["max_rss_gb"] > 0


@pytest.mark.parametrize(
    "changed",
    [{"hardware": "NVIDIA A100"}, {"versions": {"ase": "2"}}, {"dtype": None}],
)
def test_check_resume_labels(changed: dict[str, object]) -> None:
    """Resumed work must share every run label of the session before it."""
    runtime = {"hardware": "NVIDIA H200", "dtype": "float32", "versions": {"ase": "1"}}
    runs.check_resume_labels(runtime, runtime | {"load_time_sec": 0.0}, "ctx")
    with pytest.raises(ValueError, match=f"ctx: cannot resume .*{next(iter(changed))}"):
        runs.check_resume_labels(runtime, runtime | changed, "ctx")
