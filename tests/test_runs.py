"""Tests for runtime detection, memory peaks, environments and resume checks."""

import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

from matbench_discovery import runs


def fake_jax(
    *device_specs: tuple[str, str], stats: dict[str, int] | None = None
) -> SimpleNamespace:
    """Stub jax module exposing devices as (platform, device_kind) pairs."""
    devices = [
        SimpleNamespace(platform=platform, device_kind=kind, memory_stats=lambda: stats)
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
        mem_get_info=lambda _device: (30e9, 40e9),
    )
    no_counts = fake_jax(("gpu", "NVIDIA H100"))  # as with JAX's platform allocator
    with patch.dict(sys.modules, torch=SimpleNamespace(cuda=cuda), jax=no_counts):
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
    in_use = None if expected_gpu_gb is None else 10.0  # total minus free
    assert mem.get("gpu_mem_in_use_gb") == in_use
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


def test_memory_peaks_reads_jax_allocator() -> None:
    """JAX runs report their own GPU's peak, not the CPU device's."""
    jax = fake_jax(("gpu", "NVIDIA H100"), stats={"peak_bytes_in_use": 2_500_000_000})
    jax.devices().insert(0, SimpleNamespace(platform="cpu"))
    with patch.dict(sys.modules, jax=jax):
        runtime = {"backend": "jax", "device": "gpu"}
        assert runs.memory_peaks(runtime, None, succeeded=True)["max_gpu_mem_gb"] == 2.5


def test_run_environment(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Runs record code, packages and tuning variables, but nothing private."""
    for key, value in {
        "ILMLIP_JAX_SPIN": "1",
        "OMP_NUM_THREADS": "8",
        "TACE_USE_CUE": "1",
        "TF_FORCE_GPU_ALLOW_GROWTH": "true",
        "TORCH_HOME": "/home/me/torch",
        "TORCH_EXTENSIONS_DIR": r"C:\Users\me",
        "XLA_FLAGS": "--xla_gpu_autotune_level=0 --xla_dump_to=/home/me",
        "TF_TOKEN_app_terraform_io": "secret",
        "NVIDIA_API_KEY": "secret",
    }.items():
        monkeypatch.setenv(key, value)
    # (site dir, package, version, direct_url.json's url, installer)
    for site_dir, name, version, url, installer in (
        ("first", "folder", "1.0", "file:///home/me/private", "uv"),
        ("first", "ssh", "1.0", "ssh://git@github.com/me/private", "uv"),
        ("first", "git", "1.0", "https://github.com/me/public", "uv"),
        ("first", "conda", "1.0", "file:///home/conda/feedstock", "conda"),
        ("first", "twice", "2.0", None, "pip"),
        ("second", "twice", "1.0", None, "pip"),
        ("first", "", "", None, "pip"),  # as pip leaves after a failed uninstall
    ):
        dist_info = tmp_path / site_dir / f"{name}-{version}.dist-info"
        dist_info.mkdir(parents=True)
        (dist_info / "INSTALLER").write_text(f"{installer}\n")
        if name:
            metadata = f"Name: {name}\nVersion: {version}\n"
            (dist_info / "METADATA").write_text(metadata)
        if url:
            (dist_info / "direct_url.json").write_text(json.dumps({"url": url}))
    monkeypatch.syspath_prepend(tmp_path / "second")
    monkeypatch.syspath_prepend(tmp_path / "first")
    pkg_dir = tmp_path / "matbench_discovery"
    (pkg_dir / "models" / "x").mkdir(parents=True)
    module = pkg_dir / "runs.py"
    module.write_text("one = 1\n")
    monkeypatch.setattr(runs, "PKG_DIR", str(pkg_dir))
    monkeypatch.setattr(runs, "ROOT", str(tmp_path))
    environment = runs.run_environment()
    assert "git_commit" not in environment  # a copy, not a checkout
    assert environment["packages"]["pytest"] == pytest.__version__
    ours = {"folder", "ssh", "git", "conda", "twice"} & environment["packages"].keys()
    found = {name: environment["packages"][name] for name in ours}
    assert found == {"git": "1.0", "conda": "1.0", "twice": "2.0"}
    assert None not in environment["packages"]
    env_vars = environment["env_vars"]
    assert (env_vars["OMP_NUM_THREADS"], env_vars["TACE_USE_CUE"]) == ("8", "1")
    assert env_vars["ILMLIP_JAX_SPIN"] == "1"
    assert env_vars["TF_FORCE_GPU_ALLOW_GROWTH"] == "true"
    assert env_vars["XLA_FLAGS"] == "--xla_gpu_autotune_level=0"
    assert "secret" not in env_vars.values()
    assert {"TORCH_HOME", "TORCH_EXTENSIONS_DIR"}.isdisjoint(env_vars)

    git = ("git", "-C", str(tmp_path), "-c", "user.name=me", "-c", "user.email=me@x.y")
    for args in (("init", "-q"), ("add", "."), ("commit", "-qm", "x"), ("tag", "v1")):
        subprocess.run([*git, *args], check=True)
    # submitters' scripts next to the model YAMLs don't change what runs
    (pkg_dir / "models" / "x" / "train.py").write_text("")
    committed = runs.run_environment()
    assert committed["source_digest"] == environment["source_digest"]
    assert len(committed["git_commit"]) == 40
    # but the workers' scripts in models/ do
    (pkg_dir / "models" / "worker.py").write_text("")
    assert runs.source_digest() != environment["source_digest"]
    module.write_text("one = 2\n")
    edited = runs.run_environment()
    assert edited["source_digest"] != environment["source_digest"]
    assert edited["git_commit"] == f"{committed['git_commit']}-dirty"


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
