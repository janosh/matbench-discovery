"""DPA4/DPA4C export routing, device guard and kernel cache separation."""

# ruff: noqa: SLF001

import os
import platform
import sys
from collections.abc import Callable
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from matbench_discovery import calculators


def fake_device(name: str) -> SimpleNamespace:
    """Mimic torch.device: 'cuda' has index None, 'cuda:1' index 1."""
    dev_type, _, index = name.partition(":")
    return SimpleNamespace(type=dev_type, index=int(index) if index else None)


@pytest.fixture
def fake_deepmd(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SimpleNamespace:
    """Stub torch and DeePMD (imported on cuda:0) so export policy runs on CPU."""
    cuda = SimpleNamespace(get_device_name=Mock(return_value="NVIDIA A800 (SXM4)"))
    env = SimpleNamespace(DEVICE=fake_device("cuda:0"))
    calc_cls, exporter = Mock(), Mock()
    torch = SimpleNamespace(device=fake_device, cuda=cuda)
    monkeypatch.setitem(sys.modules, "torch", torch)
    monkeypatch.setitem(sys.modules, "deepmd.calculator", SimpleNamespace(DP=calc_cls))
    monkeypatch.setitem(sys.modules, "deepmd.pt_expt.utils.env", env)
    monkeypatch.setattr(calculators, "CHECKPOINT_DIR", str(tmp_path))
    monkeypatch.setattr(calculators, "_run_to_atomic_output", exporter)
    for key in ("DP_TRITON_INFER", "DP_CUDA_INFER", "DP_AMP_INFER"):
        monkeypatch.delenv(key, raising=False)
    checkpoint = tmp_path / "model.pt"
    checkpoint.write_bytes(b"weights")
    return SimpleNamespace(
        checkpoint=str(checkpoint),
        calc_cls=calc_cls,
        exporter=exporter,
        cuda=cuda,
        env=env,
    )


@pytest.mark.parametrize(
    ("factory", "backend", "options"),
    [
        (calculators._DPA4_GRAPH, "--pt", {"nlist_backend": "native"}),
        (calculators._DPA4C_GRAPH, "--pt-expt", {"neighbor_graph_method": "cell"}),
    ],
)
def test_deepmd_graph_export_and_load(
    fake_deepmd: SimpleNamespace,
    factory: Callable[..., object],
    backend: str,
    options: dict[str, str],
) -> None:
    """Each architecture exports with its CLI and loads with its neighbor builder."""
    factory("cuda", fake_deepmd.checkpoint)
    (command, frozen), kwargs = fake_deepmd.exporter.call_args
    checkpoint = fake_deepmd.checkpoint
    assert command == ["dp", backend, "freeze", "-c", checkpoint, "-o", "{output}"]
    host = f"{sys.platform}-{platform.machine()}"
    assert frozen.endswith(f"-{backend[2:]}-{host}-NVIDIA-A800-SXM4-2-1-0.pt2")
    assert kwargs["env_overrides"] == {
        "DP_TRITON_INFER": "2",
        "DP_CUDA_INFER": "1",
        "DP_AMP_INFER": "0",
    }
    assert kwargs["timeout_sec"] == 3 * 60 * 60
    fake_deepmd.calc_cls.assert_called_once_with(frozen, **options)

    # an existing .pt2 skips export
    fake_deepmd.exporter.reset_mock()
    factory("cuda", "validated.pt2")
    fake_deepmd.exporter.assert_not_called()
    fake_deepmd.calc_cls.assert_called_with("validated.pt2", **options)


def test_deepmd_graph_cache_key_tracks_inputs(
    fake_deepmd: SimpleNamespace, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Weights, GPU model and kernel/precision policy each get their own export."""
    other_checkpoint = tmp_path / "other.pt"
    other_checkpoint.write_bytes(b"other weights")
    variants = [
        (fake_deepmd.checkpoint, "A800", {}),
        (str(other_checkpoint), "A800", {}),
        (fake_deepmd.checkpoint, "A100", {}),
        (fake_deepmd.checkpoint, "A100", {"DP_TRITON_INFER": "0"}),
        (fake_deepmd.checkpoint, "A100", {"DP_AMP_INFER": "1"}),
    ]
    paths = []
    for checkpoint, gpu_name, env in variants:
        fake_deepmd.cuda.get_device_name.return_value = gpu_name
        for key, value in env.items():
            monkeypatch.setenv(key, value)
        calculators._DPA4_GRAPH("cuda", checkpoint)
        paths.append(fake_deepmd.exporter.call_args.args[1])
        for key in env:
            monkeypatch.delenv(key)
    assert len(set(paths)) == len(variants)


@pytest.mark.parametrize(
    ("requested", "imported", "suffix"),
    [
        ("cpu", "cpu", "-cpu-0-0-0.pt2"),
        ("cuda:1", "cuda:0", None),
        ("cpu", "cuda:0", None),
    ],
)
def test_deepmd_graph_device_guard(
    fake_deepmd: SimpleNamespace, requested: str, imported: str, suffix: str | None
) -> None:
    """Matching devices export (CPU without GPU kernels); mismatches never run."""
    fake_deepmd.env.DEVICE = fake_device(imported)
    if suffix is None:
        with pytest.raises(ValueError, match="DeePMD initialized on"):
            calculators._DPA4_GRAPH(requested, fake_deepmd.checkpoint)
        fake_deepmd.exporter.assert_not_called()
        fake_deepmd.calc_cls.assert_not_called()
        return
    calculators._DPA4_GRAPH(requested, fake_deepmd.checkpoint)
    assert fake_deepmd.exporter.call_args.args[1].endswith(suffix)
    if requested == "cpu":
        fake_deepmd.cuda.get_device_name.assert_not_called()


@pytest.mark.parametrize(
    "case",
    [
        (
            calculators._DPA45_GRAPH,
            ["dp", "--pt-expt", "freeze", "--single-rank"],
            "-pt-expt-{host}-NVIDIA-A800-SXM4-t2-c2-a0-tf32off.pt2",
            ("2", "2"),
            {"neighbor_graph_method": "auto"},
        ),
        (
            calculators._DPA40_STRICT_GRAPH,
            ["dp", "--pt", "freeze"],
            "-pt-{host}-NVIDIA-A800-SXM4-t1-c1-a0-tf32off.pt2",
            ("1", "1"),
            {"nlist_backend": "native"},
        ),
    ],
)
def test_deepmd_strict_fp32_export_and_guards(
    fake_deepmd: SimpleNamespace,
    monkeypatch: pytest.MonkeyPatch,
    case: tuple[Callable[..., object], list[str], str, tuple[str, str], dict[str, str]],
) -> None:
    """Strict-FP32 factories disable TF32/AMP, enforce env guards, and cache `.pt2`."""
    factory, cmd_prefix, suffix, lvls, dp_kwargs = case
    matmul = SimpleNamespace(fp32_precision="tf32")
    cudnn = SimpleNamespace(fp32_precision="tf32")
    monkeypatch.setattr(
        sys.modules["torch"],
        "backends",
        SimpleNamespace(cuda=SimpleNamespace(matmul=matmul), cudnn=cudnn),
        raising=False,
    )
    expected_env = {
        "NVIDIA_TF32_OVERRIDE": "0",
        "TORCH_ALLOW_TF32_CUBLAS_OVERRIDE": "0",
        "DP_TF32_INFER": "0",
        "DP_AMP_INFER": "0",
        "DP_CUTILE_INFER": "0",
        "DP_CUTE_INFER": "0",
        "DP_TRITON_INFER": lvls[0],
        "DP_CUDA_INFER": lvls[1],
    }
    for key in expected_env:
        monkeypatch.setenv(key, "")
        monkeypatch.delenv(key)

    for env_key, env_val, match in (
        ("DP_AMP_INFER", "1", "DP_AMP_INFER=0"),
        ("DP_TF32_INFER", "1", "DP_TF32_INFER=0"),
        ("DP_TRITON_INFER", "3", "DP_TRITON_INFER <= 2"),
    ):
        monkeypatch.setenv(env_key, env_val)
        with pytest.raises(ValueError, match=match):
            factory("cuda", fake_deepmd.checkpoint)
        monkeypatch.delenv(env_key, raising=False)
    fake_deepmd.exporter.assert_not_called()
    assert matmul.fp32_precision == cudnn.fp32_precision == "tf32"
    assert os.environ.keys().isdisjoint(expected_env)

    fake_deepmd.calc_cls.return_value.dp.deep_eval._device = fake_device("cuda:0")
    factory("cuda", fake_deepmd.checkpoint)
    assert os.environ.keys().isdisjoint(expected_env)
    assert matmul.fp32_precision == "ieee"
    assert cudnn.fp32_precision == "ieee"
    (command, frozen), kwargs = fake_deepmd.exporter.call_args
    assert command == [*cmd_prefix, "-c", fake_deepmd.checkpoint, "-o", "{output}"]
    host = f"{sys.platform}-{platform.machine()}"
    assert frozen.endswith(suffix.format(host=host))
    assert kwargs["env_overrides"] == expected_env
    fake_deepmd.calc_cls.assert_called_once_with(frozen, **dp_kwargs)

    fake_deepmd.exporter.reset_mock()
    assert factory("cuda", "validated.pt2") is fake_deepmd.calc_cls.return_value
    assert os.environ.keys().isdisjoint(expected_env)
    fake_deepmd.exporter.assert_not_called()
    fake_deepmd.calc_cls.assert_called_with("validated.pt2", **dp_kwargs)


@pytest.mark.parametrize(
    "factory",
    [calculators._DPA45_GRAPH, calculators._DPA40_STRICT_GRAPH],
    ids=["dpa45", "dpa40_strict"],
)
def test_deepmd_strict_fp32_rejects_cpu_archive_on_cuda(
    fake_deepmd: SimpleNamespace,
    monkeypatch: pytest.MonkeyPatch,
    factory: Callable[..., object],
) -> None:
    """A CPU archive overrides DeePMD's default device even on a CUDA host."""
    monkeypatch.delenv("DP_TF32_INFER", raising=False)
    fake_deepmd.calc_cls.return_value.dp.deep_eval._device = fake_device("cpu")
    with pytest.raises(ValueError, match="loaded on cpu, but cuda was requested"):
        factory("cuda", "cpu.pt2")
    fake_deepmd.exporter.assert_not_called()
