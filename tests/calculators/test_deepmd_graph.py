"""DPA4/DPA4C export routing, device guard and kernel cache separation."""

# ruff: noqa: SLF001

import os
import platform
import sys
from collections.abc import Callable, Generator
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from typing import override
from unittest.mock import Mock

import pytest

from matbench_discovery import calculators


class FakeDevice:
    """Mimic torch.device, including its string representation in error messages."""

    def __init__(self, name: str) -> None:
        """Keep the index unset for bare device names such as `cuda`."""
        self.type, _, index = name.partition(":")
        self.index = int(index) if index else None

    @override
    def __str__(self) -> str:
        """Include an explicit device index, even for GPU zero."""
        return self.type if self.index is None else f"{self.type}:{self.index}"


@pytest.fixture
def fake_deepmd(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SimpleNamespace:
    """Stub torch and DeePMD (imported on cuda:0) so export policy runs on CPU."""
    cuda = SimpleNamespace(get_device_name=Mock(return_value="NVIDIA A800 (SXM4)"))
    env = SimpleNamespace(DEVICE=FakeDevice("cuda:0"))
    calc_cls, exporter = Mock(), Mock()
    torch = SimpleNamespace(device=FakeDevice, cuda=cuda)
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
        torch=torch,
    )


@pytest.mark.parametrize(
    ("factory", "backend", "options"),
    [
        (calculators._DPA4_GRAPH, "--pt", {"nlist_backend": "native"}),
        (calculators._DPA4C_GRAPH, "--pt-expt", {"neighbor_graph_method": "cell"}),
    ],
    ids=["dpa4", "dpa4c"],
)
def test_deepmd_graph_export_and_load(
    fake_deepmd: SimpleNamespace,
    factory: Callable[..., object],
    backend: str,
    options: dict[str, str],
) -> None:
    """Each architecture exports with its CLI and loads with its neighbor builder."""
    calc = factory("cuda", fake_deepmd.checkpoint)
    assert vars(calc)[calculators.ACCELERATION_ATTR] == ("torch_aot_inductor",)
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
    calc = factory("cuda", "validated.pt2")
    assert vars(calc)[calculators.ACCELERATION_ATTR] == ("torch_aot_inductor",)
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
    fake_deepmd.env.DEVICE = FakeDevice(imported)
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


@pytest.fixture
def strict_deepmd(
    fake_deepmd: SimpleNamespace, monkeypatch: pytest.MonkeyPatch
) -> SimpleNamespace:
    """Track the current GPU during DP construction and every precision write."""
    monkeypatch.delenv("DP_TF32_INFER", raising=False)
    cuda = fake_deepmd.cuda
    cuda.current = 2

    @contextmanager
    def select_device(index: int) -> Generator[None]:
        previous = cuda.current
        cuda.current = index
        try:
            yield
        finally:
            cuda.current = previous

    cuda.device = Mock(side_effect=select_device)
    writes: list[tuple[str, object]] = []

    class Backend(SimpleNamespace):
        @override
        def __setattr__(self, key: str, value: object) -> None:
            writes.append((f"{self.name}.{key}", value))
            super().__setattr__(key, value)

    matmul = Backend(name="matmul", fp32_precision="tf32", allow_tf32=True)
    cudnn = Backend(name="cudnn", fp32_precision="tf32", allow_tf32=True)
    fake_deepmd.torch.backends = SimpleNamespace(
        cuda=SimpleNamespace(matmul=matmul), cudnn=cudnn
    )
    fake_deepmd.torch.set_float32_matmul_precision = lambda value: writes.append(
        ("set_float32_matmul_precision", value)
    )
    fake_deepmd.writes = writes
    return fake_deepmd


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
    ids=["dpa45", "dpa40_strict"],
)
def test_deepmd_strict_fp32_export_and_guards(
    strict_deepmd: SimpleNamespace,
    monkeypatch: pytest.MonkeyPatch,
    case: tuple[Callable[..., object], list[str], str, tuple[str, str], dict[str, str]],
) -> None:
    """Strict-FP32 factories disable TF32/AMP, enforce env guards, and cache `.pt2`."""
    factory, cmd_prefix, suffix, lvls, dp_kwargs = case
    dp = strict_deepmd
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
            factory("cuda", dp.checkpoint)
        monkeypatch.delenv(env_key, raising=False)
    with pytest.raises(ValueError, match="initialized on cuda:0, but cuda:1"):
        factory("cuda:1", "wrong-rank.pt2")
    dp.exporter.assert_not_called()
    dp.calc_cls.assert_not_called()
    dp.cuda.device.assert_not_called()
    assert dp.writes == []
    assert os.environ.keys().isdisjoint(expected_env)

    first_calc = Mock()
    first_calc.dp.deep_eval._device = FakeDevice("cuda:0")
    second_calc = Mock()
    second_calc.dp.deep_eval._device = FakeDevice("cuda:0")
    dp.calc_cls.side_effect = [first_calc, second_calc]
    calc = factory("cuda", dp.checkpoint)
    assert calc is first_calc
    assert vars(calc)[calculators.ACCELERATION_ATTR] == ("torch_aot_inductor",)
    assert os.environ.keys().isdisjoint(expected_env)
    dp.cuda.get_device_name.assert_called_once_with(0)
    dp.cuda.device.assert_called_once_with(0)
    assert dp.cuda.current == 2
    assert dp.writes == [
        ("set_float32_matmul_precision", "highest"),
        ("cudnn.allow_tf32", False),
        ("matmul.fp32_precision", "ieee"),
        ("cudnn.fp32_precision", "ieee"),
    ]
    (command, frozen), kwargs = dp.exporter.call_args
    assert command == [*cmd_prefix, "-c", dp.checkpoint, "-o", "{output}"]
    host = f"{sys.platform}-{platform.machine()}"
    assert frozen.endswith(suffix.format(host=host))
    assert kwargs["env_overrides"] == expected_env
    dp.calc_cls.assert_called_once_with(frozen, **dp_kwargs)

    dp.exporter.reset_mock()
    calc = factory("cuda", "validated.pt2")
    assert calc is second_calc
    assert vars(calc)[calculators.ACCELERATION_ATTR] == ("torch_aot_inductor",)
    assert os.environ.keys().isdisjoint(expected_env)
    dp.exporter.assert_not_called()
    dp.calc_cls.assert_called_with("validated.pt2", **dp_kwargs)


@pytest.mark.parametrize(
    "factory",
    [calculators._DPA45_GRAPH, calculators._DPA40_STRICT_GRAPH],
    ids=["dpa45", "dpa40_strict"],
)
@pytest.mark.parametrize(
    ("requested", "actual"), [("cuda", "cpu"), ("cuda:0", "cuda:1")]
)
def test_deepmd_strict_fp32_rejects_wrong_device(
    strict_deepmd: SimpleNamespace,
    factory: Callable[..., object],
    requested: str,
    actual: str,
) -> None:
    """Reject a CPU archive or another GPU without leaking DP or changing precision."""
    dp = strict_deepmd
    loaded = dp.calc_cls.return_value.dp
    loaded.deep_eval._device = FakeDevice(actual)
    with pytest.raises(
        ValueError, match=f"loaded on {actual}, but {requested} was requested"
    ):
        factory(requested, "wrong.pt2")
    loaded.close.assert_called_once_with()
    dp.exporter.assert_not_called()
    assert dp.cuda.current == 2
    assert dp.writes == []


def test_deepmd_strict_fp32_cleanup_error(strict_deepmd: SimpleNamespace) -> None:
    """Keep the device mismatch visible even if closing the evaluator fails."""
    dp = strict_deepmd
    loaded = dp.calc_cls.return_value.dp
    loaded.deep_eval._device = FakeDevice("cuda:1")
    failure = RuntimeError("close failed")
    loaded.close.side_effect = failure
    with pytest.raises(ValueError, match="loaded on cuda:1, but cuda:0") as exc:
        calculators._DPA45_GRAPH("cuda:0", "wrong.pt2")
    assert exc.value.__cause__ is failure
    assert dp.cuda.current == 2
    assert dp.writes == []


@pytest.mark.parametrize(("requested", "index"), [("cuda", 0), ("cuda:1", 1)])
def test_deepmd_strict_fp32_cuda_context(
    strict_deepmd: SimpleNamespace, requested: str, index: int
) -> None:
    """Load on the requested GPU and restore the previous GPU even if DP raises."""
    dp = strict_deepmd
    dp.env.DEVICE = FakeDevice(f"cuda:{index}")
    calc = dp.calc_cls.return_value
    calc.dp.deep_eval._device = dp.env.DEVICE

    def load(checkpoint: str, **_kwargs: object) -> Mock:
        assert dp.cuda.current == index
        assert dp.writes == []
        if checkpoint == "broken.pt2":
            raise RuntimeError("load failed")
        return calc

    dp.calc_cls.side_effect = load
    with pytest.raises(RuntimeError, match="load failed"):
        calculators._DPA45_GRAPH(requested, "broken.pt2")
    dp.cuda.device.assert_called_once_with(index)
    assert dp.cuda.current == 2
    assert dp.writes == []

    dp.cuda.device.reset_mock()
    assert calculators._DPA45_GRAPH(requested, "valid.pt2") is calc
    dp.cuda.device.assert_called_once_with(index)
    assert dp.cuda.current == 2
    calc.dp.close.assert_not_called()


def test_deepmd_strict_fp32_cpu_legacy_precision(
    strict_deepmd: SimpleNamespace, monkeypatch: pytest.MonkeyPatch
) -> None:
    """CPU export and load require no CUDA context, including on older torch."""
    dp = strict_deepmd
    dp.env.DEVICE = FakeDevice("cpu")
    dp.calc_cls.return_value.dp.deep_eval._device = dp.env.DEVICE
    del dp.torch.backends.cuda.matmul.fp32_precision
    del dp.torch.backends.cudnn.fp32_precision
    monkeypatch.setenv("TORCH_ALLOW_TF32_CUBLAS_OVERRIDE", "1")
    calculators._DPA45_GRAPH("cpu", dp.checkpoint)
    dp.cuda.device.assert_not_called()
    dp.cuda.get_device_name.assert_not_called()
    assert dp.exporter.call_args.kwargs["env_overrides"]["DEVICE"] == "cpu"
    assert os.environ["TORCH_ALLOW_TF32_CUBLAS_OVERRIDE"] == "1"
    assert dp.writes == [
        ("set_float32_matmul_precision", "highest"),
        ("cudnn.allow_tf32", False),
        ("matmul.allow_tf32", False),
    ]
