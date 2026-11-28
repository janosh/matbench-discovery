"""Tests for the ILMlip calculator factory: engine/dtype routing, collapse guard."""

import sys
from types import ModuleType
from unittest.mock import Mock

import pytest
from ase.build import bulk
from ase.calculators.emt import EMT

from matbench_discovery import calculators
from matbench_discovery.calculators import CALCULATORS


@pytest.fixture
def ilmlip_stub(monkeypatch: pytest.MonkeyPatch) -> Mock:
    """Replace the ilmlip package by a stub whose load_calculator returns EMT
    tagged with the engine and kernels it would run, like ilmlip's calculators.
    """

    def load(*_args: object, engine: str, kernels: str = "", **_kwargs: object) -> EMT:
        calc = EMT()
        calc.engine = engine  # ty: ignore[missing-attribute]
        calc.kernels = kernels or "cpu"  # ty: ignore[missing-attribute]
        return calc

    module = ModuleType("ilmlip")
    loader = Mock(side_effect=load)
    module.load_calculator = loader  # ty: ignore[missing-attribute]
    monkeypatch.setitem(sys.modules, "ilmlip", module)
    return loader


@pytest.mark.parametrize(
    "model_key", ["ilmlip_s_oam_mpa", "ilmlip_xl_oam_mpa", "ilmlip_xxl_oam_mpa"]
)
def test_ilmlip_specs_download_checkpoints(model_key: str) -> None:
    """All three ILMlip keys load their checkpoint_url through the shared cache."""
    spec = CALCULATORS[model_key]
    assert spec.make_calc is calculators._ilmlip  # noqa: SLF001
    assert spec.auto_checkpoint
    assert spec.checkpoint_ext == ".pt"


def test_ilmlip_engine_and_dtype_routing(ilmlip_stub: Mock) -> None:
    """CPU uses the C++ engine, CUDA the JAX engine with fused cuEquivariance
    kernels (recorded as acceleration), both in the requested dtype.
    """
    calc = calculators._ilmlip("cpu", checkpoint="/ckpt/s.pt", dtype="float32")  # noqa: SLF001
    ilmlip_stub.assert_called_with(
        "/ckpt/s.pt", device="cpu", engine="cpp", dtype="float32"
    )
    assert not hasattr(calc, calculators.ACCELERATION_ATTR)
    for dtype in ("float32", "float64"):
        calc = calculators._ilmlip("cuda", checkpoint="/ckpt/s.pt", dtype=dtype)  # noqa: SLF001
        ilmlip_stub.assert_called_with(
            "/ckpt/s.pt", device="cuda", engine="jax", kernels="fused", dtype=dtype
        )
        assert getattr(calc, calculators.ACCELERATION_ATTR) == ("cuequivariance",)


@pytest.mark.parametrize(
    ("device", "engine", "kernels"),
    [("cpu", "torch", "cpu"), ("cuda", "jax", "xla"), ("cuda", "torch", "cpu")],
)
def test_ilmlip_fallback_raises(
    ilmlip_stub: Mock, device: str, engine: str, kernels: str
) -> None:
    """A silent fallback to another engine or to XLA kernels is an error."""
    calc = EMT()
    calc.engine = engine  # ty: ignore[missing-attribute]
    calc.kernels = kernels  # ty: ignore[missing-attribute]
    ilmlip_stub.side_effect = lambda *_args, **_kwargs: calc
    with pytest.raises(RuntimeError, match=f"fell back to the {engine} engine"):
        calculators._ilmlip(device, checkpoint="/ckpt/s.pt")  # noqa: SLF001


def test_ilmlip_fallback_during_calculation_raises(ilmlip_stub: Mock) -> None:
    """Fused kernels that fail to compile mid-run and switch to XLA (as ilmlip's
    JaxCalculator does) raise and leave no results behind; fused runs are unchanged.
    """

    class SwitchingEMT(EMT):
        switch = False

        def calculate(self, *args: object, **kwargs: object) -> None:
            super().calculate(*args, **kwargs)  # ty: ignore[invalid-argument-type]
            if self.switch:
                self.kernels = "xla"  # ty: ignore[missing-attribute]

    calc = SwitchingEMT()
    calc.engine, calc.kernels = "jax", "fused"  # ty: ignore[missing-attribute]
    ilmlip_stub.side_effect = lambda *_args, **_kwargs: calc
    wrapped = calculators._ilmlip("cuda", checkpoint="/ckpt/s.pt")  # noqa: SLF001

    atoms = bulk("Cu", "fcc", a=3.6)
    atoms.calc = wrapped
    assert atoms.get_potential_energy() == pytest.approx(
        EMT().get_potential_energy(atoms)
    )

    calc.switch = True
    atoms.rattle(seed=0)
    with pytest.raises(
        RuntimeError, match=r"fell back to the jax engine \(kernels xla\)"
    ):
        atoms.get_potential_energy()
    assert wrapped.results == {}


@pytest.mark.usefixtures("ilmlip_stub")
def test_ilmlip_collapse_guard() -> None:
    """A periodic cell below ILMLIP_MIN_VOLUME per atom raises, others compute."""
    calc = calculators._ilmlip("cpu", checkpoint="/ckpt/s.pt")  # noqa: SLF001
    atoms = bulk("Cu", "fcc", a=3.6)
    atoms.calc = calc
    assert atoms.get_potential_energy() == pytest.approx(
        EMT().get_potential_energy(atoms)
    )

    collapsed = bulk("Cu", "fcc", a=1.5)  # 0.84 Å^3 per atom
    collapsed.calc = calc
    with pytest.raises(RuntimeError, match="cell collapsed to"):
        collapsed.get_potential_energy()
