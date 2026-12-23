"""Tests of model-specific kappa adapters and the shared relaxation."""

from __future__ import annotations

import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace
from typing import TYPE_CHECKING, Any
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.emt import EMT
from phonopy.structure.atoms import PhonopyAtoms

from matbench_discovery.enums import Model
from matbench_discovery.phonons import relax
from matbench_discovery.phonons.adapters import get_phonon_adapter
from matbench_discovery.phonons.pipeline import PhononSettings
from matbench_discovery.phonons.relax import RelaxationResult, relax_structure

if TYPE_CHECKING:
    from matbench_discovery.calculators import CalcModel
    from matbench_discovery.phonons.pipeline import RelaxationMode


def displaced_h2(position_value: float) -> PhonopyAtoms:
    """Two-atom displaced supercell with every position coordinate = position_value."""
    return PhonopyAtoms(
        symbols=["H", "H"], cell=np.eye(3), positions=np.full((2, 3), position_value)
    )


class TensorStub(np.ndarray):
    """NumPy stand-in for EquFlash's torch-geometric Batch and torch tensor APIs."""

    @classmethod
    def from_data_list(cls, graphs: list[np.ndarray]) -> TensorStub:
        """Concatenate one chunk of graph stand-ins into a batch."""
        return np.concatenate(graphs).view(cls)

    def to(self, device: str) -> TensorStub:
        """Require the trainer's device."""
        assert device == "test-device"
        return self

    def detach(self) -> TensorStub:
        """Return this test tensor."""
        return self

    def cpu(self) -> TensorStub:
        """Return this already-CPU test tensor."""
        return self

    def numpy(self) -> np.ndarray:
        """Return the underlying NumPy array."""
        return np.asarray(self)


@pytest.mark.parametrize(
    ("mode", "enforce_relax_symm", "expected_masks"),
    [
        ("single-stage", True, [relax.NO_TILT_MASK]),
        # unconstrained relaxations keep all cell degrees of freedom
        ("single-stage", False, [None]),
        ("two-stage", True, [relax.NO_TILT_MASK] * 2),
        ("two-stage", False, [relax.NO_TILT_MASK] * 2),
    ],
)
def test_relax_stages(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    mode: RelaxationMode,
    enforce_relax_symm: bool,
    expected_masks: list[list[bool] | None],
) -> None:
    """Cell tilts are masked under symmetry constraints and in both stages of two-stage
    runs, which keep the stage-1 cell if stage 2 loses the enforced symmetry.
    """
    from ase.filters import FrechetCellFilter

    masks: list[list[bool] | None] = []

    def cell_filter(atoms: Atoms, mask: list[bool] | None) -> FrechetCellFilter:
        """Record the mask of a real cell filter."""
        masks.append(mask)
        return FrechetCellFilter(atoms, mask=mask)

    monkeypatch.setattr(relax, "resolve_cell_filter", lambda _name: cell_filter)
    fix_symmetry = Mock(wraps=relax.FixSymmetry)
    monkeypatch.setattr(relax, "FixSymmetry", fix_symmetry)
    constrained: list[bool] = []  # whether each stage starts under constraints
    real_run_optimizer = relax.run_optimizer

    def run_optimizer(
        atoms: Atoms, settings: PhononSettings, *, no_tilt: bool, log_file: str
    ) -> int:
        """Record the constraints of a real optimizer run."""
        constrained.append(bool(atoms.constraints))
        return real_run_optimizer(atoms, settings, no_tilt=no_tilt, log_file=log_file)

    monkeypatch.setattr(relax, "run_optimizer", run_optimizer)
    # before relaxation, after stage 1, after stage 2
    monkeypatch.setattr(relax, "space_group_number", Mock(side_effect=[225, 225, 221]))
    # converges after 16 steps, so stage 1 hits the limit and stage 2 doesn't
    settings = PhononSettings(
        relaxation_mode=mode,
        enforce_relax_symm=enforce_relax_symm,
        max_steps=15,
        max_force=1e-2,
        relax_symprec=0.02,
    )
    atoms = bulk("Cu", "fcc", a=3.7, cubic=True)
    result = relax_structure(atoms, EMT(), settings, log_file=f"{tmp_path}/logs/x.log")
    assert masks == expected_masks
    two_stage = mode == "two-stage"
    assert constrained == [enforce_relax_symm, *([False] if two_stage else [])]
    assert [call.kwargs for call in fix_symmetry.call_args_list] == (
        [{"symprec": 0.02}] if enforce_relax_symm else []
    )
    assert result.redirected_to_symmetry is (two_stage and enforce_relax_symm)
    assert (result.atoms is atoms) is not result.redirected_to_symmetry
    broken = two_stage and not enforce_relax_symm
    assert result.final_spg_num == (221 if broken else 225)
    assert result.reached_max_steps
    assert 15 < result.n_steps < 30 if two_stage else result.n_steps == 15
    logs = ["x-stage1.log", "x-stage2.log"] if two_stage else ["x.log"]
    assert sorted(path.name for path in (tmp_path / "logs").iterdir()) == logs


@pytest.mark.parametrize("enforce_relax_symm", [True, False])
def test_relax_with_emt(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, enforce_relax_symm: bool
) -> None:
    """Strained Cu relaxes under EMT keeping Fm-3m; relaxation_mode none is a no-op."""
    atoms = bulk("Cu", "fcc", a=3.61 * 1.02, cubic=True)
    if not enforce_relax_symm:
        atoms.rattle(stdev=0.01, seed=0)
    settings = PhononSettings(
        enforce_relax_symm=enforce_relax_symm, max_force=1e-3, max_steps=300
    )
    monkeypatch.chdir(tmp_path)
    result = relax_structure(atoms, EMT(), settings, log_file="bare.log")
    assert (tmp_path / "bare.log").is_file()
    if enforce_relax_symm:
        assert (result.initial_spg_num, result.final_spg_num) == (225, 225)
    assert 0 < result.n_steps < 300
    assert not result.reached_max_steps
    assert result.max_stress is not None
    assert np.abs(result.max_stress).max() < 1e-3
    assert len(result.atoms) == 4
    assert result.atoms.calc is None
    assert not result.atoms.constraints

    # compressive stress reports its magnitude, not a signed max of ~0
    atoms.calc = Mock(get_stress=lambda _atoms: np.array([-3, -2, -1, 0, -4, 0]))
    np.testing.assert_array_equal(relax.max_abs_stress(atoms), [3, 4])

    skipped = relax_structure(atoms, EMT(), PhononSettings(relaxation_mode="none"))
    spg_num = skipped.initial_spg_num
    assert skipped == RelaxationResult(
        atoms, spg_num, spg_num, None, reached_max_steps=False, n_steps=0
    )


@pytest.mark.parametrize(
    ("model", "name"),
    [
        ("emt", "standard"),
        ("mace_mp_0", "standard"),
        ("atomicflow", "atomicflow"),
        ("pet_oam_xl_1_0_0", "pet"),
        ("equflash_29m_oam", "equflash"),
        ("eqv2_s_dens_mp", "fairchem"),
        ("esen_30m_oam", "fairchem"),
        ("equiformer_v3_mp", "fairchem"),
    ],
)
def test_adapters_prepare_calculators(
    monkeypatch: pytest.MonkeyPatch, model: CalcModel, name: str
) -> None:
    """Families map to their manifest names. PET calculators get symmetrized, fairchem
    ones lose their training-only force scaler and the rest stay as they are.
    """
    symmetrizer = Mock()
    metatomic = ModuleType("metatomic_ase")
    metatomic.__dict__["SymmetrizedCalculator"] = symmetrizer
    monkeypatch.setitem(sys.modules, "metatomic_ase", metatomic)
    scaler = object()
    calculator: Any = SimpleNamespace(trainer=SimpleNamespace(scaler=scaler))
    adapter = get_phonon_adapter(model)
    assert adapter.name == name
    prepared = adapter.prepare_calculator(calculator, PhononSettings(batch_size=4))
    assert calculator.trainer.scaler is (None if name == "fairchem" else scaler)
    if name == "pet":
        assert prepared is symmetrizer.return_value
        symmetrizer.assert_called_once_with(
            calculator, batch_size=4, include_inversion=False
        )
    else:
        assert prepared is calculator


@pytest.mark.parametrize(
    ("settings", "batch_sizes"),
    [
        (PhononSettings(batch_size=2), [2, 1]),
        (PhononSettings(max_atoms_per_batch=5), [2, 1]),
        (PhononSettings(max_atoms_per_batch=1), [1, 1, 1]),
    ],
    ids=["batch_size", "max_atoms_per_batch", "cell_above_max_atoms"],
)
def test_equflash_fc3_batches_graphs(
    monkeypatch: pytest.MonkeyPatch, settings: PhononSettings, batch_sizes: list[int]
) -> None:
    """EquFlash converts at most one prediction batch and zero-fills null cells."""

    def graph_converter(*, r_edges: bool) -> SimpleNamespace:
        """Represent each graph by its source atom positions."""
        assert r_edges is False
        return SimpleNamespace(convert=lambda atoms: atoms.positions.copy())

    for module_name, attributes in {
        "fairchem": {},
        "fairchem.core": {},
        "fairchem.core.preprocessing": {"AtomsToGraphs": graph_converter},
        "torch_geometric": {},
        "torch_geometric.data": {"Batch": TensorStub},
    }.items():
        module = ModuleType(module_name)
        module.__dict__.update(attributes)
        monkeypatch.setitem(sys.modules, module_name, module)

    predict = Mock(side_effect=lambda graph_batch, **_kwargs: {"forces": graph_batch})
    trainer = SimpleNamespace(device="test-device", predict=predict)
    phono3py: Any = SimpleNamespace(
        supercell=Atoms("HH"),
        supercells_with_displacements=[
            displaced_h2(1),
            None,
            displaced_h2(3),
            displaced_h2(4),
            displaced_h2(5),
        ],
    )
    calculator: Any = SimpleNamespace(trainer=trainer)
    adapter = get_phonon_adapter(Model["equflash_29m_oam"])
    force_set = adapter.calc_fc3(phono3py, calculator, settings, 3)

    assert [len(call.args[0]) // 2 for call in predict.call_args_list] == batch_sizes
    assert predict.call_args.kwargs == {"per_image": False, "disable_tqdm": True}
    expected = np.repeat([1.0, 0, 3, 4, 0], 6).reshape(5, 2, 3)
    np.testing.assert_array_equal(force_set, expected)
    assert phono3py.forces is force_set


def test_atomicflow_fc3_batches() -> None:
    """Respect the atom budget, empty displacements and the evaluation limit."""
    pytest.importorskip("torch")
    ph3: Any = SimpleNamespace(
        supercell=Atoms("HH"),
        supercells_with_displacements=[
            displaced_h2(1),
            None,
            displaced_h2(3),
            displaced_h2(4),
            displaced_h2(5),
        ],
    )
    predict = Mock(side_effect=lambda batch: np.stack([a.positions for a in batch]))
    calc: Any = SimpleNamespace(predict_forces_batch=predict)
    adapter = get_phonon_adapter(Model["atomicflow"])
    settings = PhononSettings(max_atoms_per_batch=5)
    settings.validate_for_adapter(adapter.name)
    forces = adapter.calc_fc3(ph3, calc, settings, 3)
    assert [len(call.args[0]) for call in predict.call_args_list] == [2, 1]
    assert ph3.forces is forces
    np.testing.assert_allclose(forces.ravel(), np.repeat([1.0, 0, 3, 4, 0], 6))
