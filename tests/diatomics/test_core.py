"""Tests for diatomic molecule generation and energy/force calculations."""

from typing import override

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import all_changes
from ase.calculators.emt import EMT

from matbench_discovery.diatomics import calc_diatomic_curves, generate_diatomics


def test_generate_diatomics() -> None:
    """Dimers lie along x in a periodic box that keeps their images apart."""
    distances = [1.5, 24.9]
    for atoms, dist in zip(generate_diatomics("Cu", distances), distances, strict=True):
        assert atoms.get_chemical_formula() == "Cu2"
        assert atoms.get_distance(0, 1, vector=True) == pytest.approx([dist, 0, 0])
        assert atoms.get_distance(0, 1, mic=True) == pytest.approx(dist)
        assert all(atoms.pbc)
        assert atoms.cell.lengths().tolist() == [50, 50, 50]
    # a distance no calculator could evaluate must not count as an unsupported element
    with pytest.raises(ValueError, match="must be < BOX_SIZE/2"):
        calc_diatomic_curves(["H"], EMT(), [3, 25])


class CuRangeLimitedEMT(EMT):
    """EMT raising for Cu pairs beyond cu_max_dist, i.e. a mid-curve failure."""

    def __init__(self, cu_max_dist: float) -> None:
        """Store the Cu separation (Å) above which calculations raise."""
        super().__init__()
        self.cu_max_dist = cu_max_dist

    @override
    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: tuple[str, ...] = ("energy",),
        system_changes: list[str] = all_changes,
    ) -> None:
        """Raise RuntimeError for long-range Cu pairs, else defer to EMT."""
        if (
            atoms is not None
            and "Cu" in atoms.get_chemical_symbols()
            and atoms.get_distance(0, 1) > self.cu_max_dist
        ):
            raise RuntimeError(f"synthetic failure beyond {self.cu_max_dist} Å")
        super().calculate(atoms, properties, system_changes)


def test_calc_diatomic_curves_skips_failures() -> None:
    """A failure after the first point empties that element's curve but no other."""
    distances = [1.0, 2.0]
    curves = calc_diatomic_curves(["H", "Cu", "O"], CuRangeLimitedEMT(1.5), distances)
    assert list(curves) == ["H-H", "Cu-Cu", "O-O"]
    assert curves["Cu-Cu"] == {"distances": distances, "energies": [], "forces": []}
    for symbol in ("H", "O"):
        curve = curves[f"{symbol}-{symbol}"]
        dimers = generate_diatomics(symbol, distances)
        assert curve == {
            "distances": distances,
            "energies": [EMT().get_potential_energy(atoms) for atoms in dimers],
            "forces": [EMT().get_forces(atoms).tolist() for atoms in dimers],
        }


def test_calc_diatomic_curves_energy_minimum_and_force_directions() -> None:
    """Interior energy minimum; on-axis forces repel short, attract long, flip there."""
    distances = np.linspace(5, 1.5, 36).tolist()  # Å, spans the equilibrium distance
    results = calc_diatomic_curves(["Cu"], EMT(), distances)

    energies = results["Cu-Cu"]["energies"]
    min_energy_idx = int(np.argmin(energies))
    assert 0 < min_energy_idx < len(energies) - 1

    forces = np.asarray(results["Cu-Cu"]["forces"])
    # long range (first distance): atoms attract (first atom pulled toward +x)
    assert forces[0, 0, 0] > 0
    assert forces[0, 1, 0] < 0
    # short range (last distance): atoms repel
    assert forces[-1, 0, 0] < 0
    assert forces[-1, 1, 0] > 0
    # the attractive -> repulsive flip happens next to the energy minimum
    first_repulsive_idx = int(np.argmax(forces[:, 0, 0] < 0))
    assert abs(first_repulsive_idx - min_energy_idx) <= 1
    np.testing.assert_array_equal(forces[..., 1:], 0)  # no off-axis components
