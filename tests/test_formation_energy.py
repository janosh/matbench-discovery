"""Tests for formation and reference energy calculations."""

from typing import Any

import pytest
from pymatgen.analysis.phase_diagram import PDEntry
from pymatgen.core import Composition
from pymatgen.entries.computed_entries import ComputedEntry, Entry

from matbench_discovery.formation_energy import (
    calc_energy_from_e_refs,
    get_elemental_ref_entries,
)

REF_ENERGIES = {"Fe": -1.0, "O": -2.0}


@pytest.mark.parametrize("entry_cls", [PDEntry, ComputedEntry])
def test_get_elemental_ref_entries(entry_cls: type[Entry]) -> None:
    """Each element maps to its entry of lowest energy per atom."""
    formulas = ("Fe1 O1", "Fe1", "Fe1", "O1", "O3")
    entries = list(
        map(entry_cls, formulas, (-2.5, -1.0, -2.0, -1.0, -2.0), strict=True)
    )
    ref_entries = get_elemental_ref_entries(entries)
    assert ref_entries == {"Fe": entries[2], "O": entries[3]}
    with pytest.raises(ValueError, match=r"Missing terminal entries: \{'O'\}"):
        get_elemental_ref_entries(entries[:3])


@pytest.mark.parametrize(
    ("entry", "total_energy", "expected"),
    [
        ("FeO", -5.0, -1.0),
        ("Fe4O6", -20.0, -0.4),  # energies are per atom, not per formula unit
        ("Fe", -2.0, -1.0),  # single atom
        ("O2", -6.0, -1.0),  # diatomic
        (ComputedEntry(Composition("FeO"), -5.0), None, -1.0),
        ({"composition": {"Fe": 1, "O": 1}, "energy": -5.0}, None, -1.0),
        ("FeO", None, "total_energy is required with a formula, got 'FeO'"),
        ("LiFeO", -5.0, "Missing reference energies for elements: {'Li'}"),
    ],
)
def test_calc_energy_from_e_refs(
    entry: str | Entry | dict[str, Any],
    total_energy: float | None,
    expected: float | str,
) -> None:
    """Energies per atom relative to references of every supported input."""
    if isinstance(expected, str):
        with pytest.raises(ValueError, match=expected):
            calc_energy_from_e_refs(entry, REF_ENERGIES, total_energy)
    else:
        energy = calc_energy_from_e_refs(entry, REF_ENERGIES, total_energy)
        assert energy == pytest.approx(expected, rel=1e-12)
