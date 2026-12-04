"""Tests for dataset file readers."""

import io
import zipfile
from pathlib import Path

import ase.io
import numpy as np
import pytest
from ase import Atoms

from matbench_discovery.datasets import ase_atoms_from_zip
from matbench_discovery.enums import Key

atoms1 = Atoms("H2O", positions=[[0, 0, 0], [0, 0, 1], [0, 1, 0]], cell=[5, 5, 5])
atoms1.info[Key.mat_id] = "structure1"
atoms1.info["formation_energy"] = 1.23
atoms1.info["forces"] = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
atoms1.info["dict_data"] = {"a": 1, "b": 2}
atoms1.info["list_data"] = [1, 2, 3]

atoms2 = Atoms("CO2", positions=[[0, 0, 0], [0, 0, 1], [0, 0, -1]], cell=[6, 6, 6])
atoms2.info[Key.mat_id] = "structure2"
atoms2.info["bandgap"] = 2.34
atoms2.info["magmoms"] = np.array([0.1, -0.1, 0.1])

dummy_atoms = [atoms1, atoms2]


def write_atoms_zip(atoms_list: list[Atoms], zip_path: Path) -> None:
    """Write each Atoms object to its own extXYZ member named after its material ID."""
    with zipfile.ZipFile(zip_path, mode="w") as zip_file:
        for atoms in atoms_list:
            buffer = io.StringIO()
            ase.io.write(buffer, atoms, format="extxyz", write_info=True)
            zip_file.writestr(f"{atoms.info[Key.mat_id]}.extxyz", buffer.getvalue())


@pytest.fixture
def dummy_atoms_zip(tmp_path: Path) -> Path:
    """ZIP containing the module-level dummy_atoms structures."""
    zip_path = tmp_path / "test_structures.zip"
    write_atoms_zip(dummy_atoms, zip_path)
    return zip_path


def test_atoms_zip_round_trip(dummy_atoms_zip: Path) -> None:
    """Zipped extXYZ structures round-trip Atoms.info; non-extxyz members skipped."""
    with zipfile.ZipFile(dummy_atoms_zip, mode="a") as zip_file:
        zip_file.writestr("readme.txt", "not a structure")
    read_atoms = ase_atoms_from_zip(str(dummy_atoms_zip))
    assert len(read_atoms) == len(dummy_atoms)

    for original, read in zip(dummy_atoms, read_atoms, strict=True):
        assert original.get_chemical_formula() == read.get_chemical_formula()
        assert np.allclose(original.get_positions(), read.get_positions())
        assert np.allclose(original.get_cell(), read.get_cell())
        assert np.all(original.pbc == read.pbc)
        assert set(original.info) == set(read.info)
        for key, value in original.info.items():
            read_val = read.info[key]
            if isinstance(value, np.ndarray) or isinstance(read_val, np.ndarray):
                assert np.allclose(value, read_val), f"Mismatch in {key}"
            else:
                assert value == read_val, f"Mismatch in {key}"


def test_ase_atoms_from_zip_bad_inputs(tmp_path: Path) -> None:
    """Empty zips return []; corrupt zips raise BadZipFile."""
    empty_zip = tmp_path / "empty.zip"
    with zipfile.ZipFile(empty_zip, mode="w"):
        pass
    assert ase_atoms_from_zip(str(empty_zip)) == []

    invalid_zip = tmp_path / "invalid.zip"
    invalid_zip.write_text("This is not a zip file")
    with pytest.raises(zipfile.BadZipFile):
        ase_atoms_from_zip(str(invalid_zip))


@pytest.mark.parametrize(
    ("limit", "expected_formulas"),
    [
        (1, ["H2"]),
        (2, ["H2", "N2"]),
        (None, ["H2", "N2", "O2", "F2", "Cl2"]),
        (10, ["H2", "N2", "O2", "F2", "Cl2"]),
        (slice(1, 3), ["N2", "O2"]),
        (slice(3, None), ["F2", "Cl2"]),
        (slice(0, None, 2), ["H2", "O2", "Cl2"]),
        (slice(None, None, -1), ["Cl2", "F2", "O2", "N2", "H2"]),
        (slice(5, 5), []),
        (slice(10, 20), []),
    ],
)
def test_ase_atoms_from_zip_with_limit(
    tmp_path: Path, limit: int | slice | None, expected_formulas: list[str]
) -> None:
    """Integer and slice limits select zip members by archive order."""
    bond_lengths = {"H2": 1.0, "N2": 1.1, "O2": 1.2, "F2": 1.4, "Cl2": 2.0}
    more_atoms = []
    for idx, (formula, bond_length) in enumerate(bond_lengths.items()):
        atoms = Atoms(formula, positions=[[0, 0, 0], [0, 0, bond_length]], cell=[5] * 3)
        atoms.info[Key.mat_id] = f"limit_test_{idx}"
        more_atoms.append(atoms)

    zip_path = tmp_path / "limit_test_structures.zip"
    write_atoms_zip(more_atoms, zip_path)
    read_atoms = ase_atoms_from_zip(str(zip_path), limit=limit)
    assert [atoms.get_chemical_formula() for atoms in read_atoms] == expected_formulas
