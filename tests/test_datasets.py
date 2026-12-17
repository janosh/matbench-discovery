"""Tests for dataset file readers."""

import io
import zipfile
from pathlib import Path

import ase.io
import numpy as np
import pytest
from ase import Atoms

from matbench_discovery.datasets import (
    ase_atoms_from_zip,
    iter_wbm_extxyz,
    repack_wbm_atoms,
)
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


@pytest.fixture
def dummy_atoms_zip(tmp_path: Path) -> Path:
    """One extXYZ per material, as in the original WBM archives."""
    path = tmp_path / "test_structures.zip"
    with zipfile.ZipFile(path, "w") as archive:
        for atoms in dummy_atoms:
            buffer = io.StringIO()
            ase.io.write(buffer, atoms, format="extxyz")
            archive.writestr(f"{atoms.info[Key.mat_id]}.extxyz", buffer.getvalue())
    return path


def test_atoms_zip_round_trip(dummy_atoms_zip: Path) -> None:
    """Zipped extXYZ structures round-trip Atoms.info; non-extxyz members skipped."""
    with zipfile.ZipFile(dummy_atoms_zip, mode="a") as zip_file:
        zip_file.writestr("readme.txt", "not a structure")
    read_atoms = ase_atoms_from_zip(str(dummy_atoms_zip))
    assert len(read_atoms) == len(dummy_atoms)

    for original, read in zip(dummy_atoms, read_atoms, strict=True):
        assert original.get_chemical_formula() == read.get_chemical_formula()
        np.testing.assert_array_equal(original.get_positions(), read.get_positions())
        np.testing.assert_array_equal(original.get_cell(), read.get_cell())
        np.testing.assert_array_equal(original.pbc, read.pbc)
        np.testing.assert_equal(original.info, read.info)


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
        (0, []),
        (1, ["H2"]),
        (2, ["H2", "N2"]),
        (-2, ["H2", "N2", "O2"]),
        (None, ["H2", "N2", "O2", "F2", "Cl2"]),
        (10, ["H2", "N2", "O2", "F2", "Cl2"]),
        (slice(1, 3), ["N2", "O2"]),
        (slice(3, None), ["F2", "Cl2"]),
        (slice(-4, -1), ["N2", "O2", "F2"]),
        (slice(-8, -1, 2), ["H2", "O2"]),
        (slice(-1, None, -2), ["Cl2", "O2", "H2"]),
        (slice(0, None, 2), ["H2", "O2", "Cl2"]),
        (slice(None, None, -1), ["Cl2", "F2", "O2", "N2", "H2"]),
        (slice(5, 5), []),
        (slice(10, 20), []),
    ],
)
def test_ase_atoms_from_zip_with_limit(
    tmp_path: Path, limit: int | slice | None, expected_formulas: list[str]
) -> None:
    """Limits slice frames across members, ignoring non-structure files."""
    zip_path = tmp_path / "limit_test_structures.zip"
    with zipfile.ZipFile(zip_path, "w") as archive:
        archive.writestr("readme.txt", "not a structure")
        for idx, group in enumerate([["H2", "N2"], ["O2", "F2", "Cl2"]]):
            buffer = io.StringIO()
            ase.io.write(buffer, [Atoms(formula) for formula in group], format="extxyz")
            archive.writestr(f"group-{idx}.extxyz", buffer.getvalue())
    read_atoms = ase_atoms_from_zip(str(zip_path), limit=limit)
    assert [atoms.get_chemical_formula() for atoms in read_atoms] == expected_formulas


def test_ase_atoms_from_zip_stops_at_limit(dummy_atoms_zip: Path) -> None:
    """A short debug run does not read later ZIP members."""
    with zipfile.ZipFile(dummy_atoms_zip, mode="a") as archive:
        archive.writestr("unread.extxyz", "malformed")
        archive.writestr("tail.extxyz", archive.read("structure2.extxyz"))
    assert len(ase_atoms_from_zip(str(dummy_atoms_zip), limit=2)) == 2
    [last] = ase_atoms_from_zip(str(dummy_atoms_zip), limit=slice(-1, None))
    assert last.info[Key.mat_id] == "structure2"


def test_repack_wbm_atoms(tmp_path: Path) -> None:
    """Group 512 ordered frames verbatim, keeping the partial final member."""
    source, dest = tmp_path / "source.zip", tmp_path / "grouped.zip"
    frames = {
        f"wbm-1-{idx}": (
            f"1\nProperties=species:S:1:pos:R:3 material_id=wbm-1-{idx} "
            f'energy=-{idx}e-8 label="unusual spacing"\nH    -0.0 0 {idx}.0100\n'
        ).encode()
        for idx in range(1, 514)
    }
    with zipfile.ZipFile(source, mode="w") as archive:
        for material_id, frame in frames.items():
            archive.writestr(f"{material_id}.extxyz", frame)
    repack_wbm_atoms(str(source), str(dest))
    with zipfile.ZipFile(dest) as archive:
        assert archive.namelist() == ["wbm-1-1--wbm-1-512.extxyz", "wbm-1-513.extxyz"]
        assert archive.read(archive.namelist()[0]) == b"".join(
            list(frames.values())[:-1]
        )
    assert list(iter_wbm_extxyz(str(dest))) == list(frames.items())
    last_two = ase_atoms_from_zip(str(dest), limit=slice(511, 513))
    assert [atoms.info[Key.mat_id] for atoms in last_two] == ["wbm-1-512", "wbm-1-513"]
    assert [atoms.positions[0, 2] for atoms in last_two] == [512.01, 513.01]


@pytest.mark.parametrize(
    ("name", "data", "error"),
    [
        ("extra.txt", b"unexpected data\n", "Invalid WBM extXYZ"),
        ("wrong.extxyz", b"1\nmaterial_id=wbm-1-1\nH 0 0 0\n", "mismatch"),
        ("one.extxyz", b"1\nmaterial_id=one\nH 0 0 0", "Invalid WBM extXYZ"),
        ("one.extxyz", b"1\nmaterial_id=one\n", "Invalid frame length"),
        ("one.extxyz", b"1\nmaterial_id=one\nH 0 0 0\n" * 2, "Duplicate"),
        ("one.extxyz", b"1\nno id\nH 0 0 0\n", "Expected one material_id"),
    ],
)
def test_repack_wbm_atoms_rejects_bad_frames(
    tmp_path: Path, name: str, data: bytes, error: str
) -> None:
    """Refuse ambiguous or incomplete input without touching the old destination."""
    source, dest = tmp_path / "source.zip", tmp_path / "grouped.zip"
    with zipfile.ZipFile(source, mode="w") as archive:
        archive.writestr(name, data)
    dest.write_bytes(b"existing")
    with pytest.raises(ValueError, match=error):
        repack_wbm_atoms(str(source), str(dest))
    assert dest.read_bytes() == b"existing"


def test_repack_wbm_atoms_verifies_disk_bytes(
    dummy_atoms_zip: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reject valid ZIPs that changed an extXYZ byte before publication."""
    original_write = zipfile.ZipFile.writestr

    def corrupt(
        archive: zipfile.ZipFile, member: zipfile.ZipInfo, data: bytes, **kwargs: int
    ) -> None:
        original_write(archive, member, data.replace(b"1.23", b"1.24"), **kwargs)

    monkeypatch.setattr(zipfile.ZipFile, "writestr", corrupt)
    dest = tmp_path / "grouped.zip"
    with pytest.raises(ValueError, match="frame differs for structure1"):
        repack_wbm_atoms(str(dummy_atoms_zip), str(dest))
    assert not dest.is_file()
