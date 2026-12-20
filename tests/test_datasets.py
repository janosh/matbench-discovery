"""Tests for dataset file readers."""

import hashlib
import io
import zipfile
import zlib
from pathlib import Path

import ase.io
import numpy as np
import pytest
from ase import Atoms

from matbench_discovery.datasets import ase_atoms_from_zip, iter_wbm_extxyz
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


def test_atoms_zip_round_trip(tmp_path: Path) -> None:
    """Round-trip original WBM members and stop reading at either end of a slice."""
    path = f"{tmp_path}/structures.zip"
    with zipfile.ZipFile(path, "w") as archive:
        for atoms in dummy_atoms:
            buffer = io.StringIO()
            ase.io.write(buffer, atoms, format="extxyz")
            archive.writestr(f"{atoms.info[Key.mat_id]}.extxyz", buffer.getvalue())
        archive.writestr("readme.txt", "not a structure")
    read_atoms = ase_atoms_from_zip(path)
    assert len(read_atoms) == len(dummy_atoms)

    for original, read in zip(dummy_atoms, read_atoms, strict=True):
        assert original.get_chemical_formula() == read.get_chemical_formula()
        np.testing.assert_array_equal(original.get_positions(), read.get_positions())
        np.testing.assert_array_equal(original.get_cell(), read.get_cell())
        np.testing.assert_array_equal(original.pbc, read.pbc)
        np.testing.assert_equal(original.info, read.info)

    # Neither a short prefix nor a short tail should open the broken member.
    with zipfile.ZipFile(path, "a") as archive:
        archive.writestr("unread.extxyz", "malformed")
        archive.writestr("tail.extxyz", archive.read("structure2.extxyz"))
    assert len(ase_atoms_from_zip(path, limit=2)) == 2
    [last] = ase_atoms_from_zip(path, limit=slice(-1, None))
    assert last.info[Key.mat_id] == "structure2"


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
    "limit",
    [
        0,
        1,
        2,
        -2,
        None,
        10,
        slice(1, 3),
        slice(3, None),
        slice(-4, -1),
        slice(-8, -1, 2),
        slice(-1, None, -2),
        slice(0, None, 2),
        slice(None, None, -1),
        slice(5, 5),
        slice(10, 20),
    ],
    ids=str,
)
def test_ase_atoms_from_zip_with_limit(
    tmp_path: Path, limit: int | slice | None
) -> None:
    """Limits slice frames across members, ignoring non-structure files."""
    formulas = ["H2", "N2", "O2", "F2", "Cl2"]
    path = f"{tmp_path}/grouped.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("readme.txt", "not a structure")
        archive.writestr("__MACOSX/mp/._first.extxyz", b"\x00\xaf")
        for idx, group in enumerate((formulas[:2], formulas[2:])):
            buffer = io.StringIO()
            ase.io.write(buffer, [Atoms(formula) for formula in group], format="extxyz")
            archive.writestr(f"group-{idx}.extxyz", buffer.getvalue())
        archive.writestr("__MACOSX/mp/._last.extxyz", b"\x00\xaf")
    expected = formulas[limit] if isinstance(limit, slice) else formulas[:limit]
    read_atoms = ase_atoms_from_zip(path, limit=limit)
    assert [atoms.get_chemical_formula() for atoms in read_atoms] == expected


def test_grouped_wbm_frames(tmp_path: Path) -> None:
    """Preserve raw bytes and slice across a grouped member and a partial tail."""
    from scripts.site_payloads.relaxations import wbm_blocks

    dest = tmp_path / "grouped.zip"
    frames = {
        f"wbm-1-{idx}": (
            f"1\nProperties=species:S:1:pos:R:3 material_id=wbm-1-{idx} "
            f'energy=-{idx}e-8 label="unusual spacing"\nH    -0.0 0 {idx}.0100\n'
        ).encode()
        for idx in range(1, 4)
    }
    with zipfile.ZipFile(dest, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(
            "wbm-1-1--wbm-1-2.extxyz", frames["wbm-1-1"] + frames["wbm-1-2"]
        )
        padded = zipfile.ZipInfo("wbm-1-3.extxyz")
        padded.compress_type = zipfile.ZIP_DEFLATED
        padded.extra = b"\xfe\xca\x04\x00pads"  # local headers can vary in length
        archive.writestr(padded, frames["wbm-1-3"])
    # each byte range is exactly one member's raw DEFLATE stream
    blocks, raw = wbm_blocks(str(dest)), dest.read_bytes()
    assert [row[0] for row in blocks] == ["wbm-1-1", "wbm-1-3"]
    streams = [raw[start:stop] for _, start, stop, _ in blocks]
    assert [zlib.decompress(stream, wbits=-15) for stream in streams] == [
        frames["wbm-1-1"] + frames["wbm-1-2"],
        frames["wbm-1-3"],
    ]
    assert [row[3] for row in blocks] == [
        hashlib.sha256(stream).hexdigest() for stream in streams
    ]
    assert list(iter_wbm_extxyz(str(dest))) == list(frames.items())
    tail = ase_atoms_from_zip(str(dest), limit=slice(1, 3))
    assert [atoms.info[Key.mat_id] for atoms in tail] == ["wbm-1-2", "wbm-1-3"]
    assert [atoms.positions[0, 2] for atoms in tail] == [2.01, 3.01]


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
def test_iter_wbm_extxyz_rejects_bad_frames(
    tmp_path: Path, name: str, data: bytes, error: str
) -> None:
    """Reject ambiguous IDs and malformed frame boundaries."""
    source = tmp_path / "source.zip"
    with zipfile.ZipFile(source, mode="w") as archive:
        archive.writestr(name, data)
    with pytest.raises(ValueError, match=error):
        list(iter_wbm_extxyz(str(source)))
