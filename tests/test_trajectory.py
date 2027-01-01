"""Tests for the dense-array Trajectory container and its HDF5 / ASE interop."""

import dataclasses
from pathlib import Path
from typing import Any
from unittest.mock import Mock

import ase.io
import h5py
import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator
from ase.calculators.singlepoint import SinglePointCalculator

from matbench_discovery.trajectory import (
    RAW_TRAJECTORY_SCHEMA,
    TRAJECTORY_SCHEMA_VERSION,
    Trajectory,
)

rng = np.random.default_rng(seed=0)
RESULTS = ("energy", "forces", "stress")


def make_traj(
    n_frames: int = 6, n_atoms: int = 4, *, results: bool = True
) -> Trajectory:
    """Synthetic Trajectory with optional energy/forces/stress."""
    fields: dict[str, np.ndarray] = {
        "atomic_numbers": np.array([29] * n_atoms),
        "positions": rng.random((n_frames, n_atoms, 3)),
        "cell": np.broadcast_to(np.eye(3) * 5, (n_frames, 3, 3)).copy(),
        "pbc": np.array([True, True, True]),
    }
    if results:
        fields |= {
            "energy": rng.random(n_frames),
            "forces": rng.random((n_frames, n_atoms, 3)),
            "stress": rng.random((n_frames, 6)),
        }
    return Trajectory(**fields)


def make_atoms(
    symbols: str = "Cu2",
    *,
    pbc: bool = True,
    energy: float | None = None,
) -> Atoms:
    """Atoms at the origin in a 4 A cubic cell with optional energy."""
    atoms = Atoms(symbols, cell=np.eye(3) * 4, pbc=pbc)
    if energy is not None:
        atoms.calc = SinglePointCalculator(atoms, energy=energy)
    return atoms


def to_ase(traj: Trajectory) -> list[Atoms]:
    """ASE frames carrying the trajectory's results."""
    frames = [traj.frame_as_atoms(idx) for idx in range(traj.n_frames)]
    for idx, atoms in enumerate(frames):
        assert atoms.calc is None
        if traj.energy is not None:
            results = {key: getattr(traj, key)[idx] for key in RESULTS}
            atoms.calc = SinglePointCalculator(atoms, **results)
    return frames


def extxyz_frame(
    *,
    count: int = 2,
    n_lines: int = 2,
    species: str = "Cu",
    props: str = "species:S:1:pos:R:3",
    pbc: str = "T T T",
) -> str:
    """One extxyz frame (atom idx at (idx, idx, idx)) in a 4 A cubic cell."""
    header = f'Lattice="4 0 0 0 4 0 0 0 4" Properties={props} pbc="{pbc}"'
    atom_lines = "".join(f"{species} {idx} {idx} {idx}\n" for idx in range(n_lines))
    return f"{count}\n{header}\n{atom_lines}"


@pytest.mark.parametrize(
    ("field", "bad_shape"),
    [
        ("positions", (6, 3, 3)),  # n_atoms mismatch vs atomic_numbers
        ("cell", (6, 2, 3)),
        ("forces", (5, 4, 3)),  # n_frames mismatch
        ("energy", (5,)),
        ("stress", (6, 3)),
    ],
)
def test_trajectory_validates_shapes(field: str, bad_shape: tuple[int, ...]) -> None:
    """__post_init__ rejects per-frame arrays with inconsistent shapes."""
    fields: dict[str, np.ndarray] = {
        "atomic_numbers": np.array([29] * 4),
        "positions": np.zeros((6, 4, 3)),
        "cell": np.zeros((6, 3, 3)),
        "pbc": np.array([True, True, True]),
        field: np.zeros(bad_shape),
    }
    with pytest.raises(ValueError, match="shape"):
        Trajectory(**fields)


def test_trajectory_slicing() -> None:
    """Slices keep every per-frame field and the frame-independent ones."""
    traj = make_traj(n_frames=6, n_atoms=4)
    sub = traj[1:4]
    assert (sub.n_frames, sub.n_atoms) == (3, 4)
    for name in ("positions", "cell", *RESULTS):
        np.testing.assert_array_equal(getattr(sub, name), getattr(traj, name)[1:4])
    np.testing.assert_array_equal(sub.atomic_numbers, traj.atomic_numbers)
    np.testing.assert_array_equal(sub.pbc, traj.pbc)


@pytest.mark.parametrize("results", [True, False])
@pytest.mark.parametrize(
    ("dtype", "special", "pack", "scaled"),
    [
        ("float64", -0.0, False, False),
        ("float64", -0.0, True, True),
        ("float64", 5e-13, True, False),  # near the grid, but not on it
        ("float64", 167.77217, True, False),  # 2**24 + 1 in 1e-5 Å units
        ("float32", 1e-5, True, False),
        ("int32", 234, False, False),  # scale-offset=5 truncates to 5 bits
        ("int64", -125, True, False),
    ],
)
def test_trajectory_hdf5_roundtrip(
    tmp_path: Path,
    *,
    results: bool,
    dtype: str,
    special: float,
    pack: bool,
    scaled: bool,
) -> None:
    """Full and strided reads preserve dtypes and every bit, including negative zero."""
    traj = make_traj(n_frames=20, n_atoms=5, results=results)
    positions = (traj.positions * 200 - 100).round(5).astype(dtype)
    positions[0, 0] = [special, 0, -89]
    traj = dataclasses.replace(traj, positions=positions)
    path = tmp_path / "traj.h5"
    with h5py.File(path, "w") as file:
        traj.to_h5_group(file, pack_positions=pack)

    with h5py.File(path, "r+") as file:
        dataset = file["positions_scaled" if scaled else "positions"]
        assert dataset.scaleoffset is None
        assert file.attrs["schema"] == (
            TRAJECTORY_SCHEMA_VERSION if scaled else RAW_TRAJECTORY_SCHEMA
        )
        assert dataset.dtype == (np.float32 if scaled else positions.dtype)
        if scaled:
            assert dict(dataset.attrs) == {"divisor": 100_000, "units": "angstrom"}
            decoded = dataset[:].astype(np.float64) / dataset.attrs["divisor"]
            assert decoded.tobytes() == positions.tobytes()
        for frames in (slice(None), slice(0, 20, 4)):
            actual = Trajectory.from_h5_group(file, frames=frames)
            np.testing.assert_equal(vars(actual), vars(traj[frames]))
            assert actual.positions.dtype == positions.dtype
            assert actual.positions.tobytes() == positions[frames].tobytes()
        file.attrs["schema"] = TRAJECTORY_SCHEMA_VERSION + 1
        with pytest.raises(ValueError, match="trajectory schema"):
            Trajectory.from_h5_group(file)


@pytest.mark.parametrize(
    "damage", ["schema", "array", "units", "divisor", "fraction", "both"]
)
def test_reject_invalid_packing(tmp_path: Path, damage: str) -> None:
    """Corrupt or ambiguous encodings must never be treated as coordinates."""
    traj = make_traj()
    traj.positions[:] = traj.positions.round(5)
    with h5py.File(tmp_path / "traj.h5", "w") as file:
        traj.to_h5_group(file, pack_positions=True)
        dataset = file["positions_scaled"]
        if damage == "schema":
            file.attrs["schema"] = RAW_TRAJECTORY_SCHEMA
        elif damage == "array":
            file.attrs["schema"] = [TRAJECTORY_SCHEMA_VERSION]
        elif damage == "fraction":
            dataset[0, 0, 0] = 1.5
        elif damage == "both":
            file["positions"] = traj.positions
        else:
            del dataset.attrs[damage]
        with pytest.raises(ValueError, match="Invalid"):
            Trajectory.from_h5_group(file)


@pytest.mark.parametrize("results", [True, False])
def test_trajectory_ase_roundtrip(results: bool) -> None:
    """ASE frames convert back to the same arrays, None for results they lack."""
    traj = make_traj(n_frames=5, n_atoms=3, results=results)
    np.testing.assert_equal(vars(Trajectory.from_ase(to_ase(traj))), vars(traj))


def test_from_ase_propagates_calculator_errors() -> None:
    """A failing stress backend must not read as a model without stress."""
    atoms = make_atoms()
    atoms.calc = Calculator()
    atoms.calc.get_stress = Mock(side_effect=RuntimeError("stress backend failure"))
    with pytest.raises(RuntimeError, match="stress backend failure"):
        Trajectory.from_ase([atoms])


@pytest.mark.parametrize(
    ("frames", "match"),
    [
        ([], "zero frames"),
        ([make_atoms("Cu2"), make_atoms("Cu3")], "Inconsistent atom counts"),
        ([make_atoms("Cu2"), make_atoms("He2")], "species differ"),
        ([make_atoms("Cu2"), make_atoms("Cu2", pbc=False)], "pbc differs"),
        # a property on some frames but not others fails loud (not silently dropped)
        ([make_atoms(energy=-1.0), make_atoms()], "frame 1 missing energy"),
    ],
    ids=["empty", "ragged_count", "species", "pbc", "mixed_energy"],
)
def test_from_ase_rejects_bad_input(frames: list[Atoms], match: str) -> None:
    """from_ase rejects empty input and frames inconsistent with frame 0."""
    with pytest.raises(ValueError, match=match):
        Trajectory.from_ase(frames)


@pytest.mark.parametrize("suffix", ["", ".xz", ".gz", ".bz2"])
def test_from_extxyz_matches_ase_parser(tmp_path: Path, suffix: str) -> None:
    """The fast bulk reader matches the ASE extxyz reader, compressed or not."""
    traj = make_traj(n_frames=5, n_atoms=4)
    assert traj.energy is not None
    # non-orthogonal cell so the parity check catches Lattice row/column-order or
    # transpose bugs that a diagonal cell would hide
    traj.cell[:] = [[5.0, 0.5, 0.3], [0.0, 5.2, 0.4], [0.0, 0.0, 4.7]]
    # out-of-cell positions catch wrapping (MD trajectories stay unwrapped)
    traj.positions[:, 0] += [12.0, -7.0, 30.0]
    path = str(tmp_path / f"traj.extxyz{suffix}")
    ase.io.write(path, to_ase(traj))

    fast = Trajectory.from_extxyz(path)
    slow = Trajectory.from_ase(list(ase.io.iread(path, index=":")))
    assert slow.energy is not None
    assert slow.n_frames == 5
    # extxyz is a text format, so positions/energy round-trip to its print precision
    np.testing.assert_allclose(slow.positions, traj.positions, rtol=0, atol=1e-6)
    np.testing.assert_allclose(slow.energy, traj.energy, rtol=0, atol=1e-6)
    np.testing.assert_array_equal(fast.atomic_numbers, slow.atomic_numbers)
    np.testing.assert_array_equal(fast.pbc, slow.pbc)
    for field in ("positions", "cell", *RESULTS):
        fast_arr, slow_arr = getattr(fast, field), getattr(slow, field)
        assert fast_arr is not None, field
        assert slow_arr is not None, field
        np.testing.assert_array_equal(fast_arr, slow_arr, err_msg=field)


def test_from_extxyz_real_format_stress_energy(tmp_path: Path) -> None:
    """A hand-written DynaMat-style extxyz file parses identically to ASE."""
    # 3x3 asymmetric stress, free_energy beside energy, leading-whitespace atom lines
    # and extra per-atom columns; the asymmetric stress pins the Voigt order (ASE
    # reshapes the 9-vector Fortran-order, then takes [00, 11, 22, 12, 02, 01])
    lattice = '"4.0 0.0 0.0 0.0 4.0 0.0 0.0 0.0 4.0"'
    props = "species:S:1:pos:R:3:forces:R:3:momenta:R:3:tags:I:1"
    content = (
        f"2\nLattice={lattice} Properties={props} energy=-1.5 "
        'stress="1.0 2.0 3.0 4.0 5.0 6.0 7.0 8.0 9.0" free_energy=-1.6 pbc="T T T"\n'
        "Cu       0.10000       0.20000       0.30000      0.01      0.02      0.03"
        "  1 1 1  7\n"
        "Cu       1.10000       1.20000       1.30000      0.11      0.12      0.13"
        "  2 2 2  8\n"
        f"2\nLattice={lattice} Properties={props} energy=-2.5 "
        'stress="9.0 8.0 7.0 6.0 5.0 4.0 3.0 2.0 1.0" free_energy=-2.6 pbc="T T T"\n'
        "Cu       0.40000       0.50000       0.60000      0.04      0.05      0.06"
        "  3 3 3  9\n"
        "Cu       1.40000       1.50000       1.60000      0.14      0.15      0.16"
        "  4 4 4  10\n"
    )
    path = tmp_path / "traj.extxyz"
    path.write_text(content)

    fast = Trajectory.from_extxyz(str(path))
    slow = Trajectory.from_ase(list(ase.io.iread(path, index=":")))
    assert fast.stress is not None
    np.testing.assert_array_equal(fast.stress, slow.stress)
    np.testing.assert_array_equal(fast.stress[0], [1, 5, 9, 8, 7, 4])
    np.testing.assert_array_equal(fast.energy, [-1.5, -2.5])  # energy, not free_energy
    np.testing.assert_array_equal(fast.positions, slow.positions)
    np.testing.assert_array_equal(fast.forces, slow.forces)

    # a frame lacking a result the others carry fails loud instead of dropping it
    first_frame = content[: content.index("2\nLattice", 1)]
    path.write_text(first_frame + first_frame.replace(" energy=-1.5", ""))
    with pytest.raises(ValueError, match="frame 1 is missing a comment field"):
        Trajectory.from_extxyz(str(path))


@pytest.mark.parametrize(
    ("frame1_kwargs", "match"),
    [
        # a different number of atom lines fails the frame-stride check
        ({"count": 3, "n_lines": 3}, "not a multiple of frame stride"),
        ({"species": "Ag"}, "species differ"),  # same count, other composition
        ({"pbc": "T T F"}, "pbc differs"),
        ({"props": "species:S:1:pos:R:3:forces:R:3"}, "Properties header differs"),
        # count line disagrees with frame 0 while the frame stride still aligns
        ({"count": 5}, "count line says 5 atoms"),
    ],
    ids=["varying_count", "species", "pbc", "properties", "count_line"],
)
def test_from_extxyz_rejects_inconsistent_metadata(
    tmp_path: Path, frame1_kwargs: dict[str, Any], match: str
) -> None:
    """Frames inconsistent with frame 0 fail loudly instead of mixing systems."""
    path = tmp_path / "traj.extxyz"
    path.write_text(extxyz_frame() + extxyz_frame(**frame1_kwargs))
    with pytest.raises(ValueError, match=match):
        Trajectory.from_extxyz(str(path))
