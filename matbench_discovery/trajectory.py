"""Dense-array MD trajectory container with HDF5 I/O.

Decouples the MD benchmark from ASE/extxyz: reference trajectories of tens of
thousands of frames load from a chunked, compressed HDF5 file orders of magnitude
faster than the minutes-to-hours ASE's pure-Python extxyz parser needs to build one
``Atoms`` object per frame (measured ~4000x on a 625-frame reference). A full read
still returns the arrays in memory; strided/partial reads only touch the requested
chunks. The metric functions consume this columnar representation directly; ASE is
only used for the MD rollout (integrator + calculators) and interop (``to_ase`` /
``from_ase``).
"""

from dataclasses import dataclass
from typing import TYPE_CHECKING

import h5py
import numpy as np

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from ase import Atoms

# Schema 1 stores raw arrays (including the original public DynaMat release).
# Schema 2 stores exact integral multiples of 1e-5 Å, including negative zero.
RAW_TRAJECTORY_SCHEMA = 1
TRAJECTORY_SCHEMA_VERSION = 2
_POSITION_DIVISOR = 100_000
_MAX_SCALED = 2**24  # consecutive integers exactly representable in float32
# per-frame array fields (None when absent); atomic_numbers/pbc are frame-independent
_FRAME_FIELDS = ("positions", "cell", "energy", "forces", "stress", "md_step")


# expected shape of each per-frame field for a leading-axis length (n_frames when
# validating, the chunk size when writing HDF5) and atom count
_frame_field_shapes = lambda n_lead, n_atoms: {  # noqa: E731
    "positions": (n_lead, n_atoms, 3),
    "cell": (n_lead, 3, 3),
    "forces": (n_lead, n_atoms, 3),
    "energy": (n_lead,),
    "stress": (n_lead, 6),
    "md_step": (n_lead,),
}


def _scaled_positions(positions: np.ndarray) -> np.ndarray | None:
    """Pack only float64 positions that decode bit for bit, including signed zeros."""
    if positions.dtype != np.float64 or not np.all(
        np.abs(positions) <= _MAX_SCALED / _POSITION_DIVISOR
    ):
        return None
    scaled = np.rint(positions * _POSITION_DIVISOR).astype(np.float32)
    restored = scaled.astype(np.float64) / _POSITION_DIVISOR
    if np.array_equal(positions.view(np.uint64), restored.view(np.uint64)):
        return scaled
    return None


def position_dataset(group: h5py.Group) -> h5py.Dataset:
    """Validate the encoding and expose the frame count without reading data."""
    schema = group.attrs.get("schema")
    keys = {"positions", "positions_scaled"}.intersection(group)
    if schema == RAW_TRAJECTORY_SCHEMA and keys == {"positions"}:
        dataset = group["positions"]
    elif schema == TRAJECTORY_SCHEMA_VERSION and keys == {"positions_scaled"}:
        dataset = group["positions_scaled"]
        if (
            dataset.dtype != np.float32
            or dataset.attrs.get("divisor") != _POSITION_DIVISOR
            or dataset.attrs.get("units") != "angstrom"
        ):
            raise ValueError(f"Invalid positions_scaled metadata in {group.name}")
    else:
        raise ValueError(
            f"Invalid trajectory schema {schema} or positions in {group.name}"
        )
    if dataset.scaleoffset is not None:
        raise ValueError(f"Lossy scale-offset filter on {dataset.name}")
    return dataset


def read_positions(group: h5py.Group, *, frames: slice = slice(None)) -> np.ndarray:
    """Read Cartesian positions in Å, decoding only the selected HDF5 chunks."""
    positions = position_dataset(group)[frames]
    if group.attrs["schema"] == RAW_TRAJECTORY_SCHEMA:
        return positions
    if not np.all(np.abs(positions) <= _MAX_SCALED) or not np.array_equal(
        positions, np.rint(positions)
    ):
        raise ValueError(f"Invalid scaled positions in {group.name}")
    return positions.astype(np.float64) / _POSITION_DIVISOR


@dataclass(frozen=True)
class Trajectory:
    """An MD trajectory as stacked numpy arrays (frame axis first).

    Args:
        atomic_numbers: (n_atoms,) int atomic numbers, constant across frames.
        positions: (n_frames, n_atoms, 3) Cartesian positions in Angstrom.
        cell: (n_frames, 3, 3) row-vector cells in Angstrom (per frame, so NPT works).
        pbc: (3,) bool periodic-boundary flags, constant across frames.
        energy: (n_frames,) potential energies in eV, or None.
        forces: (n_frames, n_atoms, 3) forces in eV/Angstrom, or None.
        stress: (n_frames, 6) Voigt stress [xx, yy, zz, yz, xz, xy] in eV/Å³, or None.
        md_step: (n_frames,) integer MD step counters, or None.
    """

    atomic_numbers: np.ndarray
    positions: np.ndarray
    cell: np.ndarray
    pbc: np.ndarray
    energy: np.ndarray | None = None
    forces: np.ndarray | None = None
    stress: np.ndarray | None = None
    md_step: np.ndarray | None = None

    def __post_init__(self) -> None:
        """Validate array shapes are mutually consistent."""
        n_frames, n_atoms = self.positions.shape[0], len(self.atomic_numbers)
        expected = _frame_field_shapes(n_frames, n_atoms)
        for name, shape in expected.items():
            arr = getattr(self, name)
            if arr is not None and arr.shape != shape:
                raise ValueError(f"{name} has shape {arr.shape}, expected {shape}")
        if self.pbc.shape != (3,):
            raise ValueError(f"pbc has shape {self.pbc.shape}, expected (3,)")

    def __len__(self) -> int:
        """Number of frames."""
        return self.n_frames

    @property
    def n_frames(self) -> int:
        """Number of recorded frames."""
        return self.positions.shape[0]

    @property
    def n_atoms(self) -> int:
        """Number of atoms per frame."""
        return len(self.atomic_numbers)

    def __getitem__(self, frames: slice | int) -> Trajectory:
        """Sub-trajectory over a frame slice (int selects a single-frame trajectory,
        supporting Python's negative indexing).
        """
        if isinstance(frames, int):
            idx = frames + self.n_frames if frames < 0 else frames
            if not 0 <= idx < self.n_frames:
                raise IndexError(f"frame {frames} out of range for {self.n_frames}")
            frames = slice(idx, idx + 1)
        sliced = {
            name: arr[frames]
            for name in _FRAME_FIELDS
            if (arr := getattr(self, name)) is not None
        }
        return Trajectory(atomic_numbers=self.atomic_numbers, pbc=self.pbc, **sliced)

    def frame_as_atoms(self, idx: int) -> Atoms:
        """The idx-th frame as an ASE ``Atoms`` (with results attached if present)."""
        return self[idx].to_ase()[0]

    def to_ase(self) -> list[Atoms]:
        """Convert all frames to ASE ``Atoms`` with a SinglePointCalculator carrying
        energy/forces/stress when available. Used for interop and to feed calculators
        (energy/force RMSE); not on the hot read path.
        """
        from ase import Atoms
        from ase.calculators.singlepoint import SinglePointCalculator

        out: list[Atoms] = []
        for idx in range(self.n_frames):
            atoms = Atoms(
                numbers=self.atomic_numbers,
                positions=self.positions[idx],
                cell=self.cell[idx],
                pbc=self.pbc,
            )
            results = {
                key: arr[idx]
                for key in ("energy", "forces", "stress")
                if (arr := getattr(self, key)) is not None
            }
            if results:
                atoms.calc = SinglePointCalculator(atoms, **results)
            if self.md_step is not None:
                atoms.info["md_step"] = int(self.md_step[idx])
            out.append(atoms)
        return out

    @classmethod
    def from_ase(cls, frames: Sequence[Atoms]) -> Trajectory:
        """Build a Trajectory from ASE frames, extracting energy/forces/stress/md_step
        where present (e.g. from a SinglePointCalculator on extxyz frames).
        """
        from ase import Atoms
        from ase.calculators.calculator import PropertyNotImplementedError

        if len(frames) == 0:
            raise ValueError("Cannot build a Trajectory from zero frames")
        first = frames[0]
        n_atoms = len(first)
        for idx, atoms in enumerate(frames):
            if len(atoms) != n_atoms:
                raise ValueError(
                    f"Inconsistent atom counts: frame {idx} has {len(atoms)}, "
                    f"expected {n_atoms}"
                )
            if not np.array_equal(atoms.numbers, first.numbers):
                raise ValueError(f"frame {idx} chemical species differ from frame 0")
            if not np.array_equal(atoms.pbc, first.pbc):
                raise ValueError(f"frame {idx} pbc differs from frame 0")

        def calc_results(getter: Callable[[Atoms], np.ndarray]) -> list:
            """Per-frame calculator results, None where a frame stores none (genuine
            calculator backend errors propagate).
            """
            results = []
            for atoms in frames:
                try:
                    results.append(None if atoms.calc is None else getter(atoms))
                except PropertyNotImplementedError:
                    results.append(None)
            return results

        def stack(name: str, values: list) -> np.ndarray | None:
            """Stack per-frame values, None if no frame has one. Mixed availability
            raises so a partially-labeled trajectory fails loud instead of silently
            dropping the field.
            """
            present = [value is not None for value in values]
            if any(present) and not all(present):
                idx = present.index(False)
                raise ValueError(f"frame {idx} missing {name} that other frames have")
            return np.array(values) if all(present) else None

        return cls(
            atomic_numbers=first.numbers.copy(),
            positions=np.array([atoms.positions for atoms in frames]),
            cell=np.array([atoms.cell.array for atoms in frames]),
            pbc=np.asarray(first.pbc, dtype=bool),
            energy=stack("energy", calc_results(Atoms.get_potential_energy)),
            forces=stack("forces", calc_results(Atoms.get_forces)),
            stress=stack("stress", calc_results(Atoms.get_stress)),  # Voigt by default
            md_step=stack("md_step", [atoms.info.get("md_step") for atoms in frames]),
        )

    @classmethod
    def from_extxyz(cls, path: str) -> Trajectory:
        """Bulk-parse a (optionally xz/gz/bz2-compressed) extxyz trajectory into stacked
        arrays without building one ASE ``Atoms`` per frame.

        ASE's pure-Python extxyz reader rebuilds an ``Atoms`` (and re-parses the header)
        for every frame, which is minutes-to-hours for the 10k-70k-frame DynaMat
        references (~0.5 frames/s measured). This reads the file once, slices the
        constant-stride atom blocks with numpy, and parses the numeric columns with
        pandas' C engine, reproducing ASE's cell/stress/energy conventions exactly
        (verified against ``from_ase(read_trajectory(...))`` in tests). It assumes a
        constant atom count and column layout across frames (true for these NVT
        references); a varying atom count fails loud on the frame-stride check.
        """
        import re
        from io import StringIO

        import pandas as pd
        from ase.io.formats import open_with_compression
        from ase.symbols import symbols2numbers

        with open_with_compression(path) as file:  # text mode, by .gz/.bz2/.xz suffix
            lines = file.read().split("\n")
        while lines and not lines[-1].strip():  # tolerate trailing blank lines
            lines.pop()
        if not lines:
            raise ValueError(f"empty extxyz file {path!r}")

        n_atoms = int(lines[0].split()[0])
        stride = n_atoms + 2  # count line + comment line + n_atoms atom lines
        n_frames, remainder = divmod(len(lines), stride)
        if remainder or n_frames == 0:
            raise ValueError(
                f"{path!r}: {len(lines)} lines is not a multiple of frame stride "
                f"{stride} (n_atoms={n_atoms}); from_extxyz needs a constant atom count"
            )
        grid = np.asarray(lines, dtype=object).reshape(n_frames, stride)
        comments = grid[:, 1]
        atom_lines = grid[:, 2:].reshape(-1)  # frame-major (n_frames * n_atoms,)

        # frame-invariant metadata is parsed from frame 0 only (count line, Properties
        # header, species, pbc); validate every frame matches so differing later frames
        # can't silently mix systems into the stacked arrays
        counts = grid[:, 0].astype(int)
        if (count_differs := counts != n_atoms).any():
            bad = int(np.argmax(count_differs))
            raise ValueError(
                f"{path!r}: frame {bad} count line says {counts[bad]} atoms != "
                f"{n_atoms} (frame 0)"
            )

        def uniform_comment(pattern: str, label: str, default: str) -> str:
            """Frame 0's `pattern` capture, raising if any frame differs."""
            values = [
                match.group(1) if (match := re.search(pattern, comment)) else default
                for comment in comments
            ]
            for idx, value in enumerate(values):
                if value != values[0]:
                    raise ValueError(
                        f"{path!r}: frame {idx} {label} differs from frame 0"
                    )
            return values[0]

        # column layout from the Properties header (name:type:count triples)
        properties = uniform_comment(r"Properties=(\S+)", "Properties header", "")
        if not properties:
            raise ValueError(f"{path!r}: first comment line has no Properties=...")
        tokens = properties.split(":")
        col_start: dict[str, int] = {}
        col = 0
        for name, count in zip(tokens[::3], tokens[2::3], strict=True):
            col_start[name] = col
            col += int(count)
        for required in ("species", "pos"):
            if required not in col_start:
                raise ValueError(f"{path!r}: Properties is missing {required!r}")

        # bulk-parse every atom block in one C-engine call (\s+ skips leading space)
        table = pd.read_csv(
            StringIO("\n".join(atom_lines.tolist())),
            sep=r"\s+",
            header=None,
            names=range(col),
        )

        def grab(start: int) -> np.ndarray:
            """The 3 columns at ``start`` as (n_frames, n_atoms, 3) float."""
            block = table.iloc[:, start : start + 3].to_numpy(dtype=float)
            return block.reshape(n_frames, n_atoms, 3)

        positions = grab(col_start["pos"])
        forces = grab(col_start["forces"]) if "forces" in col_start else None
        species = table.iloc[:, col_start["species"]].to_numpy(dtype=str)
        species = species.reshape(n_frames, n_atoms)
        if (species_differs := (species != species[0]).any(axis=1)).any():
            bad = int(np.argmax(species_differs))
            raise ValueError(f"{path!r}: frame {bad} species differ from frame 0")
        atomic_numbers = np.asarray(symbols2numbers(list(species[0])))

        # per-frame floats parsed from the comment lines
        def comment_field(pattern: str, width: int) -> np.ndarray | None:
            """Flat (n_frames * width,) floats from a per-frame comment field, or None
            if no frame carries it. Mixed availability raises (matching from_ase).
            """
            rgx = re.compile(pattern)
            found = [
                match.group(1) if (match := rgx.search(comment)) else None
                for comment in comments
            ]
            n_missing = found.count(None)
            if n_missing == n_frames:
                return None
            if n_missing:
                raise ValueError(
                    f"{path!r}: frame {found.index(None)} is missing a comment "
                    "field that other frames provide"
                )
            flat = np.fromstring(
                " ".join(value for value in found if value is not None), sep=" "
            )
            if flat.size != n_frames * width:
                raise ValueError(
                    f"{path!r}: expected {n_frames * width} values for {pattern!r}, "
                    f"got {flat.size}"
                )
            return flat

        lattices = comment_field(r'Lattice="([^"]*)"', 9)
        if lattices is None:
            raise ValueError(f"{path!r}: every frame must carry a Lattice")
        cell = lattices.reshape(n_frames, 3, 3)  # 9 row-major floats == ASE cell

        # (?<!\w): only a bare energy= key, never *_energy= (free_/kinetic_/total_...)
        energy = comment_field(r"(?<!\w)energy=(\S+)", 1)  # width 1 -> (n_frames,)

        stress = comment_field(r'\bstress="([^"]*)"', 9)
        if stress is not None:
            # ASE Fortran-reshapes the 9-vec, then Voigt-orders [xx,yy,zz,yz,xz,xy]
            stress = stress.reshape(n_frames, 9)[:, [0, 4, 8, 7, 6, 3]]

        steps = comment_field(r"\bmd_step=(\S+)", 1)
        md_step = steps.astype(int) if steps is not None else None

        pbc_str = uniform_comment(r'pbc="([^"]*)"', "pbc", "T T T")
        pbc = np.array([tok.lower().startswith("t") for tok in pbc_str.split()])

        return cls(
            atomic_numbers=atomic_numbers,
            positions=positions,
            cell=cell,
            pbc=pbc,
            energy=energy,
            forces=forces,
            stress=stress,
            md_step=md_step,
        )

    def to_h5_group(self, group: h5py.Group, *, pack_positions: bool = False) -> None:
        """Write this trajectory's arrays + metadata into an open HDF5 group.

        An ``h5py.File`` is also a ``Group``, so this backs both single-trajectory
        files and per-system groups in a multi-trajectory reference file. Frame-major
        chunking keeps strided/partial reads cheap. Public references opt in to exact
        five-decimal packing. Any array outside that grid retains its original dtype
        and values. HDF5 scale-offset is lossy even for five-decimal coordinates.
        """
        chunk_frames = min(self.n_frames, 512) or 1
        chunks_for = _frame_field_shapes(chunk_frames, self.n_atoms)
        scaled = _scaled_positions(self.positions) if pack_positions else None
        group.attrs["schema"] = (
            RAW_TRAJECTORY_SCHEMA if scaled is None else TRAJECTORY_SCHEMA_VERSION
        )
        group.create_dataset("atomic_numbers", data=self.atomic_numbers)
        group.create_dataset("pbc", data=self.pbc)
        for name in _FRAME_FIELDS:
            if (arr := getattr(self, name)) is not None:
                packed = name == "positions" and scaled is not None
                dataset = group.create_dataset(
                    "positions_scaled" if packed else name,
                    data=scaled if packed else arr,
                    chunks=chunks_for[name],
                    shuffle=True,
                    compression="gzip",
                )
                if packed:
                    dataset.attrs["divisor"] = _POSITION_DIVISOR
                    dataset.attrs["units"] = "angstrom"

    @classmethod
    def from_h5_group(
        cls, group: h5py.Group, *, frames: slice = slice(None)
    ) -> Trajectory:
        """Read (a slice of) frames from an HDF5 group written by ``to_h5_group``.

        Only the requested frames are read/decompressed, so strided or head reads of
        huge trajectories are cheap. Fails closed on a schema mismatch.
        """
        return cls(
            positions=read_positions(group, frames=frames),
            atomic_numbers=group["atomic_numbers"][:],
            pbc=group["pbc"][:],
            **{
                name: group[name][frames]
                for name in _FRAME_FIELDS
                if name != "positions" and name in group
            },
        )
