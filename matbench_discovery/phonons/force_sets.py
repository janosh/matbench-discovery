"""Raw FC2/FC3 finite-displacement force sets of kappa runs, stored as HDF5.

Each material is one HDF5 group holding everything needed to rebuild its force
constants with phono3py: the relaxed unit cell, the FC2/FC3 supercell and primitive
matrices, the phono3py displacement datasets (JSON, forces stripped) and the forces
on every displaced supercell (float32, eV/Å). Forces are the source of truth:
force constants follow from them by a deterministic phono3py fit, but not vice
versa. Float32 storage changes refitted force constants by ~5e-8 (FC2) and ~1e-6
(FC3) of their largest element (EMT Al), orders of magnitude below model errors.

Rebuild a material's force constants with::

    ph3 = load_phono3py(path, material_id)
    ph3.produce_fc2(symmetrize_fc2=True)
    ph3.produce_fc3(symmetrize_fc3r=True)  # materials whose FC3 stage ran
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from typing import TYPE_CHECKING, Any
from urllib.parse import quote

import h5py
import numpy as np

from matbench_discovery import atomic_output_path, json_ready

if TYPE_CHECKING:
    from phono3py import Phono3py

FORCE_SET_SCHEMA_VERSION = 1
FORCE_DTYPE = np.float32
_CELL_KEYS = ("cell", "scaled_positions", "numbers", "masses")
_MATRIX_KEYS = ("supercell_matrix", "phonon_supercell_matrix", "primitive_matrix")


def _strip_forces(dataset: object) -> object:
    """Return a copy of a phono3py displacement dataset without its forces.

    phono3py stores the assigned forces inside its datasets as well, which would
    duplicate the separately stored force arrays.
    """
    if isinstance(dataset, dict):
        return {
            key: _strip_forces(value)
            for key, value in dataset.items()
            if key != "forces"
        }
    if isinstance(dataset, list):
        return [_strip_forces(item) for item in dataset]
    return dataset


def force_set_from_phono3py(ph3: Phono3py, fc2_forces: np.ndarray) -> dict[str, Any]:
    """Collect one material's FC2 displacement dataset, its (n_displacements,
    n_supercell_atoms, 3) forces (eV/Å) and the cell they were computed on (FC3 data
    is added by add_fc3_forces).
    """
    return {
        "unitcell": {key: np.asarray(getattr(ph3.unitcell, key)) for key in _CELL_KEYS},
        **{key: np.asarray(getattr(ph3, key)) for key in _MATRIX_KEYS},
        "symprec": float(ph3.symmetry.tolerance),
        "fc2_dataset": _strip_forces(ph3.phonon_dataset),
        "fc2_forces": np.asarray(fc2_forces),
        "fc3_dataset": None,
        "fc3_forces": None,
    }


def add_fc3_forces(
    force_set: Mapping[str, Any], ph3: Phono3py, fc3_forces: np.ndarray
) -> dict[str, Any]:
    """Return force_set extended with the FC3 displacement dataset and forces."""
    return {
        **force_set,
        "fc3_dataset": _strip_forces(ph3.dataset),
        "fc3_forces": np.asarray(fc3_forces),
    }


def _stamp_file(h5_file: h5py.File) -> None:
    """Record the schema version and units on a force-set file."""
    h5_file.attrs["schema_version"] = FORCE_SET_SCHEMA_VERSION
    h5_file.attrs["force_unit"] = "eV/Å"
    h5_file.attrs["length_unit"] = "Å"


def _check_schema(h5_file: h5py.File, path: str) -> None:
    """Reject force-set files from another schema version."""
    version = h5_file.attrs.get("schema_version")
    if version != FORCE_SET_SCHEMA_VERSION:
        raise ValueError(
            f"{path} has force-set schema {version}, "
            f"expected {FORCE_SET_SCHEMA_VERSION}"
        )


def material_file_stem(material_id: str) -> str:
    """Return a material's HDF5 group and shard file name (IDs may contain '/')."""
    return quote(material_id, safe="-_.")


def write_force_set_file(path: str, force_set: Mapping[str, Any]) -> None:
    """Atomically write a single-material force-set file (shard sidecar)."""
    with (
        atomic_output_path(path) as temporary_path,
        h5py.File(temporary_path, "w") as h5_file,
    ):
        _stamp_file(h5_file)
        group = h5_file.create_group("material")
        cell_group = group.create_group("unitcell")
        for key in _CELL_KEYS:
            cell_group.create_dataset(key, data=force_set["unitcell"][key])
        for key in _MATRIX_KEYS:
            group.create_dataset(key, data=np.asarray(force_set[key], dtype=float))
        group.attrs["symprec"] = force_set["symprec"]
        for order in ("fc2", "fc3"):
            if (forces := force_set[f"{order}_forces"]) is None:
                continue
            if (
                forces.ndim != 3
                or forces.shape[2] != 3
                or not np.isfinite(forces).all()
            ):
                raise ValueError(
                    f"{order}_forces must be finite (n_disp, n_atoms, 3), "
                    f"{forces.shape=}"
                )
            group.attrs[f"{order}_dataset"] = json.dumps(
                json_ready(force_set[f"{order}_dataset"], nan_to_none=False),
                sort_keys=True,
            )
            group.create_dataset(
                f"{order}_forces",
                data=forces.astype(FORCE_DTYPE),
                compression="gzip",
                compression_opts=4,
                shuffle=True,
            )


def merge_force_set_files(path: str, sources: Iterable[tuple[str, str]]) -> None:
    """Atomically merge (material_id, single-material file) pairs into one file."""
    with (
        atomic_output_path(path) as temporary_path,
        h5py.File(temporary_path, "w") as merged,
    ):
        _stamp_file(merged)
        for material_id, source_path in sources:
            with h5py.File(source_path, "r") as source:
                _check_schema(source, source_path)
                source.copy("material", merged, material_file_stem(material_id))


def load_force_set(path: str, material_id: str) -> dict[str, Any]:
    """Read one material's force set (float32 forces) from a merged force-set file."""
    with h5py.File(path, "r") as h5_file:
        _check_schema(h5_file, path)
        if (group_name := material_file_stem(material_id)) not in h5_file:
            raise KeyError(f"{material_id!r} not in {path}")
        group = h5_file[group_name]
        force_set = {
            "unitcell": {key: group["unitcell"][key][()] for key in _CELL_KEYS},
            **{key: group[key][()] for key in _MATRIX_KEYS},
            "symprec": float(group.attrs["symprec"]),
        }
        for order in ("fc2", "fc3"):
            stored = f"{order}_forces" in group  # no FC3 if conductivity was gated off
            force_set[f"{order}_dataset"] = (
                json.loads(group.attrs[f"{order}_dataset"]) if stored else None
            )
            force_set[f"{order}_forces"] = (
                group[f"{order}_forces"][()] if stored else None
            )
        return force_set


def load_phono3py(path: str, material_id: str) -> Phono3py:
    """Rebuild a material's Phono3py object with its stored datasets and forces.

    Call produce_fc2 / produce_fc3 on the result to refit the force constants.
    FC3 data is absent for materials whose conductivity stage was gated off.
    """
    from phono3py import Phono3py
    from phonopy.structure.atoms import PhonopyAtoms

    force_set = load_force_set(path, material_id)
    ph3 = Phono3py(
        PhonopyAtoms(**force_set["unitcell"]),
        supercell_matrix=force_set["supercell_matrix"],
        phonon_supercell_matrix=force_set["phonon_supercell_matrix"],
        primitive_matrix=force_set["primitive_matrix"],
        symprec=force_set["symprec"],
    )
    ph3.phonon_dataset = force_set["fc2_dataset"]
    ph3.phonon_forces = np.asarray(force_set["fc2_forces"], dtype=float)
    if force_set["fc3_forces"] is not None:
        ph3.dataset = force_set["fc3_dataset"]
        ph3.forces = np.asarray(force_set["fc3_forces"], dtype=float)
    return ph3
