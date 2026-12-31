"""Shared helpers for repository script and pipeline tests."""

import importlib.util
import io
import sys
from collections.abc import Mapping
from types import ModuleType
from typing import Any

import ase.io
import numpy as np
import pytest
import requests
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator

from matbench_discovery import ROOT
from matbench_discovery.enums import Model
from matbench_discovery.phonons.harmonic import HARMONIC_SCHEMA_VERSION, HARMONIC_UNITS

# DynaMat references dropped as too short to score (in
# metrics.md.DROPPED_REFERENCE_SYSTEMS), spelled out so that removing either from the
# constant fails the tests using them
DROPPED_SHORT_MD_SYSTEMS = (
    "bulkCuAu_500K-Artrith_VASP",
    "bulkCuZrAl_1500K_A.Wadowski-J.Schmidt_VASP",
)


def import_repo_script(module_name: str, rel_path: str) -> ModuleType:
    """Import a repository-local script without package-name collisions."""
    spec = importlib.util.spec_from_file_location(module_name, f"{ROOT}/{rel_path}")
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot import {module_name} from {rel_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        sys.modules.pop(module_name, None)
        raise
    return module


def make_force_set(n_atoms: int) -> dict[str, Any]:
    """Return a valid force set of one displacement with constant FC2 (2) and FC3 (3)
    forces.
    """
    first_atoms = [{"number": 0, "displacement": [0.03, 0, 0], "second_atoms": []}]
    return {
        "unitcell": {
            "cell": np.eye(3),
            "scaled_positions": np.outer(np.arange(n_atoms) / n_atoms, np.ones(3)),
            "numbers": np.ones(n_atoms, dtype=int),
            "masses": np.ones(n_atoms),
        },
        "supercell_matrix": np.eye(3),
        "phonon_supercell_matrix": np.eye(3),
        "primitive_matrix": np.eye(3),
        "symprec": 1e-5,
        "fc2_dataset": {"natom": n_atoms, "first_atoms": first_atoms},
        "fc2_forces": np.full((1, n_atoms, 3), 2),
        "fc3_dataset": {"natom": n_atoms, "first_atoms": first_atoms},
        "fc3_forces": np.full((1, n_atoms, 3), 3),
    }


def noise_rollout(n_frames: int = 5, *, scale: float = 1) -> bytes:
    """Text of a short extxyz rollout written like md._snapshot_frame frames."""
    rng = np.random.default_rng(0)
    buffer = io.StringIO()
    for step in range(n_frames):
        atoms = Atoms(
            "CsSnI3",
            positions=rng.uniform(0, 6 * scale, (5, 3)),
            cell=[6.1, 6.2, 6.3],
            pbc=True,
        )
        momenta = rng.normal(size=(5, 3))
        momenta[0, 0] = -1e-10  # prints as -0.00000000
        atoms.set_momenta(momenta)
        forces = scale * rng.normal(size=(5, 3))
        atoms.calc = SinglePointCalculator(
            atoms, energy=-12.3 * step, forces=forces, stress=rng.normal(size=6)
        )
        atoms.info["md_step"] = step
        ase.io.write(buffer, atoms, format="extxyz")
    return buffer.getvalue().encode()


def make_harmonic_record(
    n_atoms: int = 2, material_id: str = "material-1"
) -> dict[str, Any]:
    """Minimal harmonic_phonon_data-style record with a GAMMA-X-L band path of 5
    q-points: interior points 1 and 3, X shared by both segments.
    """
    n_bands, n_q = 3 * n_atoms, 5
    endpoint_indices = [0, 2, 4]
    # a distinct global phase per endpoint, so mixing up storage position and q-point
    # index shows up in the values
    phases = 0.3 * np.arange(len(endpoint_indices))[:, None, None, None]
    endpoint_eigenvectors = np.zeros((len(endpoint_indices), n_bands, n_atoms, 3, 2))
    endpoint_eigenvectors[..., 0] = np.cos(phases) / np.sqrt(3 * n_atoms)
    endpoint_eigenvectors[..., 1] = np.sin(phases) / np.sqrt(3 * n_atoms)
    return {
        "material_id": material_id,
        "schema_version": HARMONIC_SCHEMA_VERSION,
        "units": HARMONIC_UNITS,
        "errors": {},
        "primitive": {
            "lattice": np.eye(3) * 3.123456789,
            "symbols": ["Na", "Cl", "K", "Br"][:n_atoms],
            "masses": [22.99, 35.45, 39.1, 79.9][:n_atoms],
            "frac_coords": np.linspace(0, 0.75, n_atoms)[:, None] * np.ones(3),
        },
        "band_path": {
            "segments": [
                {
                    "start_index": 0,
                    "end_index": 2,
                    "start_label": "GAMMA",
                    "end_label": "X",
                },
                {
                    "start_index": 2,
                    "end_index": 4,
                    "start_label": "X",
                    "end_label": "L",
                },
            ],
            "q_points": np.linspace(0, 0.5, n_q)[:, None] * np.ones(3),
            "distances": np.linspace(0, 1.23456789, n_q),
            "frequencies": np.arange(n_q * n_bands).reshape(n_q, n_bands) / 7,
            "endpoint_indices": endpoint_indices,
            "endpoint_eigenvectors": endpoint_eigenvectors,
        },
        "dos": {"frequencies": [0.0, 1.0], "densities": [0, 1]},
        "thermal_properties": {
            "n_modes": n_bands,  # a one-q-point grid
            "n_modes_excluded": 0,
            "cutoff_frequency": 1e-4,
            "temperatures": [0.0, 300.0],
            "free_energy": [1.0, 0.0],
            "entropy": [0.0, 1.0],
            "heat_capacity": [0.0, 1.0],
        },
    }


def make_mock_response(content: bytes, status_code: int = 200) -> requests.Response:
    """Create a consumed response that streams the given bytes through Requests."""
    response = requests.Response()
    response.status_code = status_code
    response._content = content  # noqa: SLF001
    response._content_consumed = True  # noqa: SLF001
    return response


def patch_model_metadata(
    monkeypatch: pytest.MonkeyPatch,
    model: Model,
    metadata: Mapping[str, Any] | None = None,
    *,
    yaml_path: str | None = None,
) -> None:
    """Patch one member's yaml_path and cached metadata, restored on teardown."""
    if yaml_path is not None:
        original_yaml_path = Model.yaml_path

        def patched_yaml_path(member: Model) -> str:
            """Return the temp YAML for the patched member only."""
            return yaml_path if member is model else original_yaml_path.fget(member)

        monkeypatch.setattr(Model, "yaml_path", property(patched_yaml_path))
    # setitem records the original cache state (incl. absence) for teardown
    monkeypatch.setitem(vars(model), "metadata", dict(metadata or {}))
    if metadata is None:
        monkeypatch.delitem(vars(model), "metadata")
