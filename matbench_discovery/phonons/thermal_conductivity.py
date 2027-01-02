"""Low-level phono3py force-constant and thermal-conductivity helpers.

Adapted from https://github.com/MPA2suite/k_SRME/blob/6ff4c867/k_srme/conductivity.py.
All credit to Balázs Póta, Paramvir Ahlawat, Gábor Csányi, Michele Simoncelli. See
https://arxiv.org/abs/2408.00755 for details. High-level orchestration lives in
``matbench_discovery.phonons.pipeline``.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
from ase import Atoms
from phono3py.api_phono3py import Phono3py
from phonopy.structure.atoms import PhonopyAtoms

from matbench_discovery.enums import Key

if TYPE_CHECKING:
    from ase.calculators.calculator import Calculator

    from matbench_discovery.phonons.pipeline import PhononSettings

type BatchForces = Callable[[list[Atoms]], np.ndarray]


def ase_batch_forces(calculator: Calculator) -> BatchForces:
    """Return a batch evaluator calling an ASE calculator on one structure at a time."""

    def evaluate_batch(batch_atoms: list[Atoms]) -> np.ndarray:
        for atoms in batch_atoms:
            atoms.calc = calculator
        return np.asarray([atoms.get_forces() for atoms in batch_atoms])

    return evaluate_batch


def batched_displacement_forces(
    displacements: Sequence[PhonopyAtoms | None],
    evaluate_batch: BatchForces,
    *,
    n_atoms: int,
    batch_size: int = 1,
    max_evaluations: int | None = None,
) -> np.ndarray:
    """Evaluate the non-null displaced supercells, up to max_evaluations of them, in
    batches of batch_size periodic ASE structures, rejecting forces that are not finite
    real numbers of shape (batch length, n_atoms, 3).

    Returns:
        np.ndarray: (len(displacements), n_atoms, 3) forces, zero for null and
            unevaluated displacements.
    """
    entries = [
        (displacement_idx, supercell)
        for displacement_idx, supercell in enumerate(displacements)
        if supercell is not None
    ][:max_evaluations]
    forces = np.zeros((len(displacements), n_atoms, 3))
    for batch_start in range(0, len(entries), batch_size):
        batch = entries[batch_start : batch_start + batch_size]
        batch_atoms = [
            Atoms(cell.symbols, cell=cell.cell, positions=cell.positions, pbc=True)
            for _, cell in batch
        ]
        predicted = np.asarray(evaluate_batch(batch_atoms))
        expected_shape = (len(batch), n_atoms, 3)
        if (
            predicted.shape != expected_shape
            or not np.issubdtype(predicted.dtype, np.number)
            or np.iscomplexobj(predicted)
            or not np.isfinite(predicted).all()
        ):
            raise ValueError(
                f"Invalid displacement forces: shape={predicted.shape}, "
                f"dtype={predicted.dtype}, {expected_shape=}"
            )
        forces[[displacement_idx for displacement_idx, _ in batch]] = predicted
    return forces


def init_phono3py(atoms: Atoms, settings: PhononSettings) -> Phono3py:
    """Initialize Phono3py from a PhononDB structure, whose info holds the supercell
    matrices and q-point mesh, and generate its FC2/FC3 displacements.
    """
    # phono3py truncates fractions and reads a wrong shape as another mesh
    mesh = np.asarray(atoms.info["q_point_mesh"], dtype=float)
    if mesh.shape != (3,) or not all(np.isfinite(mesh) & (mesh >= 1) & (mesh % 1 == 0)):
        raise ValueError(f"q_point_mesh needs 3 positive integers, got {mesh}")
    ph3 = Phono3py(
        PhonopyAtoms(atoms.symbols, cell=atoms.cell, positions=atoms.positions),
        supercell_matrix=atoms.info["fc3_supercell"],
        phonon_supercell_matrix=atoms.info["fc2_supercell"],
        primitive_matrix="auto",
        symprec=settings.symprec,
    )
    ph3.mesh_numbers = mesh.astype(int)
    ph3.generate_displacements(
        distance=settings.displacement_distance, is_plusminus=settings.is_plusminus
    )
    return ph3


def calc_fc2_set(ph3: Phono3py, calculator: Calculator) -> np.ndarray:
    """Evaluate the FC2 displacement forces and assign them to ``ph3.phonon_forces``."""
    force_set = batched_displacement_forces(
        ph3.phonon_supercells_with_displacements,
        ase_batch_forces(calculator),
        n_atoms=len(ph3.phonon_supercell),
    )
    ph3.phonon_forces = force_set
    return force_set


def calc_fc3_set(
    ph3: Phono3py,
    evaluate_batch: BatchForces,
    *,
    batch_size: int = 1,
    max_evaluations: int | None = None,
) -> np.ndarray:
    """Evaluate the FC3 displacement forces and assign them to ``ph3.forces``.

    Only the first max_evaluations non-null displacements are evaluated (the rest
    stay zero to preserve the force-set shape); None evaluates all.
    """
    force_set = batched_displacement_forces(
        ph3.supercells_with_displacements,
        evaluate_batch,
        n_atoms=len(ph3.supercell),
        batch_size=batch_size,
        max_evaluations=max_evaluations,
    )
    ph3.forces = force_set
    return force_set


def calc_fc2_and_freqs(
    ph3: Phono3py, calculator: Calculator
) -> tuple[np.ndarray, np.ndarray]:
    """Fit ph3's symmetrized FC2 to forces from an ASE calculator. Return that force set
    and the (n_bz_grid, n_bands) phonon frequencies on phono3py's BZ grid.
    """
    fc2_set = calc_fc2_set(ph3, calculator)
    ph3.produce_fc2(symmetrize_fc2=True)
    ph3.init_phph_interaction(symmetrize_fc3q=False)
    ph3.run_phonon_solver()
    return fc2_set, ph3.get_phonon_data()[0]


def calc_conductivity(
    ph3: Phono3py, temperatures: Sequence[float]
) -> dict[str, np.ndarray]:
    """Calculate the thermal conductivity at temperatures (K) with isotope and boundary
    scattering, warning if the total mode kappa deviates from the total kappa.
    """
    ph3.init_phph_interaction(symmetrize_fc3q=False)
    ph3.run_thermal_conductivity(
        temperatures=temperatures,
        is_isotope=True,
        # use MS-SMM19 (Wigner transport equation) to include both wave-like
        # coherence (kappa_c) and particle-like (kappa_p) conductivity contributions
        transport_type="MS-SMM19",
        boundary_mfp=1e6,  # μm
    )
    kappa: Any = ph3.thermal_conductivity  # typed as optional, set by the run
    extra = kappa.get_extra_kappa_output()
    mode_kappa_total = calc_mode_kappa_tot(
        extra["mode_kappa_P_RTA"][0],
        extra["mode_kappa_C"][0],
        kappa.mode_heat_capacities,
    )
    kappa_tot_rta, mode_weights = extra["kappa_TOT_RTA"][0], kappa.grid_weights
    mode_kappa_sum = mode_kappa_total.sum(axis=(1, 2)) / np.sum(mode_weights)
    if np.any(np.abs(mode_kappa_sum - kappa_tot_rta) > 1e-6):  # W/mK
        warnings.warn(
            f"Total mode kappa does not sum to total kappa. {mode_kappa_sum=}, "
            f"{kappa_tot_rta=}",
            stacklevel=2,
        )
    return {
        Key.kappa_tot_rta: kappa_tot_rta,
        Key.kappa_p_rta: extra["kappa_P_RTA"][0],
        Key.kappa_c: extra["kappa_C"][0],
        Key.mode_weights: mode_weights,
        Key.q_points: kappa.qpoints,
        Key.ph_freqs: kappa.frequencies,
        Key.mode_kappa_tot_rta: mode_kappa_total,
    }


def calc_mode_kappa_tot(
    mode_kappa_p_rta: np.ndarray,
    mode_kappa_coherence: np.ndarray,
    heat_capacity: np.ndarray,
) -> np.ndarray:
    """Total (particle-like + wave-like) thermal conductivity per phonon mode.

    Args:
        mode_kappa_p_rta (np.ndarray): (T, q-points, bands, xyz) particle-like RTA
        mode_kappa_coherence (np.ndarray): (T, q-points, bands, bands, xyz) coherence
        heat_capacity (np.ndarray): (T, q-points, bands) mode heat capacities

    Returns:
        np.ndarray: (T, q-points, bands, xyz) total mode kappa
    """
    # Summing over the first band credits each mode's heat capacity share to its partner
    # band. Kept because the DFT reference stores no band pairs to recompute it from and
    # totals are unaffected. Crediting the mode itself moves κ_SRME between pairs of
    # models by at most 7e-4 on the 16-26 materials compared, and its mean by 4.5e-5.
    # Temporarily silence divide warnings since we handle NaN values below
    with np.errstate(divide="ignore", invalid="ignore"):
        mode_kappa_c_per_mode = 2 * (  # None equiv to np.newaxis
            (mode_kappa_coherence * heat_capacity[:, :, :, None, None])
            / (heat_capacity[:, :, :, None, None] + heat_capacity[:, :, None, :, None])
        ).sum(axis=2)
    mode_kappa_c_per_mode[np.isnan(mode_kappa_c_per_mode)] = 0
    return mode_kappa_c_per_mode + mode_kappa_p_rta
