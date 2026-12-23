"""Force-based metrics for diatomic curves."""

import numpy as np
from numpy.typing import ArrayLike
from scipy.interpolate import CubicSpline

from matbench_discovery.metrics.diatomics.energy import (
    _common_grid_pair,
    _threshold_diff_flips,
    _validate_diatomic_curve,
)


def calc_force_mae(
    seps_ref: ArrayLike,
    f_ref: ArrayLike,
    seps_pred: ArrayLike,
    f_pred: ArrayLike,
) -> float:
    """Mean absolute error between two force curves: the absolute along-bond error plus
    the absolute off-axis forces of the prediction, averaged over distances and atoms.
    Both are interpolated onto a common grid.

    Dimers are built along x (diatomics.generate_diatomics), so x is the bond component.
    Only that one counts towards the normalization, as a mean over all three would
    report a third of the along-bond error. Off-axis forces are zero by symmetry, so any
    that non-equivariant models predict are errors in full. Those of the reference are
    numerical noise (up to 0.12 eV/Å in PBE, for Gd) and ignored.

    Args:
        seps_ref (ArrayLike): Reference interatomic distances (Å)
        f_ref (ArrayLike): Reference forces of shape (n_distances, 2, 3)
        seps_pred (ArrayLike): Predicted interatomic distances (Å)
        f_pred (ArrayLike): Predicted forces of shape (n_distances, 2, 3)

    Returns:
        float: Mean absolute force error between the curves (eV/Å).
    """
    ref, pred = np.asarray(f_ref), np.asarray(f_pred)
    if ref.shape[1:] != (2, 3) or pred.shape[1:] != (2, 3):
        raise ValueError(
            f"forces need shape (n_distances, 2, 3), got {ref.shape} and {pred.shape}"
        )
    f_ref, f_pred = _common_grid_pair(seps_ref, ref, seps_pred, pred)
    along_bond = np.abs(f_ref[..., 0] - f_pred[..., 0])
    off_axis = np.abs(f_pred[..., 1:]).sum(axis=-1)
    return float(np.mean(along_bond + off_axis))


def calc_force_energy_mismatch(
    seps: ArrayLike, energies: ArrayLike, forces: np.ndarray
) -> float:
    """Mean absolute difference between the along-bond force on the second atom and the
    negative slope of the energy.

    Compares the energy change between neighboring distances with the work done by the
    cubic-splined forces, as that needs no numerical derivative of the energy. It's zero
    for conservative forces up to the spline error, unless the energy jumps, e.g. at a
    cutoff.

    Args:
        seps (ArrayLike): Interatomic distances in Å.
        energies (ArrayLike): Energies in eV.
        forces (np.ndarray): Forces of shape (n_distances, n_atoms, 3).

    Returns:
        float: Sum of the absolute differences over the distance range (eV/Å).
    """
    sorted_seps, energies = _validate_diatomic_curve(seps, energies)
    _, forces = _validate_diatomic_curve(seps, forces)
    work = np.diff(
        CubicSpline(sorted_seps, forces[:, 1, 0]).antiderivative()(sorted_seps)
    )
    mismatch = np.abs(np.diff(energies) + work).sum()
    return float(mismatch / (sorted_seps[-1] - sorted_seps[0]))


def calc_force_flips(seps: ArrayLike, forces: np.ndarray) -> float:
    """Count direction changes of the (n_distances, n_atoms, 3) forces, ignoring those
    below 10 meV/Å as in the reference code.
    """
    _, forces = _validate_diatomic_curve(seps, forces)
    forces_x = forces[:, 0, 0]
    signs = np.sign(forces_x[np.abs(forces_x) >= 1e-2])
    return float(np.sum(np.diff(signs) != 0))


def calc_force_total_variation(seps: ArrayLike, forces: np.ndarray) -> float:
    """Sum the absolute differences (eV/Å) between consecutive along-bond forces."""
    _, forces = _validate_diatomic_curve(seps, forces)
    return float(np.sum(np.abs(np.diff(forces[:, 0, 0]))))


def calc_force_jump(seps: ArrayLike, forces: np.ndarray) -> float:
    """Sum the absolute force differences (eV/Å) on both sides of each sign flip."""
    _, forces = _validate_diatomic_curve(seps, forces)
    diffs, flips = _threshold_diff_flips(forces[:, 0, 0], threshold=0)
    return float(np.abs(diffs[:-1][flips]).sum() + np.abs(diffs[1:][flips]).sum())
