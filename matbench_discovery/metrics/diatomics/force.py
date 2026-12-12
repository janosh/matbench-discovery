"""Force-based metrics for diatomic curves."""

import numpy as np
from numpy.typing import ArrayLike
from scipy.interpolate import CubicSpline

from matbench_discovery.metrics.diatomics.energy import (
    _common_grid_pair,
    _threshold_diff_signs,
    _validate_diatomic_curve,
)


def calc_force_mae(
    seps_ref: ArrayLike,
    f_ref: ArrayLike,
    seps_pred: ArrayLike,
    f_pred: ArrayLike,
    *,
    interpolate: bool | int = False,
) -> float:
    """Mean absolute error between two force curves: the absolute along-bond error plus
    the absolute off-axis forces of the prediction, averaged over distances and atoms.
    Handles different x-samplings by interpolating to a common grid.

    Dimers are built along x (diatomics.generate_diatomics), so x is the bond component.
    Only that one counts towards the normalization, as a mean over all three would
    report a third of the along-bond error. Off-axis forces are zero by symmetry, so any
    that non-equivariant models predict are errors in full. Those of the reference are
    numerical noise (up to 0.12 eV/Å in PBE, for Gd) and ignored.

    Args:
        seps_ref (ArrayLike): Reference interatomic distances (Å)
        f_ref (ArrayLike): Reference forces of shape
            (n_distances, 2, 3)
        seps_pred (ArrayLike): Predicted interatomic distances (Å)
        f_pred (ArrayLike): Predicted forces of shape
            (n_distances, 2, 3)
        interpolate (bool | int): If False (default), uses the provided points directly.
            If True, uses 100 points for interpolation.
            If an integer, uses that many points for interpolation.

    Returns:
        float: Mean absolute force error between the curves (eV/Å).
    """
    ref, pred = np.asarray(f_ref), np.asarray(f_pred)
    if ref.shape[1:] != (2, 3) or pred.shape[1:] != (2, 3):
        raise ValueError(
            f"forces need shape (n_distances, 2, 3), got {ref.shape} and {pred.shape}"
        )
    _, f_ref, f_pred = _common_grid_pair(
        seps_ref, ref, seps_pred, pred, interpolate=interpolate
    )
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


def calc_force_flips(
    seps: ArrayLike,
    forces: np.ndarray,
    threshold: float = 1e-2,  # 10meV/A threshold as in reference code
) -> float:
    """Calculate number of (unphysical) force direction changes.

    Args:
        seps (ArrayLike): Interatomic distances in Å.
        forces (np.ndarray): Forces of shape (n_distances, n_atoms, 3).
        threshold (float, optional): Forces below this threshold (in eV/Å) are
            considered zero. Defaults to 1e-2 (10 meV/Å).

    Returns:
        float: Number of force direction changes.
    """
    _, forces = _validate_diatomic_curve(seps, forces)

    fs = forces[:, 0, 0].copy()
    fs[np.abs(fs) < threshold] = 0
    fs_sign = np.sign(fs[fs != 0])
    return float(np.sum(np.diff(fs_sign) != 0))


def calc_force_total_variation(seps: ArrayLike, forces: np.ndarray) -> float:
    """Calculate total variation in forces.

    Args:
        seps (ArrayLike): Interatomic distances in Å.
        forces (np.ndarray): Forces of shape (n_distances, n_atoms, 3).

    Returns:
        float: Sum of absolute differences between consecutive force values.
    """
    _, forces = _validate_diatomic_curve(seps, forces)
    forces_x = forces[:, 0, 0]  # x-component of force on first atom
    return float(np.sum(np.abs(np.diff(forces_x))))


def calc_force_jump(seps: ArrayLike, forces: np.ndarray) -> float:
    """Calculate force jump metric as sum of absolute force differences at flip points.

    Args:
        seps (ArrayLike): Interatomic distances in Å.
        forces (np.ndarray): Forces of shape (n_distances, n_atoms, 3).

    Returns:
        float: Sum of absolute force differences at flip points.
    """
    _, forces = _validate_diatomic_curve(seps, forces)
    diffs, _, flips = _threshold_diff_signs(forces[:, 0, 0], threshold=0)
    return float(np.abs(diffs[:-1][flips]).sum() + np.abs(diffs[1:][flips]).sum())
