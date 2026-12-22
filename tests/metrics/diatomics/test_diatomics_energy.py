"""Test diatomic curve metrics calculation functions."""

import re

import numpy as np
import pytest

from matbench_discovery.metrics import diatomics
from matbench_discovery.metrics.diatomics.energy import (
    _threshold_diff_signs,
    calc_energy_diff_flips,
    calc_energy_jump,
    calc_pbe_bond_length_error,
    calc_pbe_energy_mae,
    calc_pbe_vib_freq_error,
    calc_pbe_wall_dist_mae,
    calc_pbe_well_depth_error,
)


@pytest.mark.parametrize(
    "vals, threshold, expected_n_flips, expected_diffs_len",
    [
        # Monotone increasing: no flips
        (np.array([1.0, 2.0, 3.0, 4.0]), 1e-3, 0, 3),
        # Single oscillation: 1 flip (up then down)
        (np.array([1.0, 3.0, 2.0]), 1e-3, 1, 2),
        # Multiple oscillations: 3 flips
        (np.array([1.0, 3.0, 2.0, 4.0, 1.0]), 1e-3, 3, 4),
        # Diffs below threshold get zeroed → no flips
        (np.array([1.0, 1.0004, 1.0002, 1.0006]), 1e-3, 0, 0),
        # Two points: 1 diff, 0 flips
        (np.array([1.0, 2.0]), 1e-3, 0, 1),
    ],
)
def test_threshold_diff_signs(
    vals: np.ndarray, threshold: float, expected_n_flips: int, expected_diffs_len: int
) -> None:
    """Test _threshold_diff_signs with known inputs."""
    diffs, signs, flips = _threshold_diff_signs(vals, threshold)
    assert len(diffs) == expected_diffs_len
    assert len(signs) == expected_diffs_len
    assert int(np.sum(flips)) == expected_n_flips
    # signs should only be -1 or +1 (zeros are filtered)
    if len(signs) > 0:
        assert set(signs.tolist()) <= {-1.0, 1.0}


@pytest.mark.parametrize(
    "energies, expected_flips, expected_jump",
    [
        # Monotone: 0 flips, 0 jump
        (np.array([1.0, 2.0, 3.0, 4.0, 5.0]), 0, 0.0),
        # diffs=[2,-1,2,1], signs=[+,-,+,+], flips at positions 0,1 → 2 flips
        # jump = |diffs[0]|+|diffs[1]| + |diffs[1]|+|diffs[2]| = 2+1+1+2 = 6
        (np.array([1.0, 3.0, 2.0, 4.0, 5.0]), 2, 6.0),
        # diffs=[2,-1,2,-2.5], signs=[+,-,+,-], 3 flips
        # jump = |2|+|1| + |1|+|2| + |2|+|2.5| = 3+3+4.5 = 10.5
        (np.array([0.0, 2.0, 1.0, 3.0, 0.5]), 3, 10.5),
    ],
)
def test_energy_flips_and_jumps_concrete(
    energies: np.ndarray, expected_flips: int, expected_jump: float
) -> None:
    """Test calc_energy_diff_flips and calc_energy_jump with concrete values."""
    seps = np.arange(1, len(energies) + 1, dtype=float)
    assert calc_energy_diff_flips(seps, energies) == expected_flips
    assert calc_energy_jump(seps, energies) == pytest.approx(expected_jump)


def test_pbe_reference_energy_metrics() -> None:
    """PBE-reference metrics on parabolic wells with analytically-known parameters."""
    # 0.05 A grids hit both minima exactly, so bond-length and well-depth errors have
    # closed forms; wall-dist/energy-MAE/vib-freq values are regression pins
    r_ref_eq, e_ref_min, r_ref_max = 1.5, -2, 3.0
    k_pred, r_pred_eq, e_pred_min, r_pred_max = 1.2, 1.6, -1.7, 3.05
    seps_ref = np.linspace(0.5, r_ref_max, 51)
    energies_ref = (seps_ref - r_ref_eq) ** 2 + e_ref_min
    seps_pred = np.linspace(0.55, r_pred_max, 51)
    energies_pred = k_pred * (seps_pred - r_pred_eq) ** 2 + e_pred_min

    assert calc_pbe_wall_dist_mae(
        seps_ref, energies_ref, seps_pred, energies_pred, 1, thresholds_ev=(0.2,)
    ) == pytest.approx(0.139, abs=1e-3)
    assert calc_pbe_energy_mae(
        seps_ref, energies_ref, seps_pred, energies_pred, interpolate=200
    ) == pytest.approx(0.118, abs=0.01)
    assert calc_pbe_bond_length_error(
        seps_ref, energies_ref, seps_pred, energies_pred
    ) == pytest.approx(r_pred_eq - r_ref_eq)
    # well depth D_e = E(r_max) - E_min, so the error is the curvature-scaled
    # difference of squared distances from equilibrium to the last grid point
    expected_well_depth_err = abs(
        k_pred * (r_pred_max - r_pred_eq) ** 2 - (r_ref_max - r_ref_eq) ** 2
    )
    assert calc_pbe_well_depth_error(
        seps_ref, energies_ref, seps_pred, energies_pred
    ) == pytest.approx(expected_well_depth_err, abs=0.01)
    assert calc_pbe_vib_freq_error(
        "H", seps_ref, energies_ref, seps_pred, energies_pred
    ) == pytest.approx(99.1, abs=1)
    # H2 force constant 575.5 N/m (1 eV/A^2 = 16.02176634 N/m) has the experimental
    # harmonic wavenumber 4401.2 cm^-1. A 4x stiffer prediction doubles it, so the
    # error equals it, pinning the SI unit conversions
    seps = np.linspace(0.5, 1.0, 51)
    k_h2 = 575.5 / 16.02176634
    ref_well, pred_well = (0.5 * k * (seps - 0.74) ** 2 for k in (k_h2, 4 * k_h2))
    assert calc_pbe_vib_freq_error(
        "H-H", seps, ref_well, seps, pred_well
    ) == pytest.approx(4401.2, rel=1e-3)


@pytest.mark.parametrize(
    "pred_energies, expected",
    [
        # reference radii are 1.5, 1 and 0.5 A at 10, 20 and 30 eV above the well
        ([0, 10, 20, 30], 0),
        ([0, 20, 20, 30], (0.25 + 0.5) / 3),  # reaches 10 and 20 eV further out
        ([0, 10, 20, 25], 0.5 / 3),  # never reaches 30 eV: wall at zero distance
        ([0, 10, 20, 25, 35], 0.125 / 3),  # reaches it inside the reference's range
        ([0, 10, -50, 30], (1 + 0.5) / 3),  # a hole ends the wall
        ([0, -5, 20, 30], 0.3 / 3),  # a dip shallower than 10 eV doesn't
        ([0, 10, np.nan, 30], (1 + 0.5) / 3),  # nor is it followed past a failure
        ([0, 10, 20, 30, np.nan], 0),  # failures beyond all thresholds don't matter
    ],
)
def test_wall_dist_mae(pred_energies: list[float], expected: float) -> None:
    """Walls count where first reached from the well, and at zero distance if never."""
    seps = np.array([2, 1.5, 1, 0.5, 0.25])
    # energies beyond r_start = 2 A set the well, here at 2 A, on an arbitrary offset
    pred_seps = np.append(seps[: len(pred_energies)], 3)
    energies = np.append(pred_energies, 1) - 7
    error = calc_pbe_wall_dist_mae(
        np.append(seps[:4], 3),
        np.array([0, 10, 20, 30, 1]),
        pred_seps,
        energies,
        2,
        thresholds_ev=(10, 20, 30, 40),  # the reference never reaches 40 eV
    )
    assert error == pytest.approx(expected, abs=1e-12)


def test_wall_dist_mae_unreached_reference() -> None:
    """A reference without any wall gives NaN."""
    seps, flat = np.array([1, 2]), np.zeros(2)
    assert np.isnan(calc_pbe_wall_dist_mae(seps, flat, seps, flat, 1))
    with pytest.raises(ValueError, match="does not reach"):
        calc_pbe_wall_dist_mae(seps, flat, seps + 1, flat, 1)


def test_pbe_reference_metrics_skip_unbound_refs() -> None:
    """Well-based PBE metrics skip unbound reference curves."""
    seps = np.linspace(1, 5, 20)
    flat_energies = np.zeros_like(seps)
    pred_energies = (seps - 2) ** 2
    for metric_func in (calc_pbe_bond_length_error, calc_pbe_well_depth_error):
        assert np.isnan(metric_func(seps, flat_energies, seps, pred_energies))
    assert np.isnan(
        calc_pbe_vib_freq_error("He", seps, flat_energies, seps, pred_energies)
    )
    # A prediction without a well fails where PBE has one.
    assert np.isinf(
        calc_pbe_vib_freq_error("He", seps, pred_energies, seps, flat_energies)
    )


@pytest.mark.parametrize(
    "energies, expected",
    [
        (np.arange(1, 6), 1.0),
        (np.arange(1, 6) ** 2, 1.0),
        (np.ones(5), np.nan),
        (np.array([1, 1, 1.5, 2, 2]), 1.0),
    ],
    ids=["linear", "quadratic", "constant", "step"],
)
def test_tortuosity_simple_cases(energies: np.ndarray, expected: float) -> None:
    """Test tortuosity with simple, easy-to-reason-about cases."""
    dists = np.arange(1, 6)
    result = diatomics.calc_tortuosity(dists, energies)
    assert result == pytest.approx(expected, nan_ok=True)


@pytest.mark.parametrize(
    "xs, ys, match",
    [
        (np.array([1, np.nan, 3, 4, 5]), np.arange(1, 6), "Input contains NaN"),
        (np.arange(1, 6), np.array([1, np.inf, 3, 4, 5]), "Input contains infinite"),
        (np.array([1]), np.array([1]), "Input must have at least 2 points"),
        (np.array([1, 1, 2, 3, 4]), np.arange(1, 6), "xs contains 1 duplicates"),
        # non-adjacent duplicates
        (np.array([1, 3, 2, 1, 4]), np.arange(1, 6), "xs contains 1 duplicates"),
        (np.array([1, 2, 1, 3, 2]), np.arange(1, 6), "xs contains 2 duplicates"),
        (
            np.array([1, 2, 3]),
            np.arange(1, 6),
            re.escape("len(xs_arr)=3 != len(ys_arr)=5"),
        ),
    ],
)
def test_validation_errors(xs: np.ndarray, ys: np.ndarray, match: str) -> None:
    """Test that _validate_diatomic_curve rejects invalid inputs."""
    with pytest.raises(ValueError, match=match):
        calc_energy_jump(xs, ys)


@pytest.mark.parametrize("interpolate", [False, 200])
def test_unsorted_input_accepted(interpolate: bool | int) -> None:
    """An unsorted copy of a curve matches the sorted original exactly (0 MAE)."""
    xs = np.arange(1.0, 6.0)
    ys = (xs - 2.5) ** 2  # nonlinear so a mispaired x/y sort would show up
    perm = [0, 2, 1, 4, 3]
    mae = calc_pbe_energy_mae(xs, ys, xs[perm], ys[perm], interpolate=interpolate)
    assert mae == 0.0  # bit-identical: sorting restores the exact same arrays
