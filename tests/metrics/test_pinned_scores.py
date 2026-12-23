"""Fixed inputs with fixed scores, so changing a scoring constant, window, bin count or
threshold fails. If the change is intended, rescore every model before updating values.
"""

import numpy as np
import pytest

from matbench_discovery.metrics import md as md_metrics
from matbench_discovery.metrics import phonons
from matbench_discovery.metrics.diatomics import (
    DiatomicCurve,
    DiatomicCurves,
    calc_diatomic_metrics,
    diatomic_metric_means,
    find_low_quality_dft_refs,
)
from matbench_discovery.trajectory import Trajectory

DISTANCES = np.geomspace(0.4, 6, 119)  # Å


def make_trajectory(freq_scale: float, pressure_shift: float) -> Trajectory:
    """5 ps of 16 vibrating Cu and O atoms in an 8 Å box, 10 fs apart."""
    rng = np.random.default_rng(seed=0)
    n_frames, n_atoms = 501, 16
    times_ps = np.arange(n_frames)[:, None, None] * 0.01
    sites = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in range(4)])
    freqs = rng.uniform(1, 8, (n_atoms, 3)) * freq_scale
    phases = rng.uniform(0, 2 * np.pi, (n_atoms, 3))
    vibrations = 0.25 * freq_scale * np.sin(2 * np.pi * freqs * times_ps + phases)
    # the start-up transient that scoring crops
    transient = np.exp(-times_ps / 0.3) * rng.normal(0, 0.4, (n_atoms, 3))
    stress = rng.normal(0, 0.01, (n_frames, 6)) + pressure_shift
    stress[:, :3] += 0.02 * np.exp(-times_ps[:, 0] / 0.5)
    return Trajectory(
        atomic_numbers=np.array([29, 8] * (n_atoms // 2)),
        positions=sites * [2.3, 2.3, 2] + 0.5 + vibrations + transient,
        cell=np.tile(np.eye(3) * 8, (n_frames, 1, 1)),
        pbc=np.array([True] * 3),
        stress=stress,
    )


def test_md_scores() -> None:
    """Every per-system MD error and the pressure score of a fixed trajectory pair."""
    scores = md_metrics.evaluate_md_system(
        make_trajectory(1, 0),
        make_trajectory(1.1, 2e-3),
        ref_time_step_fs=10,
        pred_time_step_fs=10,
    )
    assert scores == pytest.approx(
        {
            "equilibration_fs": 1000.0,
            "scored_span_fs": 4000.0,
            "rdf_error": 17.446123,
            "adf_error": 9.8032215,
            "vdos_error": 13.338025,
            "pressure_mae": 0.32043532,
            "pressure_wasserstein": 0.32043532,
            "pressure_error": 23.690773,
        },
        rel=1e-6,
    )


def make_curve(
    depth: float, width: float, bond_len: float, *, noise: float
) -> DiatomicCurve:
    """Morse curve with reproducible noise on its energies and forces."""
    rng = np.random.default_rng(seed=1)
    decay = np.exp(-width * (DISTANCES - bond_len))
    slope = 2 * depth * width * (1 - decay) * decay
    forces = np.zeros((len(DISTANCES), 2, 3))
    forces[:, 0, 0], forces[:, 1, 0] = slope, -slope
    return DiatomicCurve(
        DISTANCES,
        depth * ((1 - decay) ** 2 - 1) + rng.normal(0, noise, len(DISTANCES)),
        forces + rng.normal(0, noise * 10, forces.shape),
    )


def test_diatomic_scores() -> None:
    """Every diatomic metric of two bound elements, and no PBE well metrics for a pair
    just too shallow to count as bound.
    """
    curves = {  # depth (eV), width (1/Å) and bond length (Å) of PBE and the prediction
        "Cu": ((2, 1.5, 2.2), (1.8, 1.4, 2.25)),
        "O": ((0.055, 1.2, 3.2), (0.07, 1.3, 3.1)),  # PBE binds pairs from 0.05 eV
        "Ar": ((0.057, 1.2, 3.8), (0.05, 1.3, 3.7)),
    }
    ref_curves, pred_curves = (
        DiatomicCurves(
            distances=DISTANCES,
            homo_nuclear={
                elem: make_curve(*params[idx], noise=noise)
                for elem, params in curves.items()
            },
        )
        for idx, noise in enumerate((0, 3e-3))
    )
    metrics = calc_diatomic_metrics(ref_curves, pred_curves)
    expected = {
        "Cu": {
            "pbe_wall_dist_mae": 0.042683153,
            "pbe_energy_mae": 0.060414378,
            "pbe_bond_length_error": 0.055434912,
            "pbe_well_depth_error": 0.2109931,
            "pbe_vib_freq_error": 42.594187,
            "tortuosity": 1.0000523,
            "energy_diff_flips": 1.0,
            "energy_jump": 0.031054845,
            "force_flips": 1.0,
            "force_total_variation": 75.604914,
            "force_jump": 1.9909713,
            "force_energy_mismatch": 0.043943035,
            "pbe_force_mae": 0.29151605,
        },
        "O": {
            "pbe_wall_dist_mae": 0.1378919,
            "pbe_energy_mae": 0.13441359,
            "pbe_bond_length_error": 0.10412803,
            "pbe_well_depth_error": 0.011090234,
            "pbe_vib_freq_error": np.nan,
            "tortuosity": 1.0004096,
            "energy_diff_flips": 4.0,
            "energy_jump": 0.038531216,
            "force_flips": 3.0,
            "force_total_variation": 115.65104,
            "force_jump": 1.5478565,
            "force_energy_mismatch": 0.048930353,
            "pbe_force_mae": 0.53738517,
        },
        "Ar": {
            "pbe_wall_dist_mae": 0.044849428,
            "pbe_energy_mae": 0.025619688,
            "pbe_bond_length_error": np.nan,
            "pbe_well_depth_error": np.nan,
            "pbe_vib_freq_error": np.nan,
            "tortuosity": 1.0003111,
            "energy_diff_flips": 5.0,
            "energy_jump": 0.05999958,
            "force_flips": 3.0,
            "force_total_variation": 158.96205,
            "force_jump": 1.219578,
            "force_energy_mismatch": 0.042832511,
            "pbe_force_mae": 0.12314419,
        },
    }
    assert metrics == {
        elem: pytest.approx(scores, rel=1e-6, nan_ok=True)
        for elem, scores in expected.items()
    }
    assert diatomic_metric_means(metrics) == {
        "pbe_wall_dist_mae": 0.07514,
        "pbe_energy_mae": 0.07348,
        "pbe_bond_length_error": 0.07978,
        "pbe_well_depth_error": 0.111,
        "pbe_vib_freq_error": 42.59,
        "tortuosity": 1.0,
        "energy_diff_flips": 3.333,
        "energy_jump": 0.0432,
        "force_flips": 2.333,
        "force_total_variation": 115.7,
        "force_jump": 1.548,
        "force_energy_mismatch": 0.04394,
        "pbe_force_mae": 0.3173,
    }


@pytest.mark.parametrize(
    ("zigzag", "is_low_quality"),
    [  # needs at least 3 sign flips and a total jump of 1.5 eV
        ([0, -0.26, 0, -0.26, 0], True),  # 3 flips, 1.56 eV
        ([0, -0.24, 0, -0.24, 0], False),  # 3 flips, 1.44 eV
        ([0, -0.5, 0, -0.5, -0.5], False),  # 2 flips, 2 eV
    ],
)
def test_reference_quality_gate(zigzag: list[float], *, is_low_quality: bool) -> None:
    """DFT reference curves are only scored against if they're smooth enough."""
    distances = np.linspace(2, 4, len(zigzag))
    curve = DiatomicCurve(distances, zigzag, np.zeros((len(zigzag), 2, 3)))
    curves = DiatomicCurves(distances=distances, homo_nuclear={"Cu": curve})
    assert find_low_quality_dft_refs(curves) == ({"Cu"} if is_low_quality else set())


def test_diffuson_floor() -> None:
    """Conductivity in W/mK below which a prediction is flagged as implausible."""
    kappa_min = phonons.diffuson_kappa_min(np.array([[1, 3, 9]]), None, 0.05)
    assert phonons.DIFFUSON_FLOOR_FRACTION * kappa_min == pytest.approx(
        0.19557071, rel=1e-6
    )
