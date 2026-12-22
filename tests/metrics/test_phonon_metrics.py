"""Tests for thermal conductivity metrics."""

import gzip
import json
import re
from collections.abc import Mapping
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from typing import Any, cast

import numpy as np
import numpy.typing as npt
import pandas as pd
import pytest
from ase import Atoms
from ase.build import bulk
from numpy.testing import assert_allclose

from matbench_discovery import artifact_path, model_yaml
from matbench_discovery.enums import Key, Model
from matbench_discovery.metrics import phonons as phonon_metrics
from matbench_discovery.model_yaml import make_file_ref

_KAPPA_MODEL_DIR = "models/mace/mace-mp-0"
KAPPA_PRED = f"{_KAPPA_MODEL_DIR}/2026-07-01-phonons-kappa-103.json.gz"
KAPPA_FORCE = f"{_KAPPA_MODEL_DIR}/2026-07-01-phonons-kappa-103-forces.h5"
KAPPA_RUN_INFO = f"{_KAPPA_MODEL_DIR}/2026-07-01-phonons-kappa-103-run-info.json"
KAPPA_PRED_EXISTING = f"{_KAPPA_MODEL_DIR}/2025-01-01-phonons-kappa-103.json.gz"
KAPPA_FORCE_NEW = f"{_KAPPA_MODEL_DIR}/2026-07-02-phonons-kappa-103-forces.h5"
_GEO_OPT_FILE = "models/alignn/alignn/2026-07-01-geo-opt-moyo=0.22.0.parquet"
KAPPA_METRICS: dict[str, float | None] = {
    "srme": 0.25,
    "sre": 0.125,
    "srd": -0.05,
    "failure_rate": 0.1,
    "imaginary_mode_rate": 0.05,
    "spectrum_w1": 0.2,
}


@pytest.fixture
def df_pred() -> pd.DataFrame:
    """Mock DataFrame with ML predictions."""
    return pd.DataFrame(
        {
            Key.kappa_tot_rta: [np.diag([1, 2, 3]), 2 * np.eye(3)],
            Key.kappa_tot_avg: [2, 2],  # average of diagonal elements
            Key.mode_kappa_tot_rta: [np.diag([1, 2, 3]), 2 * np.eye(3)],
            Key.mode_weights: [np.array([1]), np.array([1])],
            Key.has_imag_ph_modes: [False, False],
            Key.final_spg_num: [1, 1],
            Key.init_spg_num: [1, 1],
        }
    )


@pytest.fixture
def df_true() -> pd.DataFrame:
    """Mock DataFrame with DFT reference values."""
    return pd.DataFrame(
        {
            Key.kappa_tot_rta: [np.diag([1, 2, 3]), np.diag([2, 2, 2])],
            Key.kappa_tot_avg: [2, 2],
            Key.mode_kappa_tot_rta: [np.diag([1, 2, 3]), 2 * np.eye(3)],
            Key.mode_weights: [np.array([1]), np.array([1])],
        }
    )


@pytest.fixture
def df_minimal() -> pd.DataFrame:
    """Minimal DataFrame with required columns."""
    return pd.DataFrame(
        {
            Key.kappa_tot_rta: [np.eye(3)],
            Key.kappa_tot_avg: [1.0],
            Key.mode_weights: [np.array([1])],
            Key.mode_kappa_tot_rta: [np.eye(3)],
        }
    )


@pytest.fixture
def series_multi_temp() -> pd.Series:
    """Mock Series with multi-temperature data."""
    return pd.Series(
        {
            Key.kappa_tot_avg: np.array([2.0, 1.5, 1.0]),
            Key.kappa_tot_rta: np.array([2 * np.eye(3), 1.5 * np.eye(3), np.eye(3)]),
            Key.mode_kappa_tot_rta: np.array(
                [[2 * np.eye(3)], [1.5 * np.eye(3)], [np.eye(3)]]
            ),
            Key.mode_weights: np.ones(1),
        }
    )


@pytest.mark.parametrize(
    "tensor,expected,description",
    [
        (np.diag([1, 2, 3]), 2, "diagonal tensor"),
        (
            [[1, 0.1, 0], [0.1, 2, 0], [0, 0, 3]],
            2,
            "non-diagonal tensor",
        ),
        (np.zeros((3, 3)), 0, "zero tensor"),
        (-np.diag([1, 2, 3]), -2, "negative tensor"),
        # Voigt 6-vectors [xx, yy, zz, yz, xz, xy] as output by phono3py RTA
        (np.array([1.0, 2, 3, 0.5, 0.5, 0.5]), 2, "Voigt 6-vector"),
        (
            np.array([[1.0, 2, 3, 0, 0, 0], [2, 4, 6, 0, 0, 0]]),
            [2, 4],
            "multi-temperature Voigt",
        ),
        (
            np.array([np.eye(3), 2 * np.eye(3)]),
            [1, 2],
            "multi-temperature tensors",
        ),
        (np.diag([np.nan, 2, 3]), np.nan, "NaN tensor"),
        (np.asarray(None, dtype=float), np.nan, "failed scalar"),
    ],
)
def test_calc_kappa_avg(tensor: object, expected: object, description: str) -> None:
    """Test calculation of average thermal conductivity with various inputs."""
    avg = phonon_metrics.calc_kappa_avg(np.asarray(tensor))
    assert_allclose(avg, np.asarray(expected), rtol=1e-6, err_msg=description)


@pytest.mark.parametrize("n_levels", [5, 11, 101])
def test_weighted_quantiles_uniform_matches_numpy_inverted_cdf(n_levels: int) -> None:
    """Uniform-weight quantiles equal numpy's inverted_cdf method exactly."""
    np_rng = np.random.default_rng(seed=0)
    values = np_rng.normal(size=500)
    levels = np.linspace(0, 1, n_levels)
    result = phonon_metrics.weighted_quantiles(values, None, levels)
    expected = np.quantile(values, levels, method="inverted_cdf")
    assert_allclose(result, expected, rtol=0, atol=0)  # bit-identical


def test_weighted_quantiles_integer_weights_equal_repetition() -> None:
    """Integer weights are equivalent to repeating samples that many times."""
    values = np.array([0.0, 1.0, 2.0, 4.0, 8.0, 16.0])
    weights = np.array([0.0, 1.0, 3.0, 2.0, 1.0, 0.0])
    repeated = np.repeat(values, weights.astype(int))
    levels = np.linspace(0, 1, 29)
    result = phonon_metrics.weighted_quantiles(values, weights, levels)
    expected = phonon_metrics.weighted_quantiles(repeated, None, levels)
    assert_allclose(result, expected, rtol=0, atol=0)  # bit-identical


def test_weighted_quantiles_drops_nans_and_rejects_empty() -> None:
    """NaN values are dropped with their weights; all-NaN input raises."""
    values = np.array([1.0, np.nan, 3.0])
    weights = np.array([1.0, 100.0, 1.0])
    levels = np.array([0.0, 0.75, 1.0])
    result = phonon_metrics.weighted_quantiles(values, weights, levels)
    # NaN (and its weight 100) dropped -> remaining CDF is [0.5, 1.0]
    assert_allclose(result, [1.0, 3.0, 3.0], rtol=0, atol=0)
    with pytest.raises(ValueError, match="no finite values"):
        phonon_metrics.weighted_quantiles(np.array([np.nan]), None, levels)
    with pytest.raises(ValueError, match="!="):
        phonon_metrics.weighted_quantiles(values, np.ones(2), levels)


@pytest.mark.parametrize(
    "weights,levels,match",
    [
        (np.array([0.0, 0.0, 0.0]), np.array([0.5]), "all zero"),
        (np.array([1.0, -1.0, 1.0]), np.array([0.5]), "non-negative"),
        (np.array([1.0, np.nan, 1.0]), np.array([0.5]), "NaN, inf"),
        (np.array([1.0, 1.0, 1.0]), np.array([-0.1]), r"\[0, 1\]"),
        (np.array([1.0, 1.0, 1.0]), np.array([1.1]), r"\[0, 1\]"),
        (np.array([1.0, 1.0, 1.0]), np.array([np.nan]), r"\[0, 1\]"),
    ],
)
def test_weighted_quantiles_rejects_invalid_weights_and_levels(
    weights: npt.NDArray[np.float64], levels: npt.NDArray[np.float64], match: str
) -> None:
    """Invalid weights and quantile levels raise instead of producing endpoints."""
    with pytest.raises(ValueError, match=match):
        phonon_metrics.weighted_quantiles(np.array([1.0, 2.0, 3.0]), weights, levels)


@pytest.mark.parametrize(
    ("weights", "expected_len"),
    [([1.0, 2.0, 1.0, 1.0], 12), (None, None), ([1.0, 3.0], None)],
)
def test_mode_weights_for_freqs(
    weights: list[float] | None, expected_len: int | None
) -> None:
    """q-point weights repeat per mode iff their length matches the q-point axis."""
    n_modes = 3
    ph_freqs = np.ones((4, n_modes))
    q_weights = None if weights is None else np.array(weights)
    result = phonon_metrics.mode_weights_for_freqs(ph_freqs, q_weights)
    if expected_len is None:
        assert result is None
    else:
        assert result is not None
        assert weights is not None
        assert len(result) == expected_len
        assert_allclose(result[:n_modes], weights[0], rtol=0, atol=0)


@pytest.mark.parametrize(
    ("spg_num", "lattice", "mesh"),
    [
        (225, 2.9 * (np.ones((3, 3)) - np.eye(3)), [8, 8, 8]),
        (186, [[3.1, 0, 0], [-1.55, 1.55 * 3**0.5, 0], [0, 0, 5.2]], [6, 6, 4]),
    ],
)
def test_drop_repeated_q_points(
    spg_num: int,
    lattice: npt.ArrayLike,
    mesh: list[int],
    df_pred: pd.DataFrame,
    df_true: pd.DataFrame,
) -> None:
    """Zone-boundary points that a file repeats count once, other files stay as is."""
    from phono3py.phonon.grid import BZGrid

    def frequencies(addresses: npt.NDArray[np.int64]) -> npt.NDArray[np.float64]:
        """Two bands with the reciprocal lattice's periodicity."""
        phases = 2 * np.pi * addresses / mesh
        return np.stack([np.cos(phases).sum(1), np.sin(phases) @ [1, 2, 3]], axis=1)

    # BZGrid takes the reciprocal basis vectors in columns
    grid = BZGrid(mesh, lattice=np.asarray(lattice))
    n_mesh = int(np.prod(mesh))
    assert len(grid.addresses) > n_mesh
    reference = pd.Series({"q_mesh": mesh, Key.init_spg_num: spg_num}, name="mp-1")
    ir_weights = np.array([n_mesh - 1, 1])
    expected = frequencies(np.stack(np.unravel_index(range(n_mesh), mesh), axis=1))
    stored_freqs = frequencies(grid.addresses)
    # materials that failed after the harmonic step have no weights
    for stored, weights in (
        (stored_freqs, ir_weights),
        (stored_freqs, None),
        (expected, ir_weights),
    ):
        row = pd.Series({Key.ph_freqs: stored, "weights": weights}, name="mp-1")
        unique = np.asarray(phonon_metrics.drop_repeated_q_points(row, reference))
        for band_idx in range(2):
            assert_allclose(
                np.sort(unique[:, band_idx]),
                np.sort(expected[:, band_idx]),
                rtol=0,
                atol=1e-12,
            )
    # scoring applies it to every material
    df_pred[Key.ph_freqs] = [stored_freqs] * len(df_pred)
    df_true["q_mesh"] = [mesh] * len(df_true)
    df_true[Key.init_spg_num] = spg_num
    df_out = phonon_metrics.calc_kappa_metrics_per_material(df_pred, df_true)
    assert df_out[Key.ph_freqs].map(len).tolist() == [n_mesh] * len(df_pred)

    row[Key.ph_freqs] = frequencies(grid.addresses[:-1])
    with pytest.raises(ValueError, match=r"mp-1: .* q-points fit neither"):
        phonon_metrics.drop_repeated_q_points(row, reference)


def test_mode_weights_reject_incomplete_mesh() -> None:
    """Weights standing for more mesh points than there are frequencies are invalid."""
    with pytest.raises(ValueError, match="2 weights for 4 q-points"):
        phonon_metrics.mode_weights_for_freqs(np.ones((4, 3)), np.array([1.0, 4.0]))


@pytest.mark.parametrize(
    ("overrides", "series_srme", "censored"),
    [
        # imaginary modes and broken symmetry are censored at the DataFrame level,
        # so the per-material series SRME of the otherwise exact prediction is 0
        ({Key.has_imag_ph_modes: True}, 0, True),
        # flag columns with missing values deserialize as float: 1.0 must still count
        ({Key.has_imag_ph_modes: 1.0}, 0, True),
        # the flag and the space groups can each report a change the other misses
        ({Key.final_spg_num: 2, "broken_symmetry": False}, 0, True),
        ({"broken_symmetry": True}, 0, True),
        # invalid totals: NaN per material, censored to 2 at the DataFrame level
        ({Key.kappa_tot_avg: np.nan}, np.nan, True),
        ({Key.kappa_tot_avg: np.inf}, np.nan, True),
        ({Key.kappa_tot_avg: -1}, np.nan, True),
        # zero predicted kappa is a valid exact-2 score, not a censored failure, even
        # if round-off in the reference total puts it above 2
        (
            {Key.kappa_tot_avg: 0, Key.mode_kappa_tot_rta: np.zeros((3, 3))},
            2,
            False,
        ),
    ],
)
def test_calc_kappa_srme_invalid_predictions_score_two(
    df_pred: pd.DataFrame,
    df_true: pd.DataFrame,
    overrides: dict[str, object],
    series_srme: float,
    censored: bool,
) -> None:
    """Imaginary modes, broken symmetry, invalid and zero kappa get maximum SRME."""
    modified = df_pred.copy()
    for column, value in overrides.items():
        modified[column] = modified.get(column, pd.Series(dtype=object)).astype(object)
        modified.at[0, column] = value  # noqa: PD008 (.loc broadcasts arrays)
    reference = df_true.copy()
    reference[Key.kappa_tot_avg] = 2 - 1e-10  # as far off its mode sum as PhononDB's
    scores = phonon_metrics.calc_kappa_srme_per_material(modified, reference).loc[0]
    assert (scores[Key.srme], scores[phonon_metrics.SRME_CENSORED]) == (2, censored)
    series_srmes = phonon_metrics.calc_kappa_srme(modified.loc[0], reference.loc[0])
    np.testing.assert_equal(series_srmes, [series_srme])


def test_calc_kappa_srme_single_material() -> None:
    """Single-material SRME falls back to mode_kappa_tot_rta."""
    ml_data = pd.Series(
        {
            Key.kappa_tot_avg: np.array([2.0]),
            Key.kappa_tot_rta: 2 * np.eye(3),
            Key.mode_kappa_tot_rta: 2 * np.eye(3),
            Key.mode_weights: np.array([1.0]),
        }
    )
    dft_data = ml_data.copy()

    # non-finite mode_kappa_tot_avg falls back to mode_kappa_tot_rta
    ml_data[Key.mode_kappa_tot_avg] = dft_data[Key.mode_kappa_tot_avg] = np.nan
    assert phonon_metrics.calc_kappa_srme(ml_data, dft_data)[0] == 0


def test_calc_kappa_metrics_with_different_values(
    df_pred: pd.DataFrame, df_true: pd.DataFrame
) -> None:
    """Per-material SRD/SRE/SRME compare predicted tensors with reference scalars."""
    df_pred_copy = df_pred.copy()
    df_pred_copy[Key.kappa_tot_rta] = [2 * np.diag([1, 2, 3]), 4 * np.eye(3)]
    df_pred_copy[Key.mode_kappa_tot_rta] = [2 * np.diag([1, 2, 3]), 4 * np.eye(3)]

    df_out = phonon_metrics.calc_kappa_metrics_per_material(df_pred_copy, df_true)
    pd.testing.assert_index_equal(df_out.index, df_pred.index)
    assert set(df_out) == {
        Key.sre,
        Key.srme,
        Key.final_spg_num,
        Key.has_imag_ph_modes,
        Key.init_spg_num,
        Key.kappa_tot_avg,
        Key.kappa_tot_rta,
        Key.mode_kappa_tot_rta,
        Key.mode_weights,
        Key.srd,
        phonon_metrics.SRME_CENSORED,
        phonon_metrics.BROKEN_SYMMETRY,
        Key.true_kappa_tot_avg,
    }
    # kappa_tot_avg is recomputed from the tensors: 4 vs reference 2 for both rows
    assert_allclose(df_out[Key.srd], [2 / 3, 2 / 3], rtol=1e-12)
    assert_allclose(df_out[Key.sre], [2 / 3, 2 / 3], rtol=1e-12)
    assert_allclose(df_out[Key.srme], [2 / 3, 2 / 3], rtol=1e-12)
    assert df_out[phonon_metrics.SRME_CENSORED].tolist() == [False, False]
    assert df_out[phonon_metrics.BROKEN_SYMMETRY].tolist() == [False, False]

    # A stored conductivity earns no credit if the predicted phonons are unphysical.
    df_pred_copy[Key.has_imag_ph_modes] = [True, False]
    df_out = phonon_metrics.calc_kappa_metrics_per_material(df_pred_copy, df_true)
    assert_allclose(df_out[Key.srd], [-2, 2 / 3], rtol=1e-12)
    assert_allclose(df_out[Key.sre], [2, 2 / 3], rtol=1e-12)


@pytest.mark.parametrize(
    ("overrides", "match"),
    [
        ({Key.mode_weights: None}, "mode_weights are missing"),
        ({Key.mode_weights: np.zeros(1)}, "mode_weights are missing"),
        # weights repeated per band would shrink the error threefold
        ({Key.mode_weights: np.ones(3)}, "not the total"),
        ({Key.mode_kappa_tot_rta: None}, "no finite mode_kappa_tot_avg"),
        ({Key.mode_kappa_tot_rta: np.ones((2, 3, 3))}, r"q-points, bands\) \(2,\)"),
        ({Key.kappa_tot_avg: np.ones(2)}, r"temperatures \(2,\)"),
    ],
)
def test_calc_kappa_srme_rejects_unscorable_conductivity(
    df_pred: pd.DataFrame,
    df_true: pd.DataFrame,
    overrides: dict[str, object],
    match: str,
) -> None:
    """A file with unusable mode data must fail, not score the maximum error, unless
    the material is censored anyway or its calculation failed.
    """
    df_bad = df_pred.assign(**{key: [val] * 2 for key, val in overrides.items()})
    with pytest.raises(ValueError, match=f"0: .*{match}"):
        phonon_metrics.calc_kappa_srme_per_material(df_bad, df_true)
    for failed in ({Key.has_imag_ph_modes: True}, {Key.kappa_tot_avg: np.nan}):
        scores = phonon_metrics.calc_kappa_srme_per_material(
            df_bad.assign(**failed), df_true
        )
        assert scores[Key.srme].tolist() == [2, 2]
        assert scores[phonon_metrics.SRME_CENSORED].all()


@pytest.mark.parametrize(
    ("column", "value", "match"),
    [
        ("broken_symmetry", "False", "0: non-boolean broken_symmetry"),
        ("broken_symmetry", [False], "0: non-boolean broken_symmetry"),
        (Key.final_spg_num, 0, "0: invalid space group 0"),
        (Key.init_spg_num, "225", "0: invalid space group '225'"),
        (Key.kappa_tot_rta, 5.0, "Expected kappa of shape"),
    ],
)
def test_calc_kappa_metrics_rejects_malformed_inputs(
    df_pred: pd.DataFrame, df_true: pd.DataFrame, column: str, value: object, match: str
) -> None:
    """Malformed symmetry data and conductivities raise, not score as failures."""
    with pytest.raises(ValueError, match=match):
        phonon_metrics.calc_kappa_metrics_per_material(
            df_pred.assign(**{column: [value] * 2}), df_true
        )


def test_calc_kappa_srme_temperature_dependence(series_multi_temp: pd.Series) -> None:
    """Test SRME calculation with temperature-dependent conductivities."""
    ml_data = series_multi_temp.copy()
    dft_data = series_multi_temp.copy()
    assert list(phonon_metrics.calc_kappa_srme(ml_data, dft_data)) == [0, 0, 0]
    # Make DFT values half of ML predictions without mutating shared arrays.
    dft_data[Key.kappa_tot_avg] = ml_data[Key.kappa_tot_avg] / 2
    dft_data[Key.kappa_tot_rta] = ml_data[Key.kappa_tot_rta] / 2
    dft_data[Key.mode_kappa_tot_rta] = ml_data[Key.mode_kappa_tot_rta] / 2

    kappa_srmes = phonon_metrics.calc_kappa_srme(ml_data, dft_data)
    assert list(kappa_srmes) == pytest.approx([2 / 3, 2 / 3, 2 / 3])

    # Dataframe metrics reject ambiguous multi-temperature rows.
    ml_data[Key.has_imag_ph_modes] = False
    ml_data[Key.final_spg_num] = 1
    ml_data[Key.init_spg_num] = 1

    with pytest.raises(ValueError, match="Reference kappa"):
        phonon_metrics.calc_kappa_metrics_per_material(
            pd.DataFrame([ml_data]), pd.DataFrame([dft_data])
        )


@pytest.mark.parametrize("invalid_value", [np.nan, np.inf, -1.0])
def test_calc_kappa_srme_rejects_invalid_reference(invalid_value: float) -> None:
    """Invalid reference totals abort scoring instead of penalizing a model."""
    prediction = pd.Series(
        {
            Key.kappa_tot_avg: np.array([1.0]),
            Key.mode_kappa_tot_rta: np.eye(3),
            Key.mode_weights: np.ones(3),
        }
    )
    reference = prediction.copy()
    reference[Key.kappa_tot_avg] = np.array([invalid_value])
    with pytest.raises(ValueError, match="Reference kappa totals"):
        phonon_metrics.calc_kappa_srme(prediction, reference)
    if np.isnan(invalid_value):
        reference[Key.kappa_tot_avg] = np.array([1.0])
        reference[Key.mode_kappa_tot_rta] = np.full((3, 3), np.nan)
        prediction[Key.has_imag_ph_modes] = True
        with pytest.raises(ValueError, match="Reference mode"):
            phonon_metrics.calc_kappa_srme_per_material(
                pd.DataFrame([prediction]), pd.DataFrame([reference])
            )
        prediction[Key.kappa_tot_avg] = np.array([np.nan])
        with pytest.raises(ValueError, match="Reference mode"):
            phonon_metrics.calc_kappa_srme(prediction, reference)


@pytest.mark.parametrize(
    ("reference_spg", "broken"),
    [(225, [False, True, None]), (None, [None, None, None])],
)
def test_calc_kappa_srme_per_material_missing_spacegroups(
    df_minimal: pd.DataFrame, reference_spg: int | None, broken: list[bool | None]
) -> None:
    """Missing initial space groups come from the reference. Without both numbers the
    symmetry check can't run, which must not read as passed.
    """
    df_true = pd.concat([df_minimal] * 3, ignore_index=True)
    df_pred = df_true.assign(**{Key.final_spg_num: [225, 186, None]})
    df_true[Key.init_spg_num] = reference_spg
    scores = phonon_metrics.calc_kappa_srme_per_material(df_pred, df_true)
    assert scores[phonon_metrics.BROKEN_SYMMETRY].tolist() == broken
    assert scores[Key.srme].tolist() == [2 if changed else 0 for changed in broken]


@pytest.mark.parametrize("imag_modes_dtype", ["object", "float64", "boolean"])
def test_calc_kappa_metrics_returns_all_aggregate_metrics(
    monkeypatch: pytest.MonkeyPatch, imag_modes_dtype: str
) -> None:
    """Aggregate scoring includes signed bias, failures, imaginary modes, and W1."""
    from matbench_discovery import phonons

    material_ids = ["mp-1", "mp-2", "mp-3"]
    failed_tensor = np.full((3, 3), np.nan)
    reference = pd.DataFrame(
        {
            Key.kappa_tot_rta: [np.eye(3)] * 3,
            Key.kappa_tot_avg: [1.0] * 3,
            Key.mode_kappa_tot_rta: [np.eye(3)] * 3,
            Key.mode_weights: [np.ones(1)] * 3,
            Key.ph_freqs: [np.array([[0.0, 1.0, 2.0]])] * 3,
        },
        index=material_ids,
    )
    predictions = pd.DataFrame(
        {
            Key.kappa_tot_rta: [
                np.eye(3),
                3 * np.eye(3),
                failed_tensor,
            ],
            Key.mode_kappa_tot_rta: [
                np.eye(3),
                3 * np.eye(3),
                failed_tensor,
            ],
            Key.mode_weights: [np.ones(1)] * 3,
            Key.has_imag_ph_modes: pd.array(
                [False, False, True], dtype=imag_modes_dtype
            ),
            Key.final_spg_num: [1, 1, 1],
            Key.init_spg_num: [1, 1, 1],
            Key.ph_freqs: [
                np.array([[0.0, 1.0, 2.0]]),
                np.array([[1.0, 2.0, 3.0]]),
                np.array([[np.nan, 1.0, 2.0]]),
            ],
        },
        index=material_ids,
    )

    def read_reference(_path: str) -> pd.DataFrame:
        """Return the fixed three-material reference frame."""
        return reference

    monkeypatch.setattr(phonons, "read_kappa_json", read_reference)
    metrics = phonon_metrics.calc_kappa_metrics(predictions)

    assert metrics == pytest.approx(
        {
            "srme": 1.0,
            "sre": 1.0,
            "srd": -1 / 3,
            "failure_rate": 1 / 3,
            "imaginary_mode_rate": 1 / 3,
            "spectrum_w1": 2 / 3,  # exact, off by 1 and failed: mean |ω_ref| = 1
        }
    )
    # Only a failed calculation without a usable spectrum may omit its flag.
    incomplete = predictions.copy()
    incomplete[Key.has_imag_ph_modes] = pd.array(
        [False, None, True], dtype=imag_modes_dtype
    )
    with pytest.raises(ValueError, match="missing has_imag_ph_modes"):
        phonon_metrics.calc_kappa_metrics(incomplete)
    incomplete[Key.has_imag_ph_modes] = pd.array(
        [False, True, None], dtype=imag_modes_dtype
    )
    assert phonon_metrics.calc_kappa_metrics(incomplete)["imaginary_mode_rate"] == 0.5
    for columns, valid_data in (
        ([Key.ph_freqs], np.ones((1, 3))),
        ([Key.kappa_tot_rta, Key.mode_kappa_tot_rta], np.eye(3)),
    ):
        with pytest.raises(ValueError, match="missing has_imag_ph_modes"):
            phonon_metrics.calc_kappa_metrics(
                incomplete.assign(**dict.fromkeys(columns, [valid_data] * 3))
            )
    # an absent imaginary-mode column or all-missing flags must fail loud, not
    # score a 0% rate
    with pytest.raises(KeyError, match="has_imag_ph_modes"):
        phonon_metrics.calc_kappa_metrics(
            predictions.drop(columns=[Key.has_imag_ph_modes])
        )
    with pytest.raises(ValueError, match="no material has a has_imag_ph_modes flag"):
        phonon_metrics.calc_kappa_metrics(
            predictions.assign(
                **{Key.has_imag_ph_modes: pd.array([None] * 3, dtype=imag_modes_dtype)}
            )
        )
    # truthy non-booleans like 2 or "False" must not silently count as stable
    # mixed str and float bad values are listed, not a TypeError from sorting them
    for bad_flags, listed in (
        ([2.0, 0.0, 1.0], "['2.0']"),
        (["False", True, False], "[\"'False'\"]"),
        (["x", 2.0, True], "[\"'x'\", '2.0']"),
    ):
        with pytest.raises(ValueError, match=re.escape(f"has_imag_ph_modes {listed}")):
            phonon_metrics.calc_kappa_metrics(
                predictions.assign(**{Key.has_imag_ph_modes: bad_flags})
            )
    # a file that leaves out the spectra of computed phonons is incomplete, not failed
    with pytest.raises(ValueError, match="mp-1: missing ph_freqs"):
        phonon_metrics.calc_kappa_metrics(
            predictions.assign(**{Key.ph_freqs: [None] * len(predictions)})
        )
    # a material that failed before the harmonic step has neither flag nor spectrum
    failed_early = incomplete.assign(
        **{Key.ph_freqs: [*predictions[Key.ph_freqs][:2], None]}
    )
    # unless a rerun has its spectrum, here off by 0.5 for one of 3 modes
    rerun = pd.Series({Key.ph_freqs: [[0.0, 1.0, 2.5]], "weights": [1]})
    for rerun_spectra, expected_w1 in ((None, 2 / 3), ({"mp-3": rerun}, 7 / 18)):
        failed_metrics = phonon_metrics.calc_kappa_metrics(failed_early, rerun_spectra)
        assert failed_metrics["spectrum_w1"] == pytest.approx(expected_w1, abs=1e-4)
        # mp-2 has imaginary modes here and mp-3 still failed for kappa
        assert failed_metrics["srme"] == pytest.approx(4 / 3)
    for key in (Key.kappa_tot_rta, Key.mode_kappa_tot_rta):
        predictions[key] = [failed_tensor] * len(predictions)
    predictions[Key.has_imag_ph_modes] = True
    failed_metrics = phonon_metrics.calc_kappa_metrics(predictions)
    assert failed_metrics["srd"] == -2
    assert failed_metrics["sre"] == 2
    assert failed_metrics["failure_rate"] == 1
    assert failed_metrics["imaginary_mode_rate"] == 1


@pytest.mark.parametrize(
    ("prediction", "reference", "expected"),
    [
        # missing, malformed, or non-finite predicted spectra score like zero
        # frequencies: (1 * 1 + 3 * |-5|) / 4
        *(
            (
                {Key.ph_freqs: freqs},
                {Key.ph_freqs: [[1.0], [-5.0]], "weights": [1, 3]},
                4,
            )
            for freqs in (None, [], [np.nan], [[np.nan, 1.0]], [[0.0]])
        ),
        # malformed q-point weights fall back to a uniform spectrum comparison
        *(
            (
                {Key.ph_freqs: [[0.0, 1.0]], "weights": q_weights},
                {Key.ph_freqs: [[0.0, 1.0]]},
                0,
            )
            for q_weights in (["bad"], [np.nan], [-1.0], [0.0])
        ),
    ],
)
def test_phonon_spectrum_w1_unusable_inputs(
    prediction: dict[str, object], reference: dict[str, object], expected: float
) -> None:
    """Unusable spectra score like zeros; invalid q-point weights count as uniform."""
    w1_dist = phonon_metrics.phonon_spectrum_w1(
        pd.Series(prediction), pd.Series(reference)
    )
    assert w1_dist == pytest.approx(expected)
    with pytest.raises(ValueError, match="reference has no usable phonon spectrum"):
        phonon_metrics.phonon_spectrum_w1(pd.Series(prediction), pd.Series({}))


K_B = 1.380649e-23  # J/K


@pytest.mark.parametrize("atom_density", [0.02, 0.05, 0.1])
def test_diffuson_kappa_min_classical_limit(atom_density: float) -> None:
    """At high T each mode has C = k_B, giving kappa_min = 2 n^(1/3) k_B f_THz 1e12."""
    freqs = np.full((2, 6), 1.5)  # THz, 2 atoms per primitive cell
    kappa_min = phonon_metrics.diffuson_kappa_min(
        freqs, None, atom_density, temperature=1e7
    )
    # (1/V) sum_modes k_B omega a^2 / (3 pi) with V = n_prim / n, a = n^(-1/3)
    expected = (atom_density * 1e30) ** (1 / 3) * K_B * 2 * 1.5e12
    assert_allclose(kappa_min, expected, rtol=1e-9)


def test_diffuson_kappa_min_weights_and_soft_modes() -> None:
    """q-point weights equal repeated q-points; imaginary modes carry no heat."""
    kappa_min = partial(phonon_metrics.diffuson_kappa_min, atom_density=0.05)
    weighted = kappa_min(np.array([[1, 2, 3], [4, 5, 6]]), np.array([3, 1]))
    repeated = kappa_min(np.array([[1, 2, 3]] * 3 + [[4, 5, 6]]), None)
    assert_allclose(weighted, repeated, rtol=1e-12)
    assert kappa_min(np.array([[-2, 0, 3]]), None) == kappa_min(
        np.array([[0, 0, 3]]), None
    )
    # quantum heat capacities lower the floor at low T
    flat = np.full((1, 3), 5)
    assert kappa_min(flat, None, temperature=50) < kappa_min(flat, None)


@pytest.mark.parametrize(
    ("freqs", "atom_density", "match"),
    [
        ([1, 2, 3], 0.05, "expected"),
        ([[1, 2]], 0.05, "expected"),
        ([[1, 2, 3]], 0, "atom_density"),
        ([[1, 2, 3]], np.nan, "atom_density"),
    ],
)
def test_diffuson_kappa_min_rejects_bad_input(
    freqs: npt.ArrayLike, atom_density: float, match: str
) -> None:
    """Malformed spectra or non-positive densities raise."""
    with pytest.raises(ValueError, match=match):
        phonon_metrics.diffuson_kappa_min(np.array(freqs), None, atom_density)


@pytest.mark.parametrize(
    "spacegroup_num", [225, None, np.nan, 0, 231, 1.5, True, "bad"]
)
def test_kappa_analysis_canonical_spacegroups(spacegroup_num: object) -> None:
    """Analysis reads valid initial space groups and rejects unplottable ones."""
    from scripts.site_payloads.kappa_103_analysis import canonical_spacegroup_numbers

    df_reference = pd.DataFrame({Key.init_spg_num: [spacegroup_num]}, index=["mp-1"])
    if spacegroup_num == 225:
        assert canonical_spacegroup_numbers(df_reference, ["mp-1"]) == [225]
        return
    with pytest.raises(ValueError, match=r"Invalid canonical space-group.*mp-1"):
        canonical_spacegroup_numbers(df_reference, ["mp-1"])


def test_kappa_analysis_symmetry_from_q_point_weights(
    df_pred: pd.DataFrame, df_true: pd.DataFrame, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Unrecorded symmetry comes from q-point weights, which a shifted atom changes."""
    from scripts.site_payloads import kappa_103_analysis

    rocksalt = bulk("NaCl", "rocksalt", a=5.6, cubic=True)
    rocksalt.info["q_point_mesh"] = [5, 5, 5]
    shifted = rocksalt.copy()
    shifted.positions[0, 0] += 1e-3
    weights = kappa_103_analysis.q_point_weights(rocksalt)
    assert weights.sum() == 5**3
    assert len(kappa_103_analysis.q_point_weights(shifted)) > len(weights)

    df_pred = df_pred.drop(columns=Key.final_spg_num).set_axis(["mp-1", "mp-2"])
    df_true = df_true.set_axis(df_pred.index)
    df_pred[Key.ph_freqs] = df_true[Key.ph_freqs] = [np.array([[0.0, 1.0, 2.0]])] * 2
    args = (Model["mace_mp_0"], __file__, df_pred, df_true, [*df_pred.index])
    structures = dict.fromkeys(df_pred.index, rocksalt)
    recorded = df_pred.loc["mp-1", Key.mode_weights]
    monkeypatch.setattr(kappa_103_analysis, "q_point_weights", lambda _: recorded)
    payload = kappa_103_analysis.model_payload(*args, structures)
    assert payload["broken_sym"] == [False, False]
    monkeypatch.setattr(kappa_103_analysis, "q_point_weights", lambda _: recorded[:-1])
    with pytest.raises(ValueError, match="mp-1: relaxation changed the symmetry"):
        kappa_103_analysis.model_payload(*args, structures)
    df_pred[Key.has_imag_ph_modes] = True  # already scored worst, so only recorded
    payload = kappa_103_analysis.model_payload(*args, structures)
    assert payload["broken_sym"] == [True, True]


def test_kappa_analysis_uses_shared_spectrum_helpers(
    df_pred: pd.DataFrame,
    df_true: pd.DataFrame,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The analysis payload reports the canonical metric's spectrum W1 per material."""
    from scripts.site_payloads.kappa_103_analysis import model_payload

    material_ids = ["mp-1", "mp-2"]
    df_pred = df_pred.set_axis(material_ids)
    df_true = df_true.set_axis(material_ids)
    df_pred[Key.ph_freqs] = [
        np.array([[0.0, 1.0, 2.0]]),
        np.array([[0.5, 1.0, 2.0]]),
    ]
    df_true[Key.ph_freqs] = [np.array([[0.0, 1.0, 2.0]])] * len(material_ids)
    atom_densities = {"mp-1": 0.05, "mp-2": 0.08}
    structures = {
        mat_id: Atoms("H", cell=[1, 1, 1 / density], pbc=True)
        for mat_id, density in atom_densities.items()
    }
    payload = model_payload(
        Model["mace_mp_0"], __file__, df_pred, df_true, material_ids, structures
    )
    # floor uses each model's own spectrum and the material's atom density
    expected_floor = [
        phonon_metrics.diffuson_kappa_min(
            df_pred.loc[mat_id, Key.ph_freqs], None, atom_densities[mat_id]
        )
        for mat_id in material_ids
    ]
    assert payload["kappa_min"] == pytest.approx(expected_floor, abs=5e-5)
    assert payload["below_floor"] == [
        kappa < phonon_metrics.DIFFUSON_FLOOR_FRACTION * floor
        for kappa, floor in zip(payload["kappa_ml"], payload["kappa_min"], strict=True)
    ]

    expected_w1 = [
        phonon_metrics.phonon_spectrum_w1(df_pred.loc[mat_id], df_true.loc[mat_id])
        for mat_id in material_ids
    ]
    assert expected_w1 == pytest.approx([0, 0.5 / 3])  # one of 3 modes shifted 0.5
    assert payload["srme_censored"] == [False, False]
    assert payload["freq_w1"] == pytest.approx(expected_w1, abs=5e-5)
    assert payload["freq_w1_mean"] == pytest.approx(np.mean([0, 0.5 / 3]), abs=1e-4)
    (input_artifact,) = payload["input_artifacts"]
    assert input_artifact["role"] == "kappa_predictions"

    # without spectra, mp-1 takes the rerun's and mp-2, which failed there too, counts
    # as zeros. A rerun of a material with its own spectrum is ignored
    mesh = {"frequencies": [[0.0, 1.0, 2.6]], "weights": [1]}
    sidecar_path = tmp_path / "phonons.json.gz"
    records = [{"material_id": "mp-1", "mesh": mesh}, {"material_id": "mp-2"}]
    sidecar_path.write_bytes(gzip.compress(json.dumps(records).encode()))
    monkeypatch.setattr(Model, "kappa_103_phonon_path", str(sidecar_path))
    assert phonon_metrics.load_rerun_spectra(Model["mace_mp_0"], df_pred) == {}
    df_pred[Key.ph_freqs] = None
    payload = model_payload(
        Model["mace_mp_0"], __file__, df_pred, df_true, material_ids, structures
    )
    assert payload["freq_w1"] == [0.2, None]
    assert payload["freq_w1_mean"] == pytest.approx((0.2 + 1) / 2)
    assert payload["kappa_min"] == [None, None]  # floors need the kappa run's spectrum
    assert payload["freq_pairs"]["ml"][-1] == 2.6
    roles = [artifact["role"] for artifact in payload["input_artifacts"]]
    assert roles == ["harmonic_phonons", "kappa_predictions"]


def test_calc_kappa_metrics_rejects_duplicate_ids(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Duplicate prediction IDs cannot silently receive extra metric weight."""
    from matbench_discovery import phonons

    def read_reference(_path: str) -> pd.DataFrame:
        """Return a two-material reference frame."""
        return pd.DataFrame(index=["mp-1", "mp-2"])

    monkeypatch.setattr(phonons, "read_kappa_json", read_reference)
    with pytest.raises(ValueError, match="duplicate material IDs"):
        phonon_metrics.calc_kappa_metrics(pd.DataFrame(index=["mp-1", "mp-1"]))


def kappa_yaml_model(tmp_path: Path, kappa_103: Mapping[str, object]) -> Model:
    """Model stub whose temp YAML holds the given metrics.phonons.kappa_103."""
    yaml_path = f"{tmp_path}/model.yml"
    with open(yaml_path, mode="w", encoding="utf-8") as file:
        doc = {"metrics": {"phonons": {"kappa_103": kappa_103}}}
        model_yaml.round_trip_yaml.dump(doc, file)
    return cast("Model", SimpleNamespace(yaml_path=yaml_path, name="test_model"))


def read_kappa_103(model: Model) -> dict[str, Any]:
    """Read back a model YAML's metrics.phonons.kappa_103."""
    with open(model.yaml_path, encoding="utf-8") as file:
        return model_yaml.round_trip_yaml.load(file)["metrics"]["phonons"]["kappa_103"]


KAPPA_YAML_METRICS = {
    "κ_SRME": 0.25,
    "κ_SRE": 0.125,
    "κ_SRD": -0.05,
    "κ_failure_rate": 0.1,
    "imaginary_mode_rate": 0.05,
    "spectrum_w1": 0.2,
}
AUTHOR_COST = {
    "cost": {"source": "author_reported", "hardware": "A100", "run_time_sec": 28459}
}
OLD_SIDECARS = {
    "force_file": {"name": KAPPA_FORCE, "url": "https://example.com/old-forces.gz"},
    "run_info_file": {"name": KAPPA_RUN_INFO, "url": "https://example.com/old.json"},
}
NEW_PRED_URL = "https://figshare.com/files/new-prediction"
# flat artifact run metadata and the YAML cost mapping it yields
RUN_METADATA = {"cost_source": "runner", "hardware": "H200", "run_time_sec": 12.5}
RUN_COST = {"cost": {"source": "runner", "hardware": "H200", "run_time_sec": 12.5}}


@pytest.mark.parametrize(
    ("initial_metrics", "update_kwargs", "expected"),
    [
        pytest.param(
            {
                "pred_file": {
                    "name": KAPPA_PRED_EXISTING,
                    "url": "https://figshare.com/files/existing",
                },
                "analysis_file": {"name": _GEO_OPT_FILE},
                "force_file": OLD_SIDECARS["force_file"],
            },
            {
                "metrics": KAPPA_METRICS | {"srme": 0.1234, "spectrum_w1": 0.5},
                "force_file_path": KAPPA_FORCE_NEW,
            },
            {
                **KAPPA_YAML_METRICS,
                "κ_SRME": 0.1234,
                "spectrum_w1": 0.5,
                "pred_file": make_file_ref(
                    KAPPA_PRED_EXISTING, url="https://figshare.com/files/existing"
                ),
                "analysis_file": make_file_ref(_GEO_OPT_FILE),
                # a changed sidecar path invalidates its old URL
                "force_file": make_file_ref(KAPPA_FORCE_NEW),
            },
            id="recompute-keeps-artifacts-and-clears-changed-sidecar-url",
        ),
        pytest.param(
            {
                "κ_SRME": 1.0,
                "pred_file": {"name": KAPPA_PRED, "url": "https://example.com/old.gz"},
                **OLD_SIDECARS,
            },
            {
                "run_metadata": RUN_METADATA | {"pred_file_url": NEW_PRED_URL},
                "force_file_path": KAPPA_FORCE,
                "run_info_path": KAPPA_RUN_INFO,
                "replace_pred_file": True,
            },
            {
                **KAPPA_YAML_METRICS,
                **RUN_COST,
                # replaced runs take the run's URL and drop old sidecar URLs even
                # when their paths are unchanged
                "pred_file": make_file_ref(KAPPA_PRED, url=NEW_PRED_URL),
                "force_file": make_file_ref(KAPPA_FORCE),
                "run_info_file": make_file_ref(KAPPA_RUN_INFO),
            },
            id="replace-round-trips-provenance",
        ),
        pytest.param(
            {"κ_SRME": 1.0, **OLD_SIDECARS, **RUN_COST},
            {"replace_pred_file": True},
            {**KAPPA_YAML_METRICS, "pred_file": make_file_ref(KAPPA_PRED)},
            id="replace-clears-stale-sidecars-and-cost",
        ),
        pytest.param(
            # BAM-style author-reported kappa cost survives metric recomputes and
            # new runs whose run_metadata records no cost
            {"κ_SRME": 1.0, "pred_file": {"name": KAPPA_PRED}, **AUTHOR_COST},
            {"run_metadata": {}},
            {**KAPPA_YAML_METRICS, **AUTHOR_COST, "pred_file": {"name": KAPPA_PRED}},
            id="author-reported-cost-kept",
        ),
    ],
)
def test_write_metrics_to_yaml(
    artifact_cache: Path,
    initial_metrics: dict[str, object],
    update_kwargs: dict[str, Any],
    expected: dict[str, object],
) -> None:
    """Kappa YAML writes preserve, replace and invalidate artifact metadata."""
    model = kappa_yaml_model(artifact_cache, initial_metrics)
    # writers get local cache paths and record their models/... artifact names
    kwargs: dict[str, Any] = {
        key: artifact_path(val) if key.endswith("_path") else val
        for key, val in update_kwargs.items()
    }
    metrics = kwargs.pop("metrics", KAPPA_METRICS)
    pred_path = artifact_path(KAPPA_PRED)
    written = phonon_metrics.write_metrics_to_yaml(model, metrics, pred_path, **kwargs)
    assert read_kappa_103(model) == expected == written

    # paths outside the cache's models/ dir never land in the YAML
    with pytest.raises(ValueError, match="must be inside"):
        phonon_metrics.write_metrics_to_yaml(model, metrics, KAPPA_PRED, **kwargs)
    assert read_kappa_103(model) == expected


def test_write_harmonic_to_yaml(artifact_cache: Path) -> None:
    """Harmonic-only reruns land in kappa_103.harmonic with their own cost/refs."""
    phonon_path, run_info_path, force_path = (
        f"{_KAPPA_MODEL_DIR}/harmonic/2026-09-05-phonons-kappa-103-{name}"
        for name in ("phonons.json.gz", "run-info.json", "forces.h5")
    )
    conductivity_run = {
        "pred_file": {"name": KAPPA_PRED, "url": "https://example.com/pred.gz"},
        **AUTHOR_COST,  # the conductivity run's own cost
        **KAPPA_YAML_METRICS,
    }
    initial = conductivity_run | {
        "phonon_file": {"name": phonon_path},
        "force_file": OLD_SIDECARS["force_file"],
    }
    model = kappa_yaml_model(artifact_cache, initial)

    write = partial(
        phonon_metrics.write_harmonic_to_yaml,
        model,
        phonon_file_path=artifact_path(phonon_path),
        run_info_path=artifact_path(run_info_path),
    )
    refs = {
        "phonon_file": {"name": phonon_path},
        "run_info_file": {"name": run_info_path},
    }
    harmonic = write(
        run_metadata=RUN_METADATA | {"n_structures": 103},
        force_file_path=artifact_path(force_path),
    )
    assert harmonic == refs | {"force_file": {"name": force_path}, **RUN_COST}
    assert read_kappa_103(model) == conductivity_run | {"harmonic": harmonic}

    # a same-name rerun is new content: old url/md5 and cost (tag) never carry over
    uploaded = {"name": phonon_path, "url": "https://example.com/old", "md5": "0" * 32}
    model_yaml.update_yaml_file(
        model.yaml_path,
        "metrics.phonons.kappa_103.harmonic",
        {"phonon_file": uploaded, "cost": {"source": "salvaged"}},
    )
    rerun = RUN_METADATA | {"run_time_sec": 99.0}
    assert write(run_metadata=rerun) == refs | {
        "cost": {**RUN_COST["cost"], "run_time_sec": 99.0}
    }
    with pytest.raises(ValueError, match="records no cost"):
        write(run_metadata={"n_structures": 103})
