"""Tests for discovery classification and regression metrics."""

from pathlib import Path
from types import SimpleNamespace
from typing import cast

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import (
    classification_report,
    mean_absolute_error,
    mean_squared_error,
    r2_score,
)

from matbench_discovery.data import load_discovery_predictions
from matbench_discovery.enums import Key, Model, TestSubset
from matbench_discovery.metrics.discovery import (
    calc_discovery_metrics,
    classify_stable,
    pred_hull_dist,
    prepare_model_predictions,
    stable_metrics,
    write_all_metrics_to_yaml,
)
from tests.utils import import_repo_script, patch_model_metadata

df_full_discovery_metrics = pd.DataFrame.from_dict(
    {
        model.key: full_test_set
        for model in Model.active()
        if (
            full_test_set := (model.metrics.get("discovery") or {}).get("full_test_set")
        )
    },
    orient="index",
)
full_discovery_model_keys = set(df_full_discovery_metrics.index)


def test_prepare_model_predictions_masks_rounds_and_aligns() -> None:
    """Discovery preparation applies one canonical cleaning convention."""
    material_ids = pd.Index(["wbm-1", "wbm-2"])
    df_reference = pd.DataFrame(
        {
            Key.e_form_dft: [0.0004, 0.0],
            Key.each_true: [0.1004, 0.2],
            Key.uniq_proto: [True, False],
        },
        index=material_ids,
    )
    model_preds = pd.Series([6.0, 0.1236], index=material_ids[::-1])

    rounded_reference, cleaned_preds = prepare_model_predictions(
        df_reference, model_preds
    )

    assert rounded_reference[Key.each_true].tolist() == [0.1, 0.2]
    assert cleaned_preds.loc["wbm-1"] == pytest.approx(0.124)
    assert pd.isna(cleaned_preds.loc["wbm-2"])
    assert rounded_reference.index.equals(material_ids)
    assert rounded_reference[Key.uniq_proto].tolist() == [True, False]

    # a reference row without a prediction is a missing prediction, not an error
    _, partial_preds = prepare_model_predictions(df_reference, model_preds.iloc[1:])
    assert partial_preds.isna().tolist() == [False, True]

    # IDs outside the reference raise at every public entry point: prepare used to
    # reindex them away, turning foreign predictions into all-missing ones
    foreign_preds = pd.Series([0.1], index=pd.Index(["wbm-3"]))
    duplicate_preds = pd.Series([0.1, 0.2], index=pd.Index(["wbm-1", "wbm-1"]))
    for score in (prepare_model_predictions, calc_discovery_metrics):
        with pytest.raises(
            ValueError, match=r"1 material IDs not in the reference: \['wbm-3'\]"
        ):
            score(df_reference, foreign_preds)
        with pytest.raises(ValueError, match=r"1 duplicate material IDs: \['wbm-1'\]"):
            score(df_reference, duplicate_preds)
        # a duplicated reference row would count twice even with matching predictions
        df_dup_ref = df_reference.iloc[[0, 0, 1]]
        with pytest.raises(ValueError, match=r"reference index .* duplicate"):
            score(df_dup_ref, pd.Series([0.1, 0.1, 0.2], index=df_dup_ref.index))
    with pytest.raises(ValueError, match="must be nonnegative"):
        prepare_model_predictions(df_reference, model_preds, max_error_threshold=np.nan)
    # NaN would turn True under astype(bool) and enter the unique-prototype subset
    with pytest.raises(ValueError, match="unique_prototype column has missing values"):
        calc_discovery_metrics(
            df_reference.assign(**{Key.uniq_proto: [True, None]}), model_preds
        )


@pytest.mark.parametrize(
    "stability_threshold, expected",
    [(-0.1, (2, 4, 3, 1)), (0, (2, 4, 3, 1)), (0.1, (4, 3, 2, 1))],
)
def test_classify_stable(
    stability_threshold: float,
    expected: tuple[int, int, int, int],
    df_float: pd.DataFrame,
) -> None:
    """Classification returns aligned boolean masks with expected counts."""
    classifications = classify_stable(
        each_true=df_float.A,
        each_pred=df_float.B,
        stability_threshold=stability_threshold,
    )
    assert all(
        classification.index.equals(df_float.index)
        for classification in classifications
    )
    assert all(classification.dtype == bool for classification in classifications)
    assert tuple(map(sum, classifications)) == expected

    # Series pair by index label in any order, unlabeled inputs by position
    labeled_true = df_float.A.set_axis([f"wbm-{idx}" for idx in df_float.index])
    labeled_pred = df_float.B.set_axis(labeled_true.index)
    for each_true, each_pred in (
        (labeled_true, labeled_pred.iloc[::-1]),
        (labeled_true, df_float.B.to_numpy()),
        (df_float.A.tolist(), labeled_pred),
    ):
        relabeled = classify_stable(
            each_true, each_pred, stability_threshold=stability_threshold
        )
        for classification, mask in zip(classifications, relabeled, strict=True):
            assert mask.index.equals(labeled_true.index)
            assert mask.tolist() == classification.tolist()


def test_classify_stable_rejects_nan_threshold() -> None:
    """A NaN stability threshold is invalid."""
    with pytest.raises(ValueError, match="stability_threshold must be a real number"):
        classify_stable([-0.1, 0.0, 0.1], [-0.1, 0.0, 0.1], stability_threshold=np.nan)


@pytest.mark.parametrize(
    ("each_true", "each_pred", "expected"),
    [
        ([-0.1, 0.0, 0.1, np.nan, None], [-0.1, 0.0, 0.1, 0.2, -0.2], (2, 0, 0, 1)),
        (
            np.array([-0.1, 0.0, 0.1, np.nan]),
            np.array([-0.1, 0.0, 0.1, 0.2]),
            (2, 0, 0, 1),
        ),
        # missing predictions count as unstable
        ([0.0, -0.1], [None, 0.1], (0, 2, 0, 0)),
        (np.array([0.0, -0.1]), np.array([np.nan, -0.2]), (1, 1, 0, 0)),
    ],
    ids=["nullable-truth", "numpy", "nullable-predictions", "numpy-nan-prediction"],
)
def test_classify_stable_nullable_inputs(
    each_true: list[float | None] | np.ndarray,
    each_pred: list[float | None] | np.ndarray,
    expected: tuple[int, int, int, int],
) -> None:
    """Classification supports nullable list and NumPy inputs."""
    result = classify_stable(each_true, each_pred, stability_threshold=0.0)
    assert tuple(map(sum, result)) == expected


@pytest.mark.parametrize(
    ("each_true", "each_pred", "expected"),
    [
        (
            [0.1, 0.2, 0.3],
            [-0.1, -0.2, -0.3],
            (0.0, np.nan, np.nan, np.nan, 0, 3, 0, 0),
        ),
        (
            [-0.1, -0.2, -0.3],
            [0.1, 0.2, 0.3],
            (np.nan, 0.0, np.nan, np.nan, 0, 0, 0, 3),
        ),
    ],
    ids=["no-actual-stable", "no-actual-unstable"],
)
def test_stable_metrics_zero_class(
    each_true: list[float],
    each_pred: list[float],
    expected: tuple[float, ...],
) -> None:
    """Metrics handle absent stable or unstable classes."""
    metrics = stable_metrics(each_true, each_pred, stability_threshold=0.0)
    metric_keys = ("Precision", "Recall", "DAF", "F1", "TP", "FP", "TN", "FN")
    assert tuple(metrics[key] for key in metric_keys) == pytest.approx(
        expected, nan_ok=True
    )


@pytest.mark.parametrize(
    ("pred_index", "match"),
    [
        (["b", "c", "d"], r"index labels differ, 2 in only one: \['a', 'd'\]"),
        (["a", "a", "b"], r"each_pred has duplicate labels \['a'\]"),
    ],
    ids=["different-labels", "duplicate-labels"],
)
def test_stable_metrics_rejects_unalignable_series(
    pred_index: list[str], match: str
) -> None:
    """Series that can't be paired by label raise instead of pairing by position."""
    each_true = pd.Series([-0.1, 0.2, 0.3], index=["a", "b", "c"])
    each_pred = pd.Series([-0.1, 0.2, 0.3], index=pred_index)
    for metric_func in (stable_metrics, classify_stable):
        with pytest.raises(ValueError, match=match):
            metric_func(each_true, each_pred)


def test_stable_metrics_regression_edge_cases() -> None:
    """Regression metrics handle one or no valid pairs."""
    assert np.isnan(stable_metrics([0.1], [0.2], stability_threshold=0.0)["R2"])
    all_nan_metrics = stable_metrics(
        [np.nan, np.nan], [np.nan, np.nan], stability_threshold=0.0
    )
    assert all(np.isnan(all_nan_metrics[key]) for key in ["MAE", "RMSE", "R2"])


def test_stable_metrics_nan_handling() -> None:
    """Missing predictions count as unstable; regression metrics skip them."""
    true_values = np.array([-1, 1, 0.1, -0.5, 0.5])
    pred_values = np.array([-1, 1, -0.1, np.nan, np.nan])
    metrics = stable_metrics(true_values, pred_values)
    confusion = ("TP", "FP", "TN", "FN")
    assert tuple(metrics[key] for key in confusion) == (1, 1, 2, 1)
    assert metrics["MAE"] == pytest.approx(0.2 / 3, rel=1e-12)

    nullable_metrics = stable_metrics(
        [0.0, None, -0.1], [0.0, 0.1, None], stability_threshold=0.0
    )
    assert nullable_metrics["FN"] == 1
    assert nullable_metrics["MAE"] == 0


def test_stable_metrics_nullable_series() -> None:
    """Missing truths are excluded and missing predictions count as unstable."""
    each_true = pd.Series([-0.1, 0.1, None, -0.2, 0.2], dtype="Float64")
    each_pred = pd.Series([None, None, -0.1, -0.1, -0.1], dtype="Float64")
    # a raw NaN in a nullable column (unmasked) is not pd.NA and isna() misses it
    raw_nan_values = each_true.to_numpy(dtype=float, na_value=np.nan)
    each_true_raw_nan = pd.Series(
        pd.arrays.FloatingArray(raw_nan_values, np.zeros(5, dtype=bool))
    )

    for truths in (each_true, each_true_raw_nan, each_true.astype(float)):
        metrics = stable_metrics(truths, each_pred)
        counts = tuple(metrics[key] for key in ("TP", "FP", "TN", "FN"))
        assert counts == (1, 1, 1, 1)
        assert all(type(count) is int for count in counts)
        assert metrics["MAE"] == pytest.approx(0.2)


def test_stable_metrics_matches_sklearn() -> None:
    """Classification and regression metrics match sklearn."""
    np_rng = np.random.default_rng(seed=0)
    true_values, pred_values = np_rng.normal(size=(2, 100))
    metrics = stable_metrics(true_values, pred_values)
    sklearn_report = classification_report(
        true_values > 0, pred_values > 0, output_dict=True
    )
    expected = {
        "Precision": sklearn_report["False"]["precision"],
        "Recall": sklearn_report["False"]["recall"],
        "F1": sklearn_report["False"]["f1-score"],
        "Accuracy": sklearn_report["accuracy"],
        "MAE": mean_absolute_error(true_values, pred_values),
        "RMSE": mean_squared_error(true_values, pred_values) ** 0.5,
        "R2": r2_score(true_values, pred_values),
    }
    assert {key: metrics[key] for key in expected} == pytest.approx(expected)

    # Series pair by index label in any order, unlabeled inputs by position. Truths
    # keep their order, so every sum runs in the same order: bit-identical metrics
    true_series = pd.Series(true_values, index=[f"wbm-{idx}" for idx in range(100)])
    pred_series = pd.Series(pred_values, index=true_series.index)
    for each_true, each_pred in (
        (true_series, pred_series.sample(frac=1, random_state=0)),
        (true_series, pred_values),
        (true_values.tolist(), pred_series),
    ):
        assert stable_metrics(each_true, each_pred) == metrics


def test_discovery_metrics_match_manual_calculation_and_round_trip(
    tmp_path: Path,
) -> None:
    """Per-subset metrics and their YAML round-trip preserve eval-script semantics."""
    material_ids = pd.Index([f"wbm-{idx}" for idx in range(6)])
    df_test = pd.DataFrame(
        {
            Key.each_true: [-0.2, -0.1, 0.1, 0.2, -0.05, 0.3],
            Key.e_form_dft: [-1.0, -0.9, -0.8, -0.7, -0.6, -0.5],
            Key.uniq_proto: [True, True, False, True, True, False],
        },
        index=material_ids,
    )
    # NaNs in both a uniq-proto and a non-uniq-proto row give distinct missing counts
    model_preds = pd.Series(
        [-1.1, -0.7, np.nan, -0.6, np.nan, -0.4], index=material_ids
    )
    metrics_by_subset = calc_discovery_metrics(df_test, model_preds)
    each_pred = df_test[Key.each_true] + model_preds - df_test[Key.e_form_dft]

    assert set(metrics_by_subset) == set(TestSubset)
    uniq_proto_idx = df_test.index[df_test[Key.uniq_proto]]
    uniq_prevalence = (df_test.loc[uniq_proto_idx, Key.each_true] <= 0).mean()
    for subset, subset_idx in (
        (TestSubset.full_test_set, material_ids),
        (TestSubset.uniq_protos, uniq_proto_idx),
    ):
        expected = stable_metrics(
            df_test.loc[subset_idx, Key.each_true],
            each_pred.loc[subset_idx],
        )
        if subset != TestSubset.full_test_set:
            expected["DAF"] = expected["Precision"] / uniq_prevalence
        assert metrics_by_subset[subset] == pytest.approx(expected, nan_ok=True)

    # an explicit prevalence (e.g. from unrounded WBM hull distances) overrides the
    # denominator derived from the possibly-rounded reference frame
    overridden = calc_discovery_metrics(df_test, model_preds, uniq_proto_prevalence=0.5)
    uniq_proto_metrics = overridden[TestSubset.uniq_protos]
    assert uniq_proto_metrics["DAF"] == pytest.approx(
        uniq_proto_metrics["Precision"] / 0.5
    )

    # a missing truth is in no class, so it also leaves the default DAF denominator:
    # the 3 remaining unique prototypes are all stable (prevalence 1, not 3/4)
    df_nan_truth = df_test.copy()
    df_nan_truth.loc["wbm-3", Key.each_true] = np.nan
    for df_missing_truth in (df_nan_truth, df_nan_truth.convert_dtypes()):
        nan_truth_metrics = calc_discovery_metrics(df_missing_truth, model_preds)
        assert nan_truth_metrics[TestSubset.uniq_protos]["DAF"] == 1
        assert nan_truth_metrics[TestSubset.uniq_protos]["Precision"] == 1

    # a recompute replaces subset blocks wholesale, dropping keys no longer emitted
    test_yaml = tmp_path / "test_model.yml"
    test_yaml.write_text(
        "metrics:\n  discovery:\n    unique_prototypes: {TPR: 0.2, F1: 0.1}\n",
        encoding="utf-8",
    )
    mock_model = cast("Model", SimpleNamespace(yaml_path=str(test_yaml)))
    written = write_all_metrics_to_yaml(
        mock_model, metrics_by_subset, df_test, model_preds
    )
    assert written[TestSubset.full_test_set][str(Key.missing_preds)] == 2
    assert written[TestSubset.uniq_protos][str(Key.missing_preds)] == 1
    yaml_text = test_yaml.read_text(encoding="utf-8")
    assert "TPR:" not in yaml_text
    assert "Recall:" in yaml_text
    assert "full_test_set:" in yaml_text
    # counts are written as integers, never floats like "TP: 12.0"
    assert all(type(written[subset]["TP"]) is int for subset in written)
    assert ".0 # count" not in yaml_text


def test_df_discovery_metrics() -> None:
    """Discovery metrics stored in model YAML files are complete and valid."""
    assert {model.key for model in Model.active()} == full_discovery_model_keys
    assert df_full_discovery_metrics.MAE.between(0, 0.2).all()
    assert df_full_discovery_metrics.R2.between(-1.5, 1).all()
    assert df_full_discovery_metrics.RMSE.between(0, 0.3).all()
    assert df_full_discovery_metrics.isna().sum().sum() == 0, "NaNs in metrics"


@pytest.mark.parametrize(
    ("lifecycle", "metrics", "exit_code", "reason"),
    [
        ("active", {}, 0, "incomplete discovery metrics"),
        ("pending", {}, 0, "incomplete discovery metrics"),
        (
            "pending",
            {"discovery": {"pred_file": {"name": "x"}}},
            1,
            "lifecycle pending",
        ),
    ],
)
def test_discovery_eval_skips_incomplete_cli_model(
    lifecycle: str,
    metrics: dict[str, object],
    exit_code: int,
    reason: str,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Named models without predictions are skipped; inactive ones with them fail."""
    from matbench_discovery import data

    eval_discovery = import_repo_script("eval_discovery", "scripts/evals/discovery.py")
    model = Model["alignn"]
    metadata = {"model_name": "Fake Net", "lifecycle": lifecycle, "metrics": metrics}
    patch_model_metadata(monkeypatch, model, metadata)
    monkeypatch.setattr(eval_discovery.cli_args, "models", [model])
    monkeypatch.setattr(eval_discovery, "is_full_model_run", lambda: False)

    def fail_load(**_kwargs: object) -> None:
        """Fail if the eval loads WBM predictions for an all-incomplete selection."""
        raise AssertionError("load_df_wbm_with_preds must not be called")

    monkeypatch.setattr(data, "load_df_wbm_with_preds", fail_load)

    assert eval_discovery.main() == exit_code
    stdout = capsys.readouterr().out
    assert f"Skipping Fake Net: {reason}" in stdout
    assert "Processing" not in stdout


def test_discovery_prediction_frames(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Full-roster frames round, align hull energies, and match metric float order."""
    material_ids = pd.Index(["wbm-2-1", "wbm-1-1", "wbm-3-1", "wbm-4-1"])
    raw = pd.DataFrame(
        {
            Key.e_form_dft: [-1.0004, -0.5, 0.0, -0.063],
            Key.each_true: [-0.1004, 0.2, 0.0, -0.074],
            **dict.fromkeys(full_discovery_model_keys, (-1.1254, -0.25, np.nan, 0.011)),
        },
        index=material_ids,
    )
    raw.loc[material_ids[0], Model["mace_mpa_0"].key] = np.nan

    def load_predictions(*, models: list[Model], subset: object = None) -> pd.DataFrame:
        """Exercise real roster selection without loading gigabytes to check shapes."""
        assert {model.key for model in models} == full_discovery_model_keys
        assert subset is None
        return raw.copy()

    monkeypatch.setattr(
        "matbench_discovery.preds.load_df_wbm_with_preds", load_predictions
    )
    df_preds, df_each_pred, df_each_err = load_discovery_predictions()
    assert set(df_each_pred) == set(df_each_err) == full_discovery_model_keys
    for frame in (df_preds, df_each_pred, df_each_err):
        pd.testing.assert_index_equal(frame.index, material_ids)
    rounded = raw.round(3)
    pd.testing.assert_frame_equal(df_preds, rounded, check_exact=True)
    for model_key in full_discovery_model_keys:
        # bit-identical to metrics' each_true + pred - e_form: the last row is exactly
        # 0.0 (stable) in that order but 3.5e-18 (unstable) as pred+(each_true-e_form)
        expected_each_pred = (
            rounded[Key.each_true] + rounded[model_key] - rounded[Key.e_form_dft]
        )
        np.testing.assert_array_equal(df_each_pred[model_key], expected_each_pred)
        missing = model_key == Model["mace_mpa_0"].key
        # one f64 subtraction near unity: fewer than five eps
        np.testing.assert_allclose(
            df_each_err[model_key],
            [np.nan if missing else -0.125, 0.25, np.nan, 0.074],
            rtol=0,
            atol=1e-15,
        )
    assert df_each_pred.iloc[-1].eq(0).all()

    # pred_hull_dist pairs by label: reordered references give the same values in the
    # predictions' row order, other label sets raise instead of a NaN-padded union
    model_key = Model["mace_mpa_0"].key
    each_true, e_form_dft = rounded[Key.each_true], rounded[Key.e_form_dft]
    for preds in (rounded[model_key], rounded[[model_key]]):
        reordered = pred_hull_dist(preds, each_true[::-1], e_form_dft.sort_index())
        pd.testing.assert_index_equal(reordered.index, material_ids)
        np.testing.assert_array_equal(
            reordered.to_numpy().ravel(), df_each_pred[model_key]
        )
        for label, bad_refs in (
            ("each_true", (each_true.iloc[1:], e_form_dft)),
            ("each_true", (each_true.rename({"wbm-2-1": "foo"}), e_form_dft)),
            ("e_form_dft", (each_true, pd.concat([e_form_dft, e_form_dft.iloc[:1]]))),
        ):
            with pytest.raises(ValueError, match=f"e_form_pred and {label} index labe"):
                pred_hull_dist(preds, *bad_refs)
        duplicated = pd.concat([preds, preds.iloc[:1]])
        with pytest.raises(ValueError, match=r"duplicate labels \['wbm-2-1'\]"):
            pred_hull_dist(duplicated, each_true, e_form_dft)


def test_discovery_eval_scores_unrounded_predictions(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The eval script scores the same unrounded values as the discovery runner."""
    from matbench_discovery import data, preds

    eval_discovery = import_repo_script("eval_discovery", "scripts/evals/discovery.py")
    model = Model["mace_mp_0"]
    # 4.0105 - -0.9895 is exactly 5 eV/atom (kept), but 5.001 > 5 after rounding both
    raw = pd.DataFrame(
        {
            Key.e_form_dft: [-0.9895, -0.5004],
            Key.each_true: [0.1004, 0.2],
            Key.uniq_proto: [True, False],
            model.key: [4.0105, -0.4996],
        },
        index=pd.Index(["wbm-1-1", "wbm-1-2"], name=Key.mat_id),
    )
    assert raw[model.key].iloc[0] - raw[Key.e_form_dft].iloc[0] == 5
    scored: list[tuple[pd.DataFrame, pd.Series]] = []  # (df_wbm, model_preds)
    for module in (data, preds):  # preds: the rounded loader the script used to call
        monkeypatch.setattr(
            module, "load_df_wbm_with_preds", lambda **_kwargs: raw.copy()
        )
    monkeypatch.setattr(eval_discovery, "complete_models", lambda: [model])
    monkeypatch.setattr(eval_discovery.cli_args, "models", [model])
    monkeypatch.setattr(
        eval_discovery,
        "write_discovery_metrics",
        lambda _model, *frames: scored.append(frames) or {},
    )
    assert eval_discovery.main() == 0
    ((df_scored, preds_scored),) = scored
    pd.testing.assert_frame_equal(df_scored, raw, check_exact=True)
    pd.testing.assert_series_equal(preds_scored, raw[model.key], check_exact=True)
    # so the outlier mask sees unrounded energies, as in scripts/run_discovery.py
    _, cleaned_preds = prepare_model_predictions(df_scored, preds_scored)
    assert cleaned_preds.tolist() == [4.011, -0.5]
