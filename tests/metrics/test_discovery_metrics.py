"""Tests for discovery classification and regression metrics."""

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from sklearn.metrics import (
    classification_report,
    mean_absolute_error,
    mean_squared_error,
    r2_score,
)

from matbench_discovery.cli import parse_cli_args, selected_discovery_models
from matbench_discovery.enums import Key, Model, TestSubset
from matbench_discovery.metrics import element_errors
from matbench_discovery.metrics.discovery import (
    calc_discovery_metrics,
    classify_stable,
    pred_hull_dist,
    stability_roc,
    stable_metrics,
    write_metrics_to_yaml,
)
from scripts.evals import discovery as eval_discovery
from tests.utils import patch_model_metadata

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


@pytest.fixture
def df_float() -> pd.DataFrame:
    """Seeded 10x5 table of normal random numbers."""
    rng = np.random.default_rng(seed=0)
    return pd.DataFrame(rng.normal(size=(10, 5)), columns=list("ABCDE"))


def test_discovery_metrics_cap_errors_and_align() -> None:
    """Predictions pair by material ID. An exploded one counts as 5 eV/atom off, and
    exactly like a missing one, but only the latter is reported as missing.
    """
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
    for preds, n_missing in (
        (model_preds, 0),
        (model_preds.replace(6, 1e30), 0),
        (model_preds.replace(6, np.inf), 0),
        (model_preds.replace(6, np.nan), 1),
        (model_preds.iloc[1:], 1),
    ):
        metrics = calc_discovery_metrics(df_reference, preds)
        full, uniq = metrics[TestSubset.full_test_set], metrics[TestSubset.uniq_protos]
        assert (full[Key.missing_preds], uniq[Key.missing_preds]) == (n_missing, 0)
        assert uniq["MAE"] == pytest.approx(0.1232, rel=1e-12)
        assert full["MAE"] == pytest.approx((0.1232 + 5) / 2, rel=1e-12)
        assert full["RMSE"] == pytest.approx(((0.1232**2 + 25) / 2) ** 0.5, rel=1e-12)
        assert full["TN"] == 2
    # exploding downwards has the same capped error, but predicts a stable material
    metrics = calc_discovery_metrics(df_reference, model_preds.replace(6, -1e30))
    full = metrics[TestSubset.full_test_set]
    assert full["MAE"] == pytest.approx((0.1232 + 5) / 2, rel=1e-12)
    assert (full["FP"], full["TN"]) == (1, 1)

    # IDs outside the reference raise (see test_align_to_index) instead of leaving
    # all-missing predictions. A duplicated reference row (even with matching
    # predictions) would count twice
    df_dup_ref = df_reference.iloc[[0, 0, 1]]
    with pytest.raises(ValueError, match=r"Predictions has 1 labels not in the"):
        calc_discovery_metrics(df_reference, pd.Series([0.1], index=["wbm-3"]))
    with pytest.raises(ValueError, match=r"reference has 1 duplicate labels"):
        calc_discovery_metrics(
            df_dup_ref, pd.Series([0.1, 0.1, 0.2], index=df_dup_ref.index)
        )
    # text that isn't a number used to count as a missing prediction
    with pytest.raises(ValueError, match="Unable to parse string '-1,0'"):
        calc_discovery_metrics(
            df_reference, pd.Series(["-1,0", None], index=material_ids)
        )
    # NaN would turn True under astype(bool) and enter the unique-prototype subset
    with pytest.raises(ValueError, match="unique_prototype column has missing values"):
        calc_discovery_metrics(
            df_reference.assign(**{Key.uniq_proto: [True, None]}), model_preds
        )


@pytest.mark.parametrize("dtype", ["float32", "float64"])
def test_threshold_ties_and_labels_are_exact(dtype: str) -> None:
    """Exact hull-distance ties count as stable and labels are never rounded."""
    material_ids = pd.Index([f"wbm-{idx}" for idx in range(4)])
    df_wbm = pd.DataFrame(
        {
            Key.each_true: [-0.1, 0.0004, -0.2, 0.5],
            Key.e_form_dft: [-0.8, -1.0, -0.5, -1.0],
            Key.uniq_proto: [True, True, True, False],
        },
        index=material_ids,
    )
    preds = pd.Series([-0.7, -1.1, -0.4, -1.6], index=material_ids)
    each_true, e_form_dft = df_wbm[Key.each_true], df_wbm[Key.e_form_dft]
    # -0.7 + -0.1 - -0.8 is 1.1e-16 in floats, which would call row 0 unstable
    each_pred = pred_hull_dist(preds, each_true, e_form_dft)
    assert each_pred.tolist() == [0.0, -0.0996, -0.1, -0.1]

    metrics_by_subset = calc_discovery_metrics(df_wbm, preds)
    # row 0 sits exactly on the hull: a TP. Row 1 is 0.4 meV/atom above it: an FP (a
    # 3-decimal truth label would make it a TP). Both subsets share that label in DAF
    # numerator and denominator: uniq-proto precision 2/3 over prevalence 2/3
    uniq_metrics = metrics_by_subset[TestSubset.uniq_protos]
    assert (uniq_metrics["TP"], uniq_metrics["FP"], uniq_metrics["FN"]) == (2, 1, 0)
    assert uniq_metrics["DAF"] == 1
    assert metrics_by_subset[TestSubset.full_test_set]["DAF"] == 1  # (2/4) / (2/4)

    # thresholds with at most ENERGY_DECIMALS decimals compare exactly too
    shifted = pred_hull_dist(
        (preds + 0.05).astype(dtype), each_true.astype(dtype), e_form_dft.astype(dtype)
    )
    assert shifted.iloc[0] == 0.05
    model_pos = classify_stable([0] * 4, shifted, stability_threshold=0.05)[0]
    assert model_pos.all()
    # Stored float32 is just below the half-micro-eV tie. Multiplication in
    # float32 rounds it to 1000005.5, which would round up instead of down.
    narrow = pd.DataFrame({"model": np.array([1.0000055], dtype=np.float32)})
    result = pred_hull_dist(
        narrow, pd.Series([0], dtype="int16"), pd.Series([1.000005])
    )
    assert result.iloc[0, 0] == 0


@pytest.mark.parametrize(
    ("stability_threshold", "expected"),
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


@pytest.mark.parametrize(
    ("skipped_hull_dist", "max_tpr", "expected_auc"),
    [(0.3, 1 / 2, 7 / 8), (-0.3, 1 / 3, 5 / 9)],
)
def test_stability_roc(
    skipped_hull_dist: float, max_tpr: float, expected_auc: float
) -> None:
    """ROC counts stable materials as positives, including threshold ties, and ranks
    materials without a prediction last, behind infinite ones.
    """
    truth = pd.Series([-0.10, 0.0, 0.02, 0.1, 0.2, skipped_hull_dist])
    pred = pd.Series([-0.12, 0.015, -0.01, 0.02, np.inf, np.nan])
    fpr, tpr, area = stability_roc(truth, pred[::-1])
    assert tpr[fpr == 0].max() == pytest.approx(max_tpr)
    assert area == pytest.approx(expected_auc, rel=0, abs=2 * np.finfo(float).eps)
    # equal predictions count half, whatever their order
    assert stability_roc(truth[[0, 4]], pd.Series(0.1, index=[0, 4]))[2] == 0.5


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
        ([-0.1, 0.1], [0.1, -0.1], (0.0, 0.0, 0.0, 0.0, 0, 1, 0, 1)),
    ],
    ids=["no-actual-stable", "no-actual-unstable", "no-correct-predictions"],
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


def test_stable_metrics_rejects_unalignable_series() -> None:
    """Series that can't be paired by label raise instead of pairing by position."""
    each_true = pd.Series([-0.1, 0.2, 0.3], index=["a", "b", "c"])
    each_pred = pd.Series([-0.1, 0.2, 0.3], index=["b", "c", "d"])
    for metric_func in (stable_metrics, classify_stable):
        with pytest.raises(ValueError, match=r"each_pred has 1 labels not in the"):
            metric_func(each_true, each_pred)


def test_stable_metrics_nan_handling() -> None:
    """Missing predictions count as unstable and 5 eV/atom off; missing truths leave
    the regression metrics, which are NaN without any truth, silently.
    """
    true_values = np.array([-1, 1, 0.1, -0.5, 0.5])
    pred_values = np.array([-1, 1, -0.1, np.nan, np.nan])
    metrics = stable_metrics(true_values, pred_values)
    confusion = ("TP", "FP", "TN", "FN")
    assert tuple(metrics[key] for key in confusion) == (1, 1, 2, 1)
    assert metrics["MAE"] == pytest.approx((0.2 + 2 * 5) / 5, rel=1e-12)
    assert metrics["RMSE"] == pytest.approx(((0.04 + 2 * 25) / 5) ** 0.5, rel=1e-12)
    assert metrics["R2"] == pytest.approx(1 - 10.008 / true_values.var(), rel=1e-12)

    with warnings.catch_warnings(action="error"):
        for each_true, each_pred, expected in (
            (0.1, 0.2, 0.1),
            (0.1, np.nan, 5),
            (np.nan, 0.2, np.nan),
        ):
            metrics = stable_metrics([each_true], [each_pred])
            assert (metrics["MAE"], metrics["RMSE"]) == pytest.approx(
                (expected, expected), rel=1e-12, nan_ok=True
            )
            assert np.isnan(metrics["R2"])  # one truth has no variance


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
        assert metrics["MAE"] == pytest.approx((5 + 5 + 0.1 + 0.3) / 4)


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
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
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
    for subset, subset_idx in (
        (TestSubset.full_test_set, material_ids),
        (TestSubset.uniq_protos, uniq_proto_idx),
    ):
        expected = stable_metrics(
            df_test.loc[subset_idx, Key.each_true],
            each_pred.loc[subset_idx],
        ) | {Key.missing_preds: model_preds.loc[subset_idx].isna().sum()}
        assert metrics_by_subset[subset] == pytest.approx(expected, nan_ok=True)

    # a missing truth is in no class, so it also leaves the DAF denominator:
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
        "metrics:\n  discovery:\n    pred_file: {name: kept}\n"
        "    unique_prototypes: {TPR: 0.2, F1: 0.1}\n",
        encoding="utf-8",
    )
    model = Model["mace_mp_0"]
    patch_model_metadata(monkeypatch, model, yaml_path=str(test_yaml))
    written = write_metrics_to_yaml(model, metrics_by_subset)
    assert written[TestSubset.full_test_set][str(Key.missing_preds)] == 2
    assert written[TestSubset.uniq_protos][str(Key.missing_preds)] == 1
    yaml_text = test_yaml.read_text(encoding="utf-8")
    assert written == yaml.safe_load(yaml_text)["metrics"]["discovery"]
    assert "TPR:" not in yaml_text
    assert "Recall:" in yaml_text
    assert "full_test_set:" in yaml_text
    # counts are written as integers, never floats like "TP: 12.0"
    assert all(type(written[subset]["TP"]) is int for subset in TestSubset)
    assert written["pred_file"] == {"name": "kept"}
    assert ".0 # count" not in yaml_text


def test_df_discovery_metrics() -> None:
    """Discovery metrics stored in model YAML files are complete and valid."""
    assert {model.key for model in Model.active()} == full_discovery_model_keys
    assert df_full_discovery_metrics.MAE.between(0, 0.2).all()
    assert df_full_discovery_metrics.RMSE.between(0, 0.3).all()
    assert df_full_discovery_metrics.isna().sum().sum() == 0, "NaNs in metrics"


@pytest.mark.parametrize("lifecycle", ["active", "superseded", "pending"])
@pytest.mark.parametrize("metrics", [{}, {"discovery": None}])
def test_discovery_eval_skips_incomplete_cli_model(
    lifecycle: str,
    metrics: dict[str, object],
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Named models without predictions are skipped without loading any, exit 0."""
    from matbench_discovery import wbm

    model = Model["alignn"]
    metadata = {"model_name": "Fake Net", "lifecycle": lifecycle, "metrics": metrics}
    patch_model_metadata(monkeypatch, model, metadata)

    def fail_load(**_kwargs: object) -> None:
        """Fail if the eval loads WBM predictions for an all-incomplete selection."""
        raise AssertionError("load_wbm_preds must not be called")

    monkeypatch.setattr(wbm, "load_wbm_preds", fail_load)

    assert eval_discovery.main(["--models", model.name]) == 0
    stdout = capsys.readouterr().out
    assert "Skipping Fake Net: no discovery pred_file" in stdout
    assert "Processing" not in stdout


def test_discovery_prediction_frames(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Full-roster frames stay unrounded, align hull energies, and match metrics."""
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
    cli_args = parse_cli_args([])

    def load_predictions(*, models: list[Model], subset: object = None) -> pd.DataFrame:
        """Exercise real roster selection without loading gigabytes to check shapes."""
        assert {model.key for model in models} == full_discovery_model_keys
        assert subset is cli_args.test_subset  # --test-subset reaches the loader
        return raw.copy()

    monkeypatch.setattr(
        "matbench_discovery.metrics.element_errors.load_wbm_preds",
        load_predictions,
    )
    models = selected_discovery_models(cli_args)
    df_preds, df_each_pred = element_errors.load_hull_dist_preds(
        models, cli_args.test_subset
    )
    _df_preds, df_each_err = element_errors.load_prediction_errors(
        models, cli_args.test_subset
    )
    assert set(df_each_pred) == set(df_each_err) == full_discovery_model_keys
    for frame in (df_preds, df_each_pred, df_each_err):
        pd.testing.assert_index_equal(frame.index, material_ids)
    pd.testing.assert_frame_equal(df_preds, raw, check_exact=True)
    for model_key in full_discovery_model_keys:
        missing = model_key == Model["mace_mpa_0"].key
        # sums on the 1e-6 eV grid are exact: the last row is 0.0 (stable), not the
        # 3.5e-18 that adding the hull offset to the prediction leaves in floats
        np.testing.assert_array_equal(
            df_each_pred[model_key], [np.nan if missing else -0.2254, 0.45, np.nan, 0]
        )
        # one f64 subtraction near unity: fewer than five eps
        np.testing.assert_allclose(
            df_each_err[model_key],
            [5 if missing else -0.125, 0.25, 5, 0.074],
            rtol=0,
            atol=1e-15,
        )
    assert df_each_pred.iloc[-1].eq(0).all()

    # pred_hull_dist pairs by label: reordered references give the same values in the
    # predictions' row order, other label sets raise instead of a NaN-padded union
    model_key = Model["mace_mpa_0"].key
    each_true, e_form_dft = raw[Key.each_true], raw[Key.e_form_dft]
    for preds in (raw[model_key], raw[[model_key]]):
        reordered = pred_hull_dist(preds, each_true[::-1], e_form_dft.sort_index())
        pd.testing.assert_index_equal(reordered.index, material_ids)
        np.testing.assert_array_equal(
            reordered.to_numpy().ravel(), df_each_pred[model_key]
        )
        for label, bad_refs in (
            ("each_true", (each_true.iloc[1:], e_form_dft)),
            ("e_form_dft", (each_true, e_form_dft.rename({"wbm-2-1": "foo"}))),
        ):
            with pytest.raises(ValueError, match=f"^{label} "):
                pred_hull_dist(preds, *bad_refs)


def test_discovery_eval_and_check_share_scorer(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Eval and --check share one score() of unrounded preds, superseded models too."""
    from matbench_discovery import wbm
    from matbench_discovery.metrics import discovery
    from scripts import ingest_model as ingest

    model = Model["alignn"]
    assert model.metadata["lifecycle"] == "superseded"
    # wbm-1-5 is 6.5 eV/atom off (capped), wbm-1-4 and wbm-1-6 have no prediction
    raw = pd.DataFrame(
        {
            Key.e_form_dft: [-0.9895, -0.5004, -1.0, -1.0, -0.5, -0.3],
            Key.each_true: [0.1004, 0.2, -0.05, -0.01, 0.3, 0.05],
            Key.uniq_proto: [True, False, True, True, True, False],
            model.key: [4.0105, -0.4996, -1.02, np.nan, 6.0, np.nan],
        },
        index=pd.Index([f"wbm-1-{idx}" for idx in range(1, 7)], name=Key.mat_id),
    )
    monkeypatch.setattr(wbm, "load_wbm_preds", lambda **_kwargs: raw.copy())
    scores: list[dict[TestSubset, dict[str, float]]] = []  # every score() call
    real_score = eval_discovery.score
    monkeypatch.setattr(
        eval_discovery,
        "score",
        lambda *args: scores.append(real_score(*args)) or scores[-1],
    )
    written: dict[str, dict[str, object]] = {}
    monkeypatch.setattr(
        discovery,
        "update_yaml_file",
        lambda _path, _dotted, transform: {
            "metrics": {"discovery": written.update(transform({})) or written}
        },
    )
    assert eval_discovery.main(["--models", model.key]) == 0
    check = ingest.score_discovery(model)

    eval_scores, check_scores = scores  # both paths ran the one shared scorer
    assert eval_scores == check_scores
    missing = {subset: eval_scores[subset][Key.missing_preds] for subset in TestSubset}
    assert missing == {TestSubset.full_test_set: 2, TestSubset.uniq_protos: 1}
    uniq_protos = written[TestSubset.uniq_protos]
    assert all(np.isfinite(check[key]) for key in ("F1", "DAF", "MAE", "RMSE"))
    for key in ("F1", "DAF", "MAE", "RMSE"):  # written values are rounded to 3 dp
        assert round(check[key], 3) == uniq_protos[key]
    # --check counts the full test set's missing predictions
    assert check["missing"] == written[TestSubset.full_test_set][Key.missing_preds] == 2
    assert uniq_protos[Key.missing_preds] == 1
    raw[model.key] = np.nan
    with pytest.raises(ValueError, match="no usable discovery predictions"):
        ingest.score_discovery(model)
