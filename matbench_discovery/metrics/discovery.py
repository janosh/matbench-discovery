"""Functions to classify energy above convex hull predictions as true/false
positive/negative and compute performance metrics.
"""

from collections.abc import Mapping, Sequence
from typing import Any, overload

import numpy as np
import pandas as pd
from ruamel.yaml.comments import CommentedMap
from sklearn.metrics import auc, r2_score, roc_curve

from matbench_discovery import STABILITY_THRESHOLD
from matbench_discovery.enums import Key, Model, TestSubset
from matbench_discovery.model_yaml import commented_map_with_units, update_yaml_file
from matbench_discovery.wbm import (
    MAX_E_FORM_ERROR,
    align_to_index,
    mask_e_form_outliers,
)

# WBM reference energies are stored to 1e-6 eV/atom (scripts/data/
# compile_wbm_test_set.py writes the summary with round(6)). Predicted hull distances
# are computed on this grid in exact arithmetic so stability calls at the threshold
# are decided by the data.
ENERGY_DECIMALS = 6


@overload
def pred_hull_dist(
    e_form_pred: pd.Series, each_true: pd.Series, e_form_dft: pd.Series
) -> pd.Series: ...
@overload
def pred_hull_dist(
    e_form_pred: pd.DataFrame, each_true: pd.Series, e_form_dft: pd.Series
) -> pd.DataFrame: ...
def pred_hull_dist(
    e_form_pred: pd.Series | pd.DataFrame, each_true: pd.Series, e_form_dft: pd.Series
) -> pd.Series | pd.DataFrame:
    """Predicted hull distance (eV/atom) each_true + e_form_pred - e_form_dft for
    one model (Series) or one column per model (DataFrame), exact on the
    ENERGY_DECIMALS grid.

    Each input is quantized to integer micro-eV/atom (references are stored at that
    resolution, so only predictions are actually rounded) and summed as integer-valued
    floats, which is exact below 2**53 micro-eV. In plain float arithmetic the sum
    leaves ±1e-16 residues where the exact result is 0, so stability calls on the
    threshold would follow operation order instead of the data. The result is
    the double nearest the exact grid value: its sign and its comparison to any
    threshold with at most ENERGY_DECIMALS decimals are exact.

    Inputs pair by index label and the result keeps e_form_pred's row order.

    Raises:
        ValueError: If each_true or e_form_dft doesn't hold the same unique labels as
            e_form_pred (.add/.sub would align to the union and NaN-fill the rest).
    """
    index = e_form_pred.index
    each_true = align_to_index(each_true, index, label="each_true")
    e_form_dft = align_to_index(e_form_dft, index, label="e_form_dft")
    scale = 10**ENERGY_DECIMALS
    # Promote before scaling: float32 can round a near-tie onto a half-integer
    # and narrow integer columns can overflow before round() even runs.
    hull_offset = (each_true.astype(float) * scale).round() - (
        e_form_dft.astype(float) * scale
    ).round()
    return (e_form_pred.astype(float) * scale).round().add(hull_offset, axis=0) / scale


def _aligned_numeric(
    each_true: Sequence[float | None] | pd.Series | np.ndarray,
    each_pred: Sequence[float | None] | pd.Series | np.ndarray,
) -> tuple[pd.Series, pd.Series]:
    """Coerce truths and predictions to numeric Series sharing one index.

    Two Series pair up by label, with predictions reordered to the truths. An
    unlabeled input (list, array) pairs by position and takes the other's index.

    Raises:
        ValueError: If inputs differ in length, or two Series with different indexes
            don't hold the same unique labels.
    """
    if len(each_true) != len(each_pred):
        raise ValueError(f"{len(each_true)=} != {len(each_pred)=}")
    true_series, pred_series = pd.Series(each_true), pd.Series(each_pred)
    if not isinstance(each_pred, pd.Series):
        pred_series = pred_series.set_axis(true_series.index)
    elif not isinstance(each_true, pd.Series):
        true_series = true_series.set_axis(pred_series.index)
    else:
        pred_series = align_to_index(pred_series, true_series.index, label="each_pred")
    # float64: pd.NA and raw NaN in nullable columns all become NaN
    return (
        pd.to_numeric(true_series, errors="coerce").astype(float),
        pd.to_numeric(pred_series, errors="coerce").astype(float),
    )


def classify_stable(
    each_true: Sequence[float | None] | pd.Series | np.ndarray,
    each_pred: Sequence[float | None] | pd.Series | np.ndarray,
    *,
    stability_threshold: float = STABILITY_THRESHOLD,
) -> tuple[pd.Series, pd.Series, pd.Series, pd.Series]:
    """Classify model stability predictions as true/false positive/negatives (usually
    w.r.t DFT-ground truth labels). All energies are assumed to be in eV/atom
    (but shouldn't really matter as long as they're consistent).

    Comparisons are exact for decimal inputs such as stored WBM hull distances and
    pred_hull_dist output. Don't pass hull distances summed in plain float arithmetic:
    values that are exactly on the threshold come out ±1e-16 off it.

    Args:
        each_true (Sequence[float] | pd.Series): Ground truth energy above convex hull
            values.
        each_pred (Sequence[float] | pd.Series): Model-predicted energy above convex
            hull values.
        stability_threshold (float, optional): Maximum energy above convex hull
            for a material to still be considered stable. Usually 0, 0.05 or 0.1.
            Defaults to STABILITY_THRESHOLD, meaning a material has to be directly on
            the hull to be called stable. Negative values mean a material has to pull
            the known hull down by that amount to count as stable. Few materials lie
            below the known hull, so only negative values very close to 0 make sense.

    Returns:
        tuple[TP, FN, FP, TN]: Boolean masks as pd.Series for true positives,
            false negatives, false positives and true negatives (in this order),
            indexed like each_true if it is a Series, else like each_pred.

    Raises:
        ValueError: If inputs differ in length or can't be aligned by label (see
            _aligned_numeric), or stability_threshold is NaN.
    """
    each_true, each_pred = _aligned_numeric(each_true, each_pred)
    return _classify_aligned(each_true, each_pred, stability_threshold)


def _classify_aligned(
    each_true: pd.Series, each_pred: pd.Series, stability_threshold: float
) -> tuple[pd.Series, pd.Series, pd.Series, pd.Series]:
    """Classify numeric hull distances already paired by material."""
    if stability_threshold is None or np.isnan(stability_threshold):
        raise ValueError("stability_threshold must be a real number")
    # NaN compares False: missing truths belong to neither class
    actual_pos = each_true <= stability_threshold
    actual_neg = each_true > stability_threshold

    model_pos = each_pred <= stability_threshold
    model_neg = ~model_pos  # NaN predictions count as unstable

    true_pos = actual_pos & model_pos
    false_neg = actual_pos & model_neg
    false_pos = actual_neg & model_pos
    true_neg = actual_neg & model_neg

    return true_pos, false_neg, false_pos, true_neg


def _safe_div(numerator: float, denominator: float) -> float:
    """Ratio of two counts, NaN when the denominator is zero (or NaN)."""
    return numerator / denominator if denominator > 0 else float("nan")


def stability_roc(
    each_true: pd.Series, each_pred: pd.Series
) -> tuple[np.ndarray, np.ndarray, float]:
    """ROC of stable materials, ranked by increasing predicted hull distance."""
    truth, pred = _aligned_numeric(each_true, each_pred)
    valid = truth.notna() & pred.notna()
    fpr, tpr, _ = roc_curve(truth[valid] <= STABILITY_THRESHOLD, -pred[valid])
    return fpr, tpr, float(auc(fpr, tpr))


def stable_metrics(
    each_true: Sequence[float | None] | pd.Series | np.ndarray,
    each_pred: Sequence[float | None] | pd.Series | np.ndarray,
    *,
    stability_threshold: float = STABILITY_THRESHOLD,
) -> dict[str, float]:
    """Get a dictionary of stability prediction metrics. Mostly binary classification
    metrics, but also MAE, RMSE and R2.

    Args:
        each_true (Sequence[float | None] | pd.Series): true energy above convex hull
        each_pred (Sequence[float | None] | pd.Series): predicted energy above convex
            hull
        stability_threshold (float): Where to place stability threshold relative to
            convex hull in eV/atom, usually 0 or 0.1 eV. Default = STABILITY_THRESHOLD.

    Two Series are paired by index label, anything else by position (see
    classify_stable).

    Note: Should give equivalent classification metrics to
        sklearn.metrics.classification_report(
            each_true > stability_threshold,
            each_pred > stability_threshold,
            output_dict=True,
        )
        when using the same stability_threshold.

    Returns:
        dict[str, float]: dictionary of classification metrics with keys DAF, Precision,
            Recall, Accuracy, F1, TP, FP, TN, FN, MAE, RMSE, R2.
    """
    # align once by label: classification and regression must pair the same rows
    each_true_arr, each_pred_arr = _aligned_numeric(each_true, each_pred)
    n_true_pos, n_false_neg, n_false_pos, n_true_neg = (
        int(mask.sum())
        for mask in _classify_aligned(each_true_arr, each_pred_arr, stability_threshold)
    )

    n_total_pos = n_true_pos + n_false_neg
    n_total_neg = n_true_neg + n_false_pos
    n_total = n_total_pos + n_total_neg
    # prevalence: dummy discovery rate of stable crystals by selecting randomly from
    # all materials
    prevalence = _safe_div(n_total_pos, n_total)
    precision = _safe_div(n_true_pos, n_true_pos + n_false_pos)
    recall = _safe_div(n_true_pos, n_total_pos)

    # Drop NaNs to calculate regression metrics
    is_nan = each_true_arr.isna() | each_pred_arr.isna()
    each_true = each_true_arr[~is_nan].to_numpy()
    each_pred = each_pred_arr[~is_nan].to_numpy()

    return dict(
        # A complete miss has F1=0. Keep NaN if either input is undefined.
        F1=0.0
        if precision == recall == 0
        else _safe_div(2 * precision * recall, precision + recall),
        DAF=_safe_div(precision, prevalence),
        Precision=precision,
        Recall=recall,
        Accuracy=_safe_div(n_true_pos + n_true_neg, n_total),
        TP=n_true_pos,
        FP=n_false_pos,
        TN=n_true_neg,
        FN=n_false_neg,
        MAE=np.abs(each_true - each_pred).mean(),
        RMSE=((each_true - each_pred) ** 2).mean() ** 0.5,
        R2=r2_score(each_true, each_pred) if len(each_true) > 1 else float("nan"),
    )


def prepare_model_predictions(
    df_reference: pd.DataFrame,
    model_preds: pd.Series,
    *,
    max_e_form_error: float = MAX_E_FORM_ERROR,
) -> pd.Series:
    """Clean and align discovery predictions using the leaderboard convention.

    Returns the predictions aligned to df_reference's index, with those more than
    ``max_e_form_error`` eV/atom from DFT masked and reference rows without a
    prediction NaN (missing predictions). Nothing is rounded: truth labels use the
    stored hull distances, since rounding them to 3 decimals would call 1,269 WBM
    materials with 0 < E_hull <= 0.5 meV/atom stable, and pred_hull_dist quantizes
    predictions to the reference resolution.

    Raises:
        ValueError: If max_e_form_error is negative or NaN, or predictions have
            duplicate IDs or IDs not in df_reference.
    """
    aligned = align_to_index(
        model_preds, df_reference.index, label="Predictions", allow_missing=True
    )
    return mask_e_form_outliers(
        pd.to_numeric(aligned, errors="coerce"),
        df_reference[Key.e_form_dft],
        max_e_form_error,
    )


def calc_discovery_metrics(
    df_wbm: pd.DataFrame, model_preds: pd.Series
) -> dict[TestSubset, dict[str, float]]:
    """Calculate discovery metrics for both canonical WBM test subsets.

    ``model_preds`` contains unrounded formation energies in eV/atom, cleaned here
    with prepare_model_predictions (idempotent, so prepared input is fine). Each
    subset's missing_preds counts its NaN predictions after outlier masking.
    Predicted hull distances use the fixed DFT convex hull (pred_hull_dist),
    matching the leaderboard and eval script. Each subset's DAF divides its
    precision by the stable fraction of that same subset, so numerator and
    denominator share one truth-label convention.
    """
    required_cols = {
        str(Key.each_true),
        str(Key.e_form_dft),
        str(Key.uniq_proto),
    }
    if missing_cols := required_cols - set(df_wbm):
        raise ValueError(f"WBM dataframe missing columns: {sorted(missing_cols)}")

    model_preds = prepare_model_predictions(df_wbm, model_preds)
    each_true = df_wbm[Key.each_true]
    each_pred = pred_hull_dist(model_preds, each_true, df_wbm[Key.e_form_dft])
    if df_wbm[Key.uniq_proto].isna().any():  # astype(bool) would make NaN True
        raise ValueError(f"{Key.uniq_proto} column has missing values")
    # boolean mask, not labels: .loc would repeat rows sharing a label
    uniq_mask = df_wbm[Key.uniq_proto].astype(bool).to_numpy()
    missing = model_preds.isna().to_numpy()
    return {
        TestSubset.full_test_set: stable_metrics(each_true, each_pred)
        | {str(Key.missing_preds): int(missing.sum())},
        TestSubset.uniq_protos: stable_metrics(
            each_true[uniq_mask], each_pred[uniq_mask]
        )
        | {str(Key.missing_preds): int(missing[uniq_mask].sum())},
    }


def write_metrics_to_yaml(
    model: Model,
    metrics_by_subset: Mapping[TestSubset, Mapping[str, float]],
) -> dict[str, Any]:
    """Round calc_discovery_metrics output and rewrite metrics.discovery in one
    locked update, returning the written section.

    Replaces every subset block wholesale (moving it after the other keys); keeps
    pred_file and cost provenance.
    """
    units = {
        "MAE": "eV/atom",
        "RMSE": "eV/atom",
        "R2": "dimensionless",
        "DAF": "dimensionless",
        **dict.fromkeys(("Precision", "Recall", "Accuracy", "F1"), "fraction"),
        **dict.fromkeys(("TP", "FP", "TN", "FN", str(Key.missing_preds)), "count"),
    }
    subset_blocks: dict[str, CommentedMap] = {}
    for test_subset, metrics in metrics_by_subset.items():
        rounded = {
            key: int(value) if units[key] == "count" else round(float(value), 3)
            for key, value in metrics.items()
        }
        subset_blocks[str(test_subset)] = commented_map_with_units(rounded, units)

    written = update_yaml_file(
        model.yaml_path,
        "metrics.discovery",
        lambda section: {
            **{key: val for key, val in section.items() if key not in subset_blocks},
            **subset_blocks,
        },
    )
    return dict(written["metrics"]["discovery"])
