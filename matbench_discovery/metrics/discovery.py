"""Functions to classify energy above convex hull predictions as true/false
positive/negative and compute performance metrics.
"""

from collections.abc import Mapping, Sequence
from typing import overload

import numpy as np
import pandas as pd
from sklearn.metrics import r2_score

from matbench_discovery import STABILITY_THRESHOLD
from matbench_discovery.data import MAX_E_FORM_ERROR_THRESHOLD
from matbench_discovery.enums import Key, Model, TestSubset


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
    one model (Series) or one column per model (DataFrame). With 3-decimal inputs,
    hundreds of prototypes land exactly on the stability threshold where this float
    operation order decides the class, so all metrics and payloads must use it.

    Inputs pair by index label and the result keeps e_form_pred's row order.

    Raises:
        ValueError: If e_form_pred has duplicate index labels, or each_true or
            e_form_dft don't hold exactly its labels.
    """
    pred_index = e_form_pred.index
    if not pred_index.is_unique:
        dupes = pred_index[pred_index.duplicated()].unique().tolist()
        raise ValueError(f"e_form_pred index has duplicate labels {dupes[:5]}")
    aligned: list[pd.Series] = []
    for label, reference in (("each_true", each_true), ("e_form_dft", e_form_dft)):
        # .add/.sub would align to the union of labels and fill the rest with NaN
        if not reference.index.equals(pred_index):
            unmatched = pred_index.symmetric_difference(
                reference.index, sort=False
            ).tolist()
            if unmatched or len(reference) != len(pred_index):
                raise ValueError(
                    f"e_form_pred and {label} index labels differ, {len(unmatched):,} "
                    f"in only one: {unmatched[:5]} ({len(pred_index)=:,}, "
                    f"len({label})={len(reference):,})"
                )
        aligned.append(reference.reindex(pred_index))
    return e_form_pred.add(aligned[0], axis=0).sub(aligned[1], axis=0)


def _aligned_numeric(
    each_true: Sequence[float | None] | pd.Series | np.ndarray,
    each_pred: Sequence[float | None] | pd.Series | np.ndarray,
) -> tuple[pd.Series, pd.Series]:
    """Coerce truths and predictions to numeric Series sharing one index.

    Two Series pair up by label, with predictions reordered to the truths. An
    unlabeled input (list, array) pairs by position and takes the other's index.

    Raises:
        ValueError: If inputs differ in length, or two Series with different indexes
            have duplicate labels or different label sets.
    """
    if len(each_true) != len(each_pred):
        raise ValueError(f"{len(each_true)=} != {len(each_pred)=}")
    true_series, pred_series = pd.Series(each_true), pd.Series(each_pred)
    if not isinstance(each_pred, pd.Series):
        pred_series = pred_series.set_axis(true_series.index)
    elif not isinstance(each_true, pd.Series):
        true_series = true_series.set_axis(pred_series.index)
    elif not true_series.index.equals(pred_series.index):
        for label, index in (
            ("each_true", true_series.index),
            ("each_pred", pred_series.index),
        ):
            if dupes := index[index.duplicated()].unique().tolist():
                raise ValueError(
                    f"{label} index differs from the other's and has duplicate "
                    f"labels {dupes[:5]}, can't align"
                )
        if unmatched := pred_series.index.difference(true_series.index).tolist():
            raise ValueError(
                f"each_true and each_pred index labels differ: {unmatched[:5]} "
                "only in each_pred"
            )
        pred_series = pred_series.reindex(true_series.index)
    return (
        pd.to_numeric(true_series, errors="coerce"),
        pd.to_numeric(pred_series, errors="coerce"),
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
    each_true_arr, each_pred_arr = _aligned_numeric(each_true, each_pred)

    if stability_threshold is None or np.isnan(stability_threshold):
        raise ValueError("stability_threshold must be a real number")
    # Missing truths belong to neither class, including with pandas nullable dtypes.
    actual_pos = (each_true_arr <= stability_threshold).fillna(value=False)
    actual_neg = (each_true_arr > stability_threshold).fillna(value=False)

    model_pos = (each_pred_arr <= stability_threshold).fillna(value=False)
    model_neg = ~model_pos  # NaN predictions count as unstable

    true_pos = actual_pos & model_pos
    false_neg = actual_pos & model_neg
    false_pos = actual_neg & model_pos
    true_neg = actual_neg & model_neg

    return true_pos, false_neg, false_pos, true_neg


def _safe_div(numerator: float, denominator: float) -> float:
    """Ratio of two counts, NaN when the denominator is zero (or NaN)."""
    return numerator / denominator if denominator > 0 else float("nan")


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
    n_true_pos, n_false_neg, n_false_pos, n_true_neg = map(
        sum,
        classify_stable(
            each_true_arr, each_pred_arr, stability_threshold=stability_threshold
        ),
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
        F1=_safe_div(2 * precision * recall, precision + recall),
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


def _align_preds(df_wbm: pd.DataFrame, model_preds: pd.Series) -> pd.Series:
    """Reindex predictions onto the reference index and coerce to numeric.

    Reference IDs without a prediction become NaN (missing predictions).

    Raises:
        ValueError: If predictions have duplicate IDs or IDs not in the reference.
    """
    pred_index = model_preds.index
    if pred_index.equals(df_wbm.index):
        return pd.to_numeric(model_preds, errors="coerce")
    if not pred_index.is_unique:
        dupes = pred_index[pred_index.duplicated()].unique().tolist()
        raise ValueError(
            f"Predictions contain {len(dupes):,} duplicate material IDs: {dupes[:5]}"
        )
    if unknown_ids := pred_index.difference(df_wbm.index).tolist():
        raise ValueError(
            f"Predictions contain {len(unknown_ids):,} unknown material IDs: "
            f"{unknown_ids[:5]}"
        )
    return pd.to_numeric(model_preds.reindex(df_wbm.index), errors="coerce")


def wbm_uniq_proto_prevalence() -> float:
    """Fraction of stable materials among canonical WBM unique prototypes.

    The DAF denominator, computed from the unrounded hull distances so re-evaluated
    models stay comparable to published leaderboard values.
    """
    from matbench_discovery.data import df_wbm

    each_true_uniq = df_wbm.query(Key.uniq_proto)[Key.each_true]
    return float((each_true_uniq <= STABILITY_THRESHOLD).mean())


def prepare_model_predictions(
    df_reference: pd.DataFrame,
    model_preds: pd.Series,
    *,
    max_error_threshold: float = MAX_E_FORM_ERROR_THRESHOLD,
) -> tuple[pd.DataFrame, pd.Series]:
    """Clean and align discovery predictions using the leaderboard convention.

    Pass unrounded reference energies and predictions: predictions more than
    ``max_error_threshold`` eV/atom from DFT are masked first, then reference columns
    and predictions are rounded to three decimals. Reference rows without a prediction
    become NaN (missing predictions).

    Raises:
        ValueError: If max_error_threshold is negative, or predictions have duplicate
            IDs or IDs not in df_reference.
    """
    if max_error_threshold < 0:
        raise ValueError(f"{max_error_threshold=} must be nonnegative")
    predictions = _align_preds(df_reference, model_preds)
    bad_mask = abs(predictions - df_reference[Key.e_form_dft]) > max_error_threshold
    predictions = predictions.mask(bad_mask).round(3)
    metric_reference = df_reference.loc[
        :, [Key.each_true, Key.e_form_dft, Key.uniq_proto]
    ].round(3)
    return metric_reference, predictions


def calc_discovery_metrics(
    df_wbm: pd.DataFrame,
    model_preds: pd.Series,
    *,
    uniq_proto_prevalence: float | None = None,
) -> dict[TestSubset, dict[str, float]]:
    """Calculate discovery metrics for both canonical WBM test subsets.

    ``model_preds`` contains formation energies in eV/atom. Predicted hull distances
    use the fixed DFT convex hull, matching the leaderboard and eval script. Reference
    columns and model predictions must use the same rounding convention.

    ``uniq_proto_prevalence`` is the DAF denominator for the uniq-proto subset.
    Callers evaluating against the canonical WBM test set must pass
    :func:`wbm_uniq_proto_prevalence` since ``df_wbm`` reference columns are
    conventionally rounded to 3 decimals, which flips ~430 barely-unstable unique
    prototypes to stable and would silently inflate the prevalence by ~1.3% relative
    to all published DAF values. Defaults to the prevalence of the (possibly rounded)
    ``df_wbm`` frame, intended for synthetic test data only.
    """
    required_cols = {
        str(Key.each_true),
        str(Key.e_form_dft),
        str(Key.uniq_proto),
    }
    if missing_cols := required_cols - set(df_wbm):
        raise ValueError(f"WBM dataframe missing columns: {sorted(missing_cols)}")

    model_preds = _align_preds(df_wbm, model_preds)
    each_true = df_wbm[Key.each_true]
    each_pred = pred_hull_dist(model_preds, each_true, df_wbm[Key.e_form_dft])
    uniq_proto_idx = df_wbm.index[df_wbm[Key.uniq_proto].astype(bool)]
    metrics_by_subset = {
        TestSubset.full_test_set: stable_metrics(each_true, each_pred),
        TestSubset.uniq_protos: stable_metrics(
            each_true.loc[uniq_proto_idx], each_pred.loc[uniq_proto_idx]
        ),
    }

    if uniq_proto_prevalence is None:
        # dropna: missing truths are in no class (see classify_stable), whatever the
        # dtype (NaN <= 0 is False and would count as unstable, pd.NA is skipped)
        uniq_proto_prevalence = (
            each_true.loc[uniq_proto_idx].dropna() <= STABILITY_THRESHOLD
        ).mean()
    daf_denominator = (
        uniq_proto_prevalence if uniq_proto_prevalence > 0 else float("nan")
    )
    uniq_proto_metrics = metrics_by_subset[TestSubset.uniq_protos]
    uniq_proto_metrics["DAF"] = uniq_proto_metrics["Precision"] / daf_denominator
    return metrics_by_subset


def write_all_metrics_to_yaml(
    model: Model,
    metrics_by_subset: Mapping[TestSubset, Mapping[str, float]],
    df_wbm: pd.DataFrame,
    model_preds: pd.Series,
) -> dict[TestSubset, dict[str, str | float]]:
    """Round and rewrite metrics.discovery in one locked update.

    Replaces every subset block wholesale (moving it after the other keys); keeps
    pred_file and cost provenance.
    """
    from matbench_discovery.data import commented_map_with_units, update_yaml_file

    units = {
        "MAE": "eV/atom",
        "RMSE": "eV/atom",
        "R2": "dimensionless",
        "DAF": "dimensionless",
        **dict.fromkeys(("Precision", "Recall", "Accuracy", "F1"), "fraction"),
        **dict.fromkeys(("TP", "FP", "TN", "FN", str(Key.missing_preds)), "count"),
    }
    model_preds = _align_preds(df_wbm, model_preds)
    missing = model_preds.isna()
    uniq_proto_mask = df_wbm[Key.uniq_proto].astype(bool)
    n_missing = {
        TestSubset.full_test_set: int(missing.sum()),
        TestSubset.uniq_protos: int(missing[uniq_proto_mask].sum()),
    }
    written: dict[TestSubset, dict[str, str | float]] = {}
    for test_subset, metrics in metrics_by_subset.items():
        rounded = {
            key: int(value) if units[key] == "count" else round(float(value), 3)
            for key, value in metrics.items()
        }
        rounded[str(Key.missing_preds)] = n_missing[test_subset]
        written[test_subset] = commented_map_with_units(rounded, units)

    subset_blocks = {str(subset): block for subset, block in written.items()}
    update_yaml_file(
        model.yaml_path,
        "metrics.discovery",
        lambda section: {
            **{key: val for key, val in section.items() if key not in subset_blocks},
            **subset_blocks,
        },
    )
    return written
