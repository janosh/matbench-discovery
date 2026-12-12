"""Load discovery predictions and derive per-model, per-element error statistics."""

from collections.abc import Sequence

import pandas as pd
from pymatgen.core import Composition

from matbench_discovery import SITE_FIG_DATA
from matbench_discovery.enums import Key, Model, TestSubset
from matbench_discovery.metrics.discovery import pred_hull_dist
from matbench_discovery.wbm import align_to_index, load_wbm_preds

TEST_SET_STD_COL = "Test set standard deviation"
TRAIN_COUNT_COL = "MP Occurrences"
MP_COUNTS_PATH = f"{SITE_FIG_DATA}/element-counts/mp-element-counts-by-occurrence.json"


def load_prediction_errors(
    models: Sequence[Model], subset: TestSubset | None = None
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load WBM predictions and per-model formation-energy errors, unrounded like
    the leaderboard metrics (see discovery.prepare_model_predictions).

    Formation-energy and energy-above-hull errors are identical because every model
    uses the same fixed DFT convex hull.
    """
    predictions = load_wbm_preds(models=models, subset=subset)
    model_keys = [model.key for model in models]
    errors = predictions[model_keys].sub(predictions[Key.e_form_dft], axis="index")
    return predictions, errors


def load_hull_dist_preds(
    models: Sequence[Model], subset: TestSubset | None = None
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """WBM predictions plus each model's predicted distance to the hull."""
    predictions = load_wbm_preds(models=models, subset=subset)
    model_keys = [model.key for model in models]
    each_pred = pred_hull_dist(
        predictions[model_keys], predictions[Key.each_true], predictions[Key.e_form_dft]
    )
    return predictions, each_pred


def atomic_fractions(formulas: pd.Series) -> pd.DataFrame:
    """Atomic fraction of each element per formula, NaN where absent, so Fe4O6 and
    Fe2O3 get identical rows.
    """
    return pd.DataFrame(
        Composition(formula).fractional_composition.as_dict() for formula in formulas
    ).set_index(formulas.index)


def element_benchmark_stats(
    fractions: pd.DataFrame, each_true: pd.Series
) -> pd.DataFrame:
    """Per element: MP training-set occurrences and the standard deviation of DFT hull
    distances over test structures containing it. Rows pair by label.
    """
    stats = (
        pd.read_json(MP_COUNTS_PATH, typ="series").rename(TRAIN_COUNT_COL).to_frame()
    )
    stats.index.name = "symbol"
    each_true = align_to_index(each_true, fractions.index, label="each_true")
    # 1 where the element is present, NaN (skipped by std) where absent
    stats[TEST_SET_STD_COL] = (
        fractions.where(pd.isna, 1).mul(each_true, axis="index").std()
    )
    return stats


def mean_abs_error_by_element(weights: pd.DataFrame, errors: pd.Series) -> pd.Series:
    """Per-element mean absolute error over structures with a prediction, each
    weighted by the element's weight in it: sum(weight * |error|) / sum(weight).
    Pass compositions.notna() for a plain MAE over structures containing the element,
    or atomic fractions to weight by how much of each structure the element makes up.
    Absent elements must weigh 0 or NaN.

    Rows pair by label.

    Raises:
        ValueError: If weights and errors don't hold the same unique row labels (mul
            would align them to the union and silently drop unmatched rows).
    """
    abs_errors = align_to_index(errors, weights.index, label="errors").abs()
    return (
        weights.mul(abs_errors, axis="index").sum()
        / weights.mul(abs_errors.notna(), axis="index").sum()
    )
