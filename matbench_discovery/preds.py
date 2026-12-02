"""Load discovery predictions and derive per-model, per-element error statistics."""

from collections.abc import Sequence

import pandas as pd
from pymatgen.core import Composition

from matbench_discovery import ROOT
from matbench_discovery.data import load_df_wbm_with_preds
from matbench_discovery.enums import Key, Model, TestSubset

TEST_SET_STD_COL = "Test set standard deviation"
TRAIN_COUNT_COL = "MP Occurrences"
MP_COUNTS_PATH = f"{ROOT}/site/src/routes/data/mp-element-counts-by-occurrence.json"


def load_prediction_errors(
    models: Sequence[Model], subset: TestSubset | None = None
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load rounded WBM predictions and per-model formation-energy errors.

    Formation-energy and energy-above-hull errors are identical because every model
    uses the same fixed DFT convex hull.
    """
    predictions = load_df_wbm_with_preds(models=models, subset=subset).round(3)
    model_keys = [model.key for model in models]
    errors = predictions[model_keys].sub(predictions[Key.e_form_dft], axis="index")
    return predictions, errors


def derive_element_data(
    predictions: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return element atomic fractions (NaN for absent elements, so independent of
    unit-cell multiplicity) and benchmark occurrence/statistics columns.
    """
    compositions = pd.DataFrame(
        Composition(formula).fractional_composition.as_dict()
        for formula in predictions[Key.formula]
    ).set_index(predictions.index)
    element_data = (
        pd.read_json(MP_COUNTS_PATH, typ="series").rename(TRAIN_COUNT_COL).to_frame()
    )
    element_data.index.name = "symbol"
    element_data[TEST_SET_STD_COL] = (
        compositions.where(pd.isna, 1) * predictions[Key.each_true].to_numpy()[:, None]
    ).std()
    return compositions, element_data


def mean_abs_error_by_element(
    compositions: pd.DataFrame, errors: pd.Series
) -> pd.Series:
    """Average absolute errors over predictions available for each element."""
    presence = compositions.notna()
    # NumPy floats since bool * double[pyarrow] raises a TypeError
    abs_errors = errors.abs().astype(float)
    return (
        presence.mul(abs_errors, axis="index").sum()
        / presence.mul(abs_errors.notna(), axis="index").sum()
    )


def mean_fraction_weighted_abs_error(
    fractions: pd.DataFrame, errors: pd.Series
) -> pd.Series:
    """Per-element mean absolute error, weighting each structure containing the
    element by its atomic fraction: sum(fraction * |error|) / sum(fraction) over
    structures with a prediction.
    """
    # NumPy floats so nullable and pyarrow errors multiply like float64
    abs_errors = errors.abs().astype(float)
    return (
        fractions.mul(abs_errors, axis="index").sum()
        / fractions.mul(abs_errors.notna(), axis="index").sum()
    )
