"""Tests for WBM summary and prediction loaders and reference-data conversions."""

import gzip
import json
from collections.abc import Iterator
from typing import Any
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd
import pytest

from matbench_discovery import TEST_FILES
from matbench_discovery import wbm as wbm_module
from matbench_discovery.enums import DataFiles, Key, Model, TestSubset
from matbench_discovery.metrics import element_errors
from matbench_discovery.metrics.discovery import ENERGY_DECIMALS
from matbench_discovery.wbm import (
    align_to_index,
    is_unique_wbm_prototype,
    load_df_wbm,
    load_wbm_preds,
    mask_e_form_outliers,
    mp2020_corrected,
    wbm_elemental_ref_energies,
)

WBM_IDS = ["wbm-1-1", "wbm-1-2", "wbm-1-3"]  # first 3 rows of load_df_wbm()


def test_load_df_wbm() -> None:
    """The cached WBM dataframe has its expected shape, index and core columns."""
    df_wbm = load_df_wbm()
    assert load_df_wbm() is df_wbm
    assert df_wbm.shape == (256_963, 18)
    assert df_wbm.index[:3].tolist() == WBM_IDS
    assert df_wbm.index.name == Key.mat_id
    assert set(df_wbm) > {
        *(Key.formula, Key.mat_id, Key.bandgap_pbe, Key.e_form_dft, Key.each_true),
        *(Key.init_protostructure_spglib, Key.protostructure_spglib),
    }
    # pred_hull_dist sums on this grid, so it must not round the reference labels
    for col in (Key.each_true, Key.e_form_dft):
        pd.testing.assert_series_equal(
            df_wbm[col], df_wbm[col].round(ENERGY_DECIMALS), check_exact=True
        )


def test_wbm_reference_and_unique_prototypes() -> None:
    """Rounded WBM reference energies; lowest-energy novel relaxed prototypes."""
    assert wbm_elemental_ref_energies()["Fe"] == -8.4700
    rows = ["less stable", "more stable", "known", "same energy"]
    summary = pd.DataFrame(
        {
            Key.init_protostructure_spglib: ["A", "B", "C", "D"],
            Key.protostructure_spglib: ["A", "A", "C", "A"],
            Key.each_wbm: [0.5, 0.1, -0.3, 0.1],
        },
        index=rows,
    )
    mask = is_unique_wbm_prototype(summary, pd.Series(["C"]))
    assert mask.to_dict() == dict(zip(rows, [False, True, False, False], strict=True))
    # duplicate IDs silently paired energy-sorted flags by position: [True, False, ...]
    summary = summary.iloc[:3].set_axis(["same ID", "same ID", "known"])
    with pytest.raises(ValueError, match=r"duplicate IDs: \['same ID'\]"):
        is_unique_wbm_prototype(summary, pd.Series(["C"]))
    # NaN labels compare equal in duplicated(): only one of them was kept as unique
    summary = summary.set_axis(["no label 1", "no label 2", "known"])
    summary.loc[summary.index[:2], Key.protostructure_spglib] = np.nan
    with pytest.raises(
        ValueError, match=r"2 summary rows have no .* label: \['no label 1', 'no la"
    ):
        is_unique_wbm_prototype(summary, pd.Series(["C"]))


def test_df_wbm_mp2020_corrections_match_current_scheme() -> None:
    """mp2020_corrected matches stored WBM corrections; rejects incompatible entries."""
    # wbm-1-50918, wbm-2-6782, wbm-3-10115 changed with pymatgen#3803's
    # strict_anions="require_bound" default, wbm-1-56 kept its nonzero correction
    mat_ids = {"wbm-1-56", "wbm-1-50918", "wbm-2-6782", "wbm-3-10115"}
    entries: dict[str, dict[str, Any]] = {}
    with gzip.open(DataFiles.wbm_computed_structure_entries.path, "rt") as file:
        for line in file:
            if line[16:40].split('"')[0] in mat_ids:  # skip json.loads of other rows
                record = json.loads(line)
                entries[record[Key.mat_id]] = record[Key.computed_structure_entry]
    assert set(entries) == mat_ids
    cses = [entries[mat_id] for mat_id in sorted(mat_ids)]
    df_corr = mp2020_corrected(cses)
    assert list(df_corr.index) == sorted(mat_ids)
    stored = load_df_wbm().loc[sorted(mat_ids), "e_correction_per_atom_mp2020"]
    np.testing.assert_allclose(df_corr.correction_per_atom, stored, rtol=0, atol=1e-6)
    for (mat_id, row), cse in zip(df_corr.iterrows(), cses, strict=True):
        n_atoms = sum(cse["composition"].values())
        assert row.composition == cse["composition"], mat_id
        assert row.uncorrected_energy == cse["energy"], mat_id
        assert row.energy_per_atom == pytest.approx(
            cse["energy"] / n_atoms + row.correction_per_atom, rel=0, abs=1e-12
        )

    incompatible = cses[0] | {
        "parameters": cses[0]["parameters"] | {"run_type": "r2SCAN"}
    }
    with pytest.raises(ValueError, match="1 entries incompatible with MP2020"):
        mp2020_corrected([incompatible])


@pytest.fixture
def mock_wbm_preds() -> Iterator[Mock]:
    """Serve 499 MACE-MPA-0 WBM preds per model, yield resolve_verified_file mock."""
    df_mock = pd.read_csv(f"{TEST_FILES}/mock-wbm-energy-preds.csv.gz").rename(
        columns={str(Key.formation_energy_per_atom): str(Key.e_form_pred)}
    )
    with (
        patch(
            "matbench_discovery.enums.resolve_verified_file",
            side_effect=lambda abs_path, **_kwargs: abs_path,
        ) as resolve_file,
        patch.object(
            wbm_module.pd, "read_csv", side_effect=lambda *_a, **_kw: df_mock.copy()
        ),
    ):
        yield resolve_file


@pytest.mark.parametrize(
    ("models", "max_e_form_error"),
    [
        ([], None),
        (["wrenformer"], None),
        (["wrenformer"], 5.0),
        (["wrenformer"], 0.1),
    ],
)
def test_load_wbm_preds(
    models: list[str],
    max_e_form_error: float | None,
    mock_wbm_preds: Mock,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Model selection and outlier thresholds preserve the canonical WBM rows."""
    df_wbm_preds = load_wbm_preds(
        models=models, max_e_form_error=max_e_form_error, pbar=False
    )
    assert mock_wbm_preds.call_count == len(models)
    df_wbm = load_df_wbm()
    assert len(df_wbm_preds) == len(df_wbm)

    assert list(df_wbm_preds) == list(df_wbm) + [Model[model].key for model in models]
    assert df_wbm_preds.index.name == Key.mat_id

    for model_name in models:
        model = Model[model_name]
        if max_e_form_error is not None:
            error = abs(df_wbm_preds[model.key] - df_wbm_preds[Key.e_form_dft])
            n_kept = df_wbm_preds[model.key].notna().sum()
            assert np.all(error[~error.isna()] <= max_e_form_error)
            assert 0 < n_kept < 499 if max_e_form_error < 1 else n_kept == 499
            # the count line reports exactly the masked predictions, none if 0
            n_masked_msg = f"{499 - n_kept:,} of 499 unrealistic preds for {model_name}"
            assert (n_masked_msg in capsys.readouterr().out) == (n_kept < 499)
        else:
            assert df_wbm_preds[model.key].notna().sum() == 499


def test_load_wbm_preds_mock_data_models(mock_wbm_preds: Mock) -> None:
    """Default loading selects active models; inactive ones load by any ref."""
    inactive_model = Model["alphanet_v1_mptrj"]
    inactive_model_refs = (inactive_model, inactive_model.name, inactive_model.label)
    df_default = load_wbm_preds(pbar=False)
    inactive_cols = [
        list(load_wbm_preds(models=[model_ref], pbar=False))
        for model_ref in inactive_model_refs
    ]

    default_cols = list(df_default)
    df_wbm = load_df_wbm()
    assert default_cols == [*df_wbm, *(model.key for model in Model.active())]
    assert set(default_cols).isdisjoint(
        model.key for model in Model if not model.is_active
    )
    assert inactive_cols == [[*df_wbm, inactive_model.key]] * len(inactive_model_refs)
    n_loads = len(Model.active()) + len(inactive_model_refs)
    assert mock_wbm_preds.call_count == n_loads
    assert df_default[Model["mace_mpa_0"].key].notna().any()


@pytest.mark.network
def test_load_wbm_preds_max_e_form_error() -> None:
    """Tighter outlier thresholds monotonically increase missing predictions."""
    model = Model["mace_mp_0"]
    df_no_threshold = load_wbm_preds(models=[model], max_e_form_error=None)
    df_high_threshold = load_wbm_preds(models=[model], max_e_form_error=10)
    df_low_threshold = load_wbm_preds(models=[model], max_e_form_error=0.1)

    missing_counts = [
        frame[model.key].isna().sum()
        for frame in (df_no_threshold, df_high_threshold, df_low_threshold)
    ]
    assert missing_counts[0] == 38
    assert missing_counts == sorted(missing_counts)


def test_load_wbm_preds_errors() -> None:
    """Test error handling in load_wbm_preds function."""
    with pytest.raises(ValueError, match="not found in Model"):
        load_wbm_preds(models=["InvalidModel"])

    for threshold in (-1, float("nan")):  # NaN would mask nothing
        with pytest.raises(ValueError, match=f"max_e_form_error={threshold} must"):
            load_wbm_preds(max_e_form_error=threshold)


@pytest.mark.parametrize(
    ("pred", "dft", "expected"),
    [
        (1.0, 6.0, 1.0),  # error exactly at the threshold is kept
        (1.0, 6.0 + 1e-9, float("nan")),  # just past it is masked
        (-4.0, 1.0, -4.0),  # negative error at the threshold is kept
        (float("nan"), 1.0, float("nan")),  # missing prediction stays missing
        (1.0, float("nan"), 1.0),  # no DFT reference: nothing to compare, kept
        (float("inf"), 1.0, float("nan")),  # infinite errors are masked
        (float("-inf"), 1.0, float("nan")),
    ],
)
def test_mask_e_form_outliers(pred: float, dft: float, expected: float) -> None:
    """Errors above (not at) the threshold become NaN, paired by index label."""
    # shuffled DFT index: inputs must pair by label, not position
    preds = pd.Series([pred, 0.0], index=["wbm-a", "wbm-b"])
    e_form_dft = pd.Series([0.0, dft], index=["wbm-b", "wbm-a"])
    masked = mask_e_form_outliers(preds, e_form_dft, max_e_form_error=5.0)
    assert masked.index.tolist() == ["wbm-a", "wbm-b"]
    np.testing.assert_equal(masked.to_numpy(), [expected, 0.0])
    for threshold in (-1, float("nan")):
        with pytest.raises(ValueError, match=f"max_e_form_error={threshold} must"):
            mask_e_form_outliers(preds, e_form_dft, max_e_form_error=threshold)


@pytest.mark.parametrize(
    ("values", "kwargs", "expected"),
    [
        ({"b": 2.0, "a": 1.0}, {}, [1.0, 2.0]),  # reordered to the reference
        ({"a": 1.0}, dict(allow_missing=True), [1.0, float("nan")]),  # missing -> NaN
        ({"a": 1.0}, {}, r"values lacks 1 reference labels: \['b'\]"),
        ({"a": 1.0, "x": 3.0}, {}, r"values has 1 labels not in the reference"),
    ],
)
def test_align_to_index(
    values: dict[str, float], kwargs: dict[str, Any], expected: list | str
) -> None:
    """Values reorder to the reference by label; unmatched labels raise."""
    reference = pd.Index(["a", "b"])
    if isinstance(expected, str):
        with pytest.raises(ValueError, match=expected):
            align_to_index(pd.Series(values), reference, label="values", **kwargs)
        return
    aligned = align_to_index(pd.Series(values), reference, label="values", **kwargs)
    assert aligned.index.equals(reference)
    assert aligned.tolist() == pytest.approx(expected, nan_ok=True)
    # duplicates on either side can't be aligned, even with identical labels
    for duplicated, name in ((pd.Index(["a", "a"]), "reference"), (reference, "v")):
        with pytest.raises(ValueError, match=f"{name} has 1 duplicate labels"):
            align_to_index(
                pd.Series([1.0, 2.0], index=["a", "a"]), duplicated, label="v"
            )


@pytest.mark.parametrize(
    ("pred_cols", "error"),
    [
        # a missing ID column used to be reported as a missing e_form_per_atom column
        ({"mat_id": WBM_IDS, "e_form_per_atom": 0.1}, r"no \['material_id'\] column"),
        ({Key.mat_id: WBM_IDS, "e_form": 0.1}, r"no \['e_form_per_atom'\] column"),
        ({Key.mat_id: WBM_IDS, "e_form_per_atom": 0.1}, None),
        # IDs outside the test set (here a material dropped for |e_form| > 5 eV/atom)
        # used to be dropped, leaving all-missing predictions for foreign IDs
        (
            {Key.mat_id: [*WBM_IDS, "wbm-1-12142"], "e_form_per_atom": 0.1},
            r"1 labels not in the reference: \['wbm-1-12142'\]",
        ),
    ],
)
def test_load_wbm_preds_validates_pred_file(
    pred_cols: dict[str, Any], error: str | None
) -> None:
    """Prediction files need ID and energy columns and unique, known WBM IDs."""
    with (
        patch(
            "matbench_discovery.enums.resolve_verified_file",
            side_effect=lambda abs_path, **_kwargs: abs_path,
        ),
        patch.object(wbm_module.pd, "read_csv", return_value=pd.DataFrame(pred_cols)),
    ):
        if error is None:
            preds_col = load_wbm_preds(models=["alignn"], pbar=False).iloc[:, -1]
            assert preds_col.dropna().index.tolist() == WBM_IDS
        else:
            with pytest.raises(ValueError, match=error):
                load_wbm_preds(models=["alignn"], pbar=False)


@pytest.mark.parametrize(
    "subset",
    [
        "unique_prototypes",
        TestSubset.uniq_protos,
        TestSubset.full_test_set,
        "full_test_set",
        ["wbm-1-1", "wbm-1-2"],
        pd.Index(["wbm-1-1", "wbm-1-2"]),
        None,
    ],
)
def test_load_wbm_preds_subset(
    subset: str | TestSubset | list[str] | pd.Index | None, mock_wbm_preds: Mock
) -> None:
    """Subset selectors return exactly the requested WBM material IDs."""
    # Default model selection is covered above; one prediction column exercises
    # subsetting without loading every model for each selector.
    model = Model["mace_mpa_0"]
    df_subset = load_wbm_preds(models=[model], subset=subset, pbar=False)
    assert mock_wbm_preds.call_count == 1
    df_wbm = load_df_wbm()
    if subset is None or (isinstance(subset, str) and subset == "full_test_set"):
        expected_index = df_wbm.index
    elif isinstance(subset, list | pd.Index):
        expected_index = df_wbm.loc[subset].index
    else:
        expected_index = df_wbm.query(Key.uniq_proto).index
    assert df_subset.index.equals(expected_index)
    assert list(df_subset) == [*df_wbm, model.key]
    assert df_subset[model.key].notna().any()


def test_prediction_errors_and_element_enrichment(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Prediction errors stay independent from optional per-element enrichment."""
    models = [Model["mace_mp_0"], Model["mace_mpa_0"]]
    raw = pd.DataFrame(
        {
            Key.formula: ["Fe2O3", "FeO"],
            Key.each_true: [0.1234, 0.4567],
            Key.e_form_dft: [-1.2344, -2.3456],
            models[0].key: [-1.1111, -2.1111],
            models[1].key: [-1.0111, -2.0111],
        },
        index=pd.Index(["wbm-1", "wbm-2"], name=Key.mat_id),
    )
    monkeypatch.setattr(element_errors, "load_wbm_preds", lambda **_kwargs: raw)

    predictions, errors = element_errors.load_prediction_errors(models)
    expected_errors = raw[[model.key for model in models]].sub(
        raw[Key.e_form_dft], axis="index"
    )
    pd.testing.assert_frame_equal(predictions, raw)  # unrounded, like the metrics
    pd.testing.assert_frame_equal(errors, expected_errors)

    monkeypatch.setattr(
        element_errors.pd,
        "read_json",
        lambda *_args, **_kwargs: pd.Series({"Fe": 10, "O": 20}),
    )
    compositions = element_errors.atomic_fractions(predictions[Key.formula])
    element_data = element_errors.element_benchmark_stats(
        compositions, predictions[Key.each_true]
    )
    assert compositions.to_dict("index") == {
        "wbm-1": {"Fe": 0.4, "O": 0.6},
        "wbm-2": {"Fe": 0.5, "O": 0.5},
    }
    assert element_data[element_errors.TRAIN_COUNT_COL].to_dict() == {"Fe": 10, "O": 20}
    assert element_data[element_errors.TEST_SET_STD_COL].to_dict() == pytest.approx(
        dict.fromkeys(("Fe", "O"), np.std([0.1234, 0.4567], ddof=1))
    )
    # reversed rows align by material ID; nullable errors match NumPy
    for dtype in ("float64", "Float64"):
        reversed_errors = pd.Series([None, -2.0], index=raw.index[::-1], dtype=dtype)
        assert element_errors.mean_abs_error_by_element(
            compositions.notna(), reversed_errors
        ).to_dict() == {"Fe": 2.0, "O": 2.0}
    # rows pair by label (see test_align_to_index): a foreign label would drop a row
    with pytest.raises(ValueError, match="errors has 1 labels not in the reference"):
        element_errors.mean_abs_error_by_element(
            compositions.notna(), pd.Series(1.0, index=["x", raw.index[0]])
        )

    # element-projected errors use atomic fractions, so Fe4O6 counts like Fe2O3;
    # absent elements and missing predictions don't enter the mean
    fractions = element_errors.atomic_fractions(
        pd.Series(["Fe2O3", "Fe4O6", "Li2O", "FeO"])
    )
    # the std covers only structures containing the element (Fe: not Li2O) and pairs
    # hull distances with structures by label, so reversed rows give the same stats
    each_true = pd.Series([0.1, 0.2, 0.7, 1.5])
    for hull_dists in (each_true, each_true.iloc[::-1]):
        stats = element_errors.element_benchmark_stats(fractions, hull_dists)
        assert stats[element_errors.TEST_SET_STD_COL]["Fe"] == pytest.approx(
            pd.Series([0.1, 0.2, 1.5]).std(), rel=1e-12
        )
    pd.testing.assert_series_equal(
        fractions.loc[0], fractions.loc[1], check_names=False
    )
    for dtype in ("float64", "Float64"):
        projected = element_errors.mean_abs_error_by_element(
            fractions, pd.Series([-0.5, 0.5, 0.3, None], dtype=dtype)
        )
        assert projected.to_dict() == pytest.approx(
            {"Fe": 0.5, "O": (2 * 0.6 * 0.5 + 0.3 / 3) / (2 * 0.6 + 1 / 3), "Li": 0.3}
        )
