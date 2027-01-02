"""Tests for geometry optimization metrics (RMSD AUC and symmetry changes vs DFT)."""

from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from matbench_discovery import artifact_path, file_digest
from matbench_discovery.enums import Key, Model
from matbench_discovery.metrics import geo_opt
from matbench_discovery.model_yaml import make_file_ref, round_trip_yaml
from tests.utils import patch_model_metadata

_GEO = "models/alignn/alignn/2026-07-01-geo-opt-moyo=0.4.2.parquet"
_GEO_RENAMED = "models/alignn/alignn/2026-07-02-geo-opt-moyo=0.4.2.parquet"


# order of the expected tuples in test_calc_geo_opt_metrics
SYM_METRIC_KEYS = (
    Key.symmetry_decrease,
    Key.symmetry_match,
    Key.symmetry_increase,
    Key.symmetry_lateral,
    Key.n_sym_ops_mae,
)


@pytest.mark.parametrize(
    ("spg_diffs", "n_sym_ops_diffs", "expected"),
    [
        ([0, 0, 0], [0, 0, 0], (0, 1, 0, 0, 0)),  # all matches
        ([-1, -2, -1], [-2, -4, -2], (1, 0, 0, 0, 8 / 3)),  # all decreases
        ([1, 2, 1], [1, 4, 2], (0, 0, 1, 0, 7 / 3)),  # all increases, e.g. P1->P-1
        ([0, 0, -1, 1, 0, 1], [0, 0, -2, 2, 0, 2], (1 / 6, 1 / 2, 1 / 3, 0, 1)),
        # space group changed with the same number of symmetry ops (e.g. Pbca->Pnma)
        ([1, -1, 0], [0, 0, 0], (0, 1 / 3, 0, 2 / 3, 0)),
        ([0, np.nan, 1], [0, np.nan, 2], (0, 0.5, 0.5, 0, 1)),  # some NaN values
        # a row missing only one diff can't be bucketed, so it is not a valid row
        ([0, 1, 1], [0, np.nan, 2], (0, 0.5, 0.5, 0, 1)),
        ([0, np.nan, 1], [0, 2, 2], (0, 0.5, 0.5, 0, 1)),
        # NaN in the middle: 5 valid rows with 1 match, 1 decrease, 3 increases
        (
            [0, 1, np.nan, -1, 2, 3],
            [0, 2, np.nan, -2, 4, 6],
            (1 / 5, 1 / 5, 3 / 5, 0, 14 / 5),
        ),
        # no valid symmetry rows: every symmetry metric is NaN, not a 0/0 crash
        ([np.nan] * 2, [np.nan] * 2, (np.nan,) * 5),
    ],
)
@pytest.mark.parametrize(
    ("rmsd_dtype", "sym_dtype"), [("float64", "float64"), ("Float64", "Int64")]
)
def test_calc_geo_opt_metrics(
    spg_diffs: list[float],
    n_sym_ops_diffs: list[float],
    expected: tuple[float, ...],
    rmsd_dtype: str,
    sym_dtype: str,
) -> None:
    """Test calc_geo_opt_metrics with various symmetry difference patterns."""
    # RMSD NaN pattern deliberately differs from the spg NaN pattern: n_structures
    # must count valid symmetry rows only, while the unmatched (NaN) RMSD and the
    # reference ID the model lacks both score 0 in rmsd_auc
    ids = [f"wbm-{idx}" for idx in range(len(spg_diffs))]
    rmsds = [0.01] * (len(spg_diffs) - 1) + [np.nan]
    df_geo_opt = pd.DataFrame(
        {
            Key.structure_rmsd_vs_dft: rmsds,
            Key.spg_num_diff: spg_diffs,
            Key.n_sym_ops_diff: n_sym_ops_diffs,
        },
        index=ids,
    )
    # an ID outside the test set is dropped, one the model lacks counts as a failure
    df_geo_opt.loc["not-in-test-set"] = [0.0, 0, 0]
    # nullable dtypes hold missing values as pd.NA, same metrics regardless
    df_geo_opt = df_geo_opt.astype(
        {
            Key.structure_rmsd_vs_dft: rmsd_dtype,
            Key.spg_num_diff: sym_dtype,
            Key.n_sym_ops_diff: sym_dtype,
        }
    )
    ref_ids = pd.Index([*ids, "missing-prediction"])

    # DFT changed the starting space group of every other material
    reference = pd.DataFrame({Key.spg_num: 10, Key.init_spg_num: 10}, index=ref_ids)
    reference.loc[ids[::2], Key.init_spg_num] = 9
    results = geo_opt.calc_geo_opt_metrics(df_geo_opt, reference)
    valid = pd.notna(spg_diffs) & pd.notna(n_sym_ops_diffs)
    matches = pd.Series(spg_diffs)[valid] == 0
    assert results["n_symmetry_changes"] == valid[::2].sum()
    for key, remainder in (("recovery", 0), ("preservation", 1)):
        rate = matches[matches.index % 2 == remainder].mean()
        assert results[f"symmetry_{key}"] == pytest.approx(rate, nan_ok=True)

    for key, expected_val in zip(SYM_METRIC_KEYS, expected, strict=True):
        assert results[str(key)] == pytest.approx(expected_val, nan_ok=True), key
    if results[str(Key.n_structures)]:  # the 4 buckets partition valid structures
        assert sum(results[str(key)] for key in SYM_METRIC_KEYS[:4]) == pytest.approx(1)
    # n_structures counts rows where both symmetry diffs are present
    assert results[str(Key.n_structures)] == valid.sum()
    expected_auc = (len(spg_diffs) - 1) * (1 - 0.01 / 0.05) / len(ref_ids)
    assert results[str(Key.rmsd_auc)] == pytest.approx(expected_auc, rel=1e-12)
    # a missing material index must not turn into an all-zero model score
    with pytest.raises(ValueError, match="no reference ID has an RMSD"):
        geo_opt.calc_geo_opt_metrics(df_geo_opt.reset_index(drop=True), reference)
    reference.loc[ids[0], Key.spg_num] = np.nan  # a scored row needs both groups
    if valid[0]:
        with pytest.raises(ValueError, match="Missing initial or DFT space group"):
            geo_opt.calc_geo_opt_metrics(df_geo_opt, reference)


@pytest.mark.parametrize(
    ("rmsds", "ref_ids", "expected"),
    [
        ([0.0, 0.0], ["a", "b"], 1.0),  # perfect reproduction of DFT
        ([0.025, 0.05], ["a", "b"], 0.25),  # half credit, and 0 at the cutoff
        ([0.2, np.nan], ["a", "b"], 0.0),  # beyond the cutoff and unmatched score 0
        ([0.0], ["a", "b"], 0.5),  # the missing reference ID scores 0
        ([0.0, 0.01], ["a"], 1.0),  # predictions outside the test set are ignored
    ],
)
def test_rmsd_auc(rmsds: list[float], ref_ids: list[str], expected: float) -> None:
    """rmsd_auc averages max(1 - rmsd/cutoff, 0) over all reference IDs."""
    series = pd.Series(rmsds, index=list("ab")[: len(rmsds)])
    assert geo_opt.rmsd_auc(series, pd.Index(ref_ids)) == pytest.approx(
        expected, rel=1e-12
    )


def test_rmsd_auc_equals_cdf_integral() -> None:
    """The closed form equals the normalized integral of the empirical CDF."""
    rng = np.random.default_rng(seed=0)
    rmsds = pd.Series(rng.exponential(0.02, 500))
    rmsds[rng.choice(500, 40, replace=False)] = np.nan
    ref_ids = pd.RangeIndex(550)  # 50 missing predictions
    grid = np.linspace(0, geo_opt.RMSD_AUC_CUTOFF, 2_000_001)
    cdf = np.searchsorted(np.sort(rmsds.dropna()), grid, side="right") / len(ref_ids)
    numeric = np.trapezoid(cdf, grid) / geo_opt.RMSD_AUC_CUTOFF
    # each CDF jump (total height <= 1) costs the trapezoid at most dx / 2 of area,
    # so the normalized error is <= dx / (2 * cutoff) = 2.5e-7 on this grid
    assert geo_opt.rmsd_auc(rmsds, ref_ids) == pytest.approx(numeric, abs=2.5e-7)


@pytest.mark.parametrize(
    ("rmsds", "ref_ids", "match"),
    [
        (pd.Series([0.0]), [], "at least one reference"),
        # a frame without its material_id index: integers never overlap material IDs
        (pd.Series([0.0, 0.0]), ["wbm-1", "wbm-2"], "no reference ID has an RMSD"),
        (
            pd.Series([np.nan], index=["wbm-1"]),
            ["wbm-1"],
            "no reference ID has an RMSD",
        ),
        (pd.Series([0.0], index=["wbm-1"]), ["wbm-1", "wbm-1"], "duplicate ref_ids"),
        (pd.Series([0.0, 0.1], index=["wbm-1"] * 2), ["wbm-1"], "duplicate rmsds"),
        (pd.Series([True], index=["wbm-1"]), ["wbm-1"], "must be floats"),
        (pd.Series([0.1, -0.05]), [0, 1], "negative RMSDs"),
    ],
)
def test_rmsd_auc_rejects_bad_input(
    rmsds: pd.Series, ref_ids: list[str], match: str
) -> None:
    """Malformed inputs raise instead of returning a plausible-looking score."""
    with pytest.raises(ValueError, match=match):
        geo_opt.rmsd_auc(rmsds, pd.Index(ref_ids, dtype=object))


# in the key order of model YAMLs, which a cached rescore must not change
_GEO_REF_WITH_META = dict(
    name=_GEO, md5="a" * 32, size=7, url="https://figshare.com/files/1"
)
_BLOCK = {
    Key.n_sym_ops_mae: 0.2,
    Key.symmetry_decrease: 0.3,
    Key.symmetry_match: 0.4,
    Key.symmetry_increase: 0.0,
    Key.symmetry_lateral: 0.0,
    Key.n_structures: 10,
    Key.n_symmetry_changes: 2,
    Key.symmetry_preservation: 0.5,
    Key.symmetry_recovery: 0.0,
}


@pytest.mark.parametrize(
    ("auc", "analysis_file_path", "existing_ref", "regenerated", "want_ref"),
    [
        (0.8, _GEO, None, True, make_file_ref(_GEO)),
        (0.0, _GEO_RENAMED, _GEO_REF_WITH_META, False, make_file_ref(_GEO_RENAMED)),
        (0.8, _GEO, _GEO_REF_WITH_META, False, _GEO_REF_WITH_META),
        (0.8, _GEO, _GEO_REF_WITH_META, True, make_file_ref(_GEO)),
    ],
    ids=["fresh", "renamed-file", "cached-keeps-ref", "overwritten-clears-ref"],
)
def test_write_geo_opt_metrics_to_yaml(
    auc: float,
    analysis_file_path: str,
    existing_ref: dict[str, object] | None,
    regenerated: bool,
    want_ref: dict[str, object],
    *,
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Test saving geometry optimization metrics to YAML files with edge cases."""
    model = Model["alignn"]
    real_yaml_path = Path(model.yaml_path)
    original = real_yaml_path.read_bytes()
    yaml_path = artifact_cache / "model.yml"
    prior_block = {"analysis_file": existing_ref} if existing_ref else {}
    prior = {
        "pred_file": {
            "name": "models/alignn/alignn/2026-07-01-geo-opt.jsonl.gz",
            "md5": "d" * 32,
        },
        "symprec=1e-2": prior_block,
        "symprec=1e-5": {**prior_block, "extra": 7},
    }
    with yaml_path.open("w", encoding="utf-8") as file:
        round_trip_yaml.dump({"metrics": {"geo_opt": prior}}, file)
    patch_model_metadata(monkeypatch, model, yaml_path=str(yaml_path))
    assert model.metrics["geo_opt"] == prior

    # scores are written with 4 decimals
    row: dict[str, float] = {
        **_BLOCK,
        Key.rmsd_auc: auc + 4e-5,
        Key.symmetry_match: 0.40004,
    }
    # a rate without rows is null: DFT changed every scored group, or none of them
    no_preserved = {Key.n_symmetry_changes: 10, Key.symmetry_preservation: np.nan}
    no_changed = {Key.n_symmetry_changes: 0, Key.symmetry_recovery: np.nan}
    scores = {
        1e-2: row | no_preserved,
        1e-5: row | no_changed | {Key.n_sym_ops_mae: 1.5},
    }
    write = partial(
        geo_opt.write_metrics_to_yaml,
        model,
        scores,
        regenerated=regenerated,
        analysis_input_md5="d" * 32,
    )
    # paths outside the cache's models/ dir are rejected before any YAML write
    prior_yaml = yaml_path.read_bytes()
    with pytest.raises(ValueError, match="must be inside"):
        write(analysis_file_path)
    assert yaml_path.read_bytes() == prior_yaml

    if regenerated:
        path = Path(artifact_path(analysis_file_path))
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"fresh paired analysis")
        want_ref = {
            **want_ref,
            "md5": file_digest(str(path), "md5"),
            "size": path.stat().st_size,
        }

    # the local cache path is recorded as its models/... artifact name
    written = write(artifact_path(analysis_file_path))
    block = {**_BLOCK, "analysis_file": want_ref}
    assert written == {
        "pred_file": prior["pred_file"],
        "analysis_input_md5": "d" * 32,
        "rmsd_auc": auc,
        "symprec=1e-2": block | no_preserved | {"symmetry_preservation": None},
        "symprec=1e-5": {
            **block,
            **no_changed,
            "extra": 7,
            "n_sym_ops_mae": 1.5,
            "symmetry_recovery": None,
        },
    }
    assert model.metrics["geo_opt"] == written
    stored = round_trip_yaml.load(yaml_path.read_text())["metrics"]["geo_opt"]
    assert stored == written
    if want_ref == existing_ref:  # a kept ref keeps its on-disk key order
        for key in ("symprec=1e-2", "symprec=1e-5"):
            assert list(stored[key]["analysis_file"]) == list(existing_ref)
    assert real_yaml_path.read_bytes() == original

    # Other predictions were registered before or while scoring these
    with pytest.raises(RuntimeError, match="Geometry changed"):
        write(artifact_path(analysis_file_path), analysis_input_md5="e" * 32)
    replaced = yaml_path.read_text().replace(
        "2026-07-01-geo-opt.jsonl.gz", "2026-07-02-geo-opt.jsonl.gz"
    )
    yaml_path.write_text(replaced)
    with pytest.raises(RuntimeError, match="Geometry changed"):
        write(artifact_path(analysis_file_path))
    assert yaml_path.read_text() == replaced
    # both precisions score the same structures
    scores[1e-5][Key.rmsd_auc] = auc + 0.1
    with pytest.raises(ValueError, match="RMSD score varies"):
        write(artifact_path(analysis_file_path))


@pytest.mark.parametrize("missing", [float("nan"), pd.NA])
@pytest.mark.parametrize("key", [Key.rmsd_auc, *_BLOCK])
def test_write_geo_opt_metrics_rejects_missing_values(
    key: Key, missing: float, artifact_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Missing metrics raise before the YAML is touched."""
    yaml_path = artifact_cache / "model.yml"
    yaml_path.write_text("metrics: {}\n", encoding="utf-8")
    patch_model_metadata(monkeypatch, Model["alignn"], yaml_path=str(yaml_path))
    row: dict[str, float] = {Key.rmsd_auc: 0.8, **_BLOCK}

    with pytest.raises(ValueError, match=rf"\['{key}'\] are missing"):
        geo_opt.write_metrics_to_yaml(
            Model["alignn"],
            {1e-2: row, 1e-5: row | {key: missing}},
            artifact_path(_GEO),
            regenerated=True,
            analysis_input_md5="d" * 32,
        )
    assert yaml_path.read_text(encoding="utf-8") == "metrics: {}\n"
