"""Shape guard for the committed data-only figure payloads in site/src/figs.

The Svelte pages type these payloads via the ambient module declarations in
site/src/figs/payloads.d.ts, so shape drift between the Python exporters and the site
only surfaces as broken figures. These tests mirror payloads.d.ts and fail fast.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import operator
import os
import re
import zipfile
from collections.abc import Callable
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest

from matbench_discovery import ROOT, SITE_FIG_DATA, file_digest, site_payloads
from matbench_discovery.enums import DataFiles, Model, TestSubset
from matbench_discovery.metrics.discovery import MAX_E_FORM_ERROR
from scripts.site_payloads import relaxations
from scripts.site_payloads.kappa_103_analysis import row_flag


def reject_json_constant(const: str) -> None:
    """Reject NaN/Infinity literals in JSON figure payloads."""
    raise ValueError(f"non-finite JSON constant {const!r}")


def load_payload(name: str, directory: str = SITE_FIG_DATA) -> dict[str, Any]:
    """Load a payload by stem from ``<name>.json.gz`` or ``<name>.jsonl``."""
    # the exporter writes allow_nan=False, so NaN/Infinity here means drift
    path = f"{directory}/{name}.json.gz"
    if os.path.isfile(path):
        with gzip.open(path) as file:
            return json.load(file, parse_constant=reject_json_constant)
    base, models = site_payloads.read_jsonl_payload(f"{directory}/{name}.jsonl")
    return base | base["derived"] | {"models": models}


def assert_num_list(values: object, *, length: int | None = None) -> None:
    """Assert a list of finite numbers (None allowed for gaps), optionally sized."""
    assert isinstance(values, list), f"expected list, got {type(values)=}"
    assert values, "expected non-empty list"
    # None marks a gap; every other entry must be a finite number. The exporter writes
    # allow_nan=False, so NaN/Infinity here means corruption - reject it on the .jsonl
    # path too (load_payload can't apply json's parse_constant guard line-by-line).
    assert all(
        val is None or (isinstance(val, (int, float)) and math.isfinite(val))
        for val in values
    )
    if length is not None:
        assert len(values) == length, f"expected {length=}, got {len(values)}"


def assert_xy(obj: dict[str, Any], *, bar_width: bool = False) -> None:
    """Assert an XY (or HistBins) payload fragment with matching lengths."""
    assert_num_list(obj["x"])
    assert_num_list(obj["y"], length=len(obj["x"]))
    if bar_width:
        assert isinstance(obj["bar_width"], (int, float))


def assert_models(
    payload: dict[str, Any], *keys: str, n_min: int = 2
) -> list[dict[str, Any]]:
    """Assert a {models: [...]} payload where each entry has (at least) ``keys``."""
    models = payload["models"]
    assert len(models) >= n_min, f"expected >= {n_min} models, got {len(models)}"
    for entry in models:
        for key in keys:
            assert key in entry, f"model {entry['label']!r} missing {key!r}"
    return models


def test_no_orphan_payloads() -> None:
    """Every committed payload has a shape test below (and thus a consumer page)."""
    aggregates: set[str] = set()  # gzipped <name>.json.gz (static payloads)
    jsonl: set[str] = set()  # line-delimited <name>.jsonl (multi-model payloads)
    for entry in os.listdir(SITE_FIG_DATA):
        if entry.endswith(".json.gz"):
            aggregates.add(entry.removesuffix(".json.gz"))
        elif entry.endswith(".jsonl"):
            jsonl.add(entry.removesuffix(".jsonl"))
    # a payload is EITHER a gzipped aggregate or a .jsonl, never both (a stray leftover
    # aggregate beside a .jsonl would reintroduce the merge conflict .jsonl avoids)
    assert not (both := aggregates & jsonl), f"both aggregate and jsonl: {both}"
    on_disk = aggregates | jsonl
    assert on_disk == set(EXPECTED_PAYLOADS), (
        f"unexpected={on_disk - set(EXPECTED_PAYLOADS)}, "
        f"missing={set(EXPECTED_PAYLOADS) - on_disk}"
    )


def check_per_element_each_errors() -> None:
    """Per-element errors hold one value (or gap) per element."""
    payload = load_payload("per-element-each-errors")
    assert_num_list(list(payload["mp_occurrences"].values()))
    assert_num_list(list(payload["test_set_standard_deviation"].values()))
    columns = payload["models"]
    assert len(columns) > 10, f"expected >10 columns, got {len(columns)}"
    for column in columns:
        assert isinstance(column["model_key"], str)
        assert_num_list(list(column["values"].values()))


def check_box_hull_dist_errors() -> None:
    """Each model has the q05, q25, median, q75 and q95 error."""
    for model in assert_models(load_payload("box-hull-dist-errors")):
        assert_num_list(model["quantiles"], length=5)


def check_cumulative_precision_recall() -> None:
    """Precision and recall share the model's x values."""
    payload = load_payload("cumulative-precision-recall")
    assert payload["n_stable"] > 10_000
    for model in assert_models(payload):
        assert_num_list(model["x"])
        assert_num_list(model["precision"], length=len(model["x"]))
        assert_num_list(model["recall"], length=len(model["x"]))
        discovery = Model.from_ref(model["model_key"]).metrics["discovery"]
        published = discovery["unique_prototypes"]
        n_pred_stable = published["TP"] + published["FP"]
        end = [n_pred_stable, published["Precision"], published["Recall"]]
        assert model["end"] == pytest.approx(end, rel=0, abs=6e-4), model["model_key"]


def check_roc_models() -> None:
    """ROC curves have matching axes and beat random guessing."""
    for model in assert_models(load_payload("roc-models"), "auc"):
        assert 0.5 < model["auc"] <= 1
        assert_num_list(model["fpr"])
        assert_num_list(model["tpr"], length=len(model["fpr"]))


def check_rolling_mae() -> None:
    """Rolling errors share the payload's x values."""
    payload = load_payload("rolling-mae-vs-hull-dist")
    assert_num_list(payload["x"])
    for model in assert_models(payload):
        assert_num_list(model["y"], length=len(payload["x"]))
        assert 0 < min(model["y"]) <= max(model["y"]) <= MAX_E_FORM_ERROR
    assert_xy(payload["density"])


def check_hist_clf() -> None:
    """Each class has one count per shared bin."""
    payload = load_payload("hist-clf-pred-hull-dist")
    assert_num_list(payload["bin_centers"])
    n_bins = len(payload["bin_centers"])
    for model in assert_models(payload, "f1"):
        for clf in ("tp", "fn", "fp", "tn"):
            assert_num_list(model[clf], length=n_bins)


def test_hist_clf_f1_matches_registry() -> None:
    """hist-clf payload F1s match their YAML F1 within rounding (3 vs 4 decimals)."""
    for record in load_payload("hist-clf-pred-hull-dist")["models"]:
        yaml_metrics = Model.from_ref(record["model_key"]).metrics["discovery"]
        yaml_f1 = yaml_metrics[TestSubset.uniq_protos.value]["F1"]
        assert record["f1"] == pytest.approx(yaml_f1, abs=5.5e-4), record


def check_element_prevalence() -> None:
    """Each model has one error per listed element."""
    payload = load_payload("element-prevalence-vs-error")
    elements = payload["elements"]
    assert all(isinstance(el, str) for el in elements)
    assert_num_list(payload["occurrences"], length=len(elements))
    for model in assert_models(payload):
        assert set(model) == {"model_key", "label", "input_artifacts", "y"}
        assert_num_list(model["y"], length=len(elements))


def check_hist_wbm_hull_dist() -> None:
    """Stable and unstable bins are separate histograms."""
    payload = load_payload("hist-wbm-hull-dist")
    assert_xy(payload["stable"])
    assert_xy(payload["unstable"])
    assert isinstance(payload["bar_width"], float)
    assert payload["std"] > 0


def check_spacegroup_sunbursts() -> None:
    """Sunbursts are parallel arrays rooted at 7 crystal systems."""
    payload = load_payload("spacegroup-sunbursts")
    for key in ("mp", "wbm"):
        sunburst = payload[key]
        labels, parents = sunburst["labels"], sunburst["parents"]
        values, ids = sunburst["values"], sunburst["ids"]
        n_nodes = len(labels)
        assert len(parents) == len(values) == len(ids) == n_nodes > 0
        assert parents.count("") == 7  # the 7 crystal systems are the root nodes
        assert all(labels)
        assert all(val > 0 for val in values)
        assert len(set(ids)) == n_nodes  # ids unique


def check_arity_hist() -> None:
    """MP, MPtrj and WBM each have an arity histogram."""
    payload = load_payload("mp-vs-mp-trj-vs-wbm-arity-hist")
    assert len(payload["datasets"]) == 3  # MP, MPtrj, WBM
    for dataset in payload["datasets"]:
        assert_xy(dataset)


def check_mp_trj_hists() -> None:
    """MPtrj histograms have bar widths and a cumulative size share."""
    payload = load_payload("mp-trj-hists")
    for key in ("e-form", "forces", "stresses", "magmoms", "n-sites"):
        assert_xy(payload[key], bar_width=True)
    n_sites = payload["n-sites"]
    assert_num_list(n_sites["cumulative"], length=len(n_sites["x"]))
    assert n_sites["cumulative"][-1] == pytest.approx(1, abs=1e-4)


def check_element_counts() -> None:
    """Raw and normalized counts cover WBM and MP."""
    payload = load_payload("element-counts-mp-vs-wbm")
    for variant in ("raw", "normalized"):
        assert len(payload[variant]) == 2  # WBM + MP
        for series in payload[variant]:
            assert all(isinstance(symbol, str) for symbol in series["x"])
            assert_num_list(series["y"], length=len(series["x"]))


def check_sensitivity() -> None:
    """Five independent searches use one cohort per model."""
    payload = load_payload("symmetry-sensitivity")
    assert payload["tolerances"] == [1e-5, 1e-4, 1e-3, 1e-2, 1e-1]
    for model in assert_models(payload):
        count = model["n"]
        assert 0 < count <= 20_000 - model["overlapping"]
        assert sum(model["first_match"]) <= count
        assert model["first_match"][0] == model["recovered"][0] + model["preserved"][0]
        keys = ("changed", "recovered", "preserved", "stable_matches", "first_match")
        assert {key: len(model[key]) for key in keys} == dict.fromkeys(keys, 5)
        for idx, changed in enumerate(model["changed"]):
            assert 0 <= model["recovered"][idx] <= changed
            assert 0 <= model["preserved"][idx] <= count - changed
            assert 0 <= model["stable_matches"][idx] <= model["n_stable"] <= count


def check_kappa_103_analysis() -> None:
    """Per-material columns align and failure flags match values."""
    payload = load_payload("kappa-103-analysis")
    material_ids = payload["material_ids"]
    n_materials = len(material_ids)
    assert n_materials == 103
    assert all(isinstance(mid, str) and mid for mid in material_ids)
    assert all(isinstance(formula, str) for formula in payload["formulas"])
    assert len(payload["formulas"]) == n_materials
    assert len(payload["spg_nums"]) == n_materials
    assert all(1 <= spg <= 230 for spg in payload["spg_nums"])
    assert_num_list(payload["kappa_dft"], length=n_materials)
    kappa_dft = np.array(payload["kappa_dft"])
    for model in assert_models(payload, "freq_w1_mean", "freq_pairs"):
        for field in ("kappa_ml", "kappa_min", "srme", "freq_w1"):
            assert_num_list(model[field], length=n_materials)
        assert all(val is None or 0 <= val <= 2 for val in model["srme"])
        for field in ("imag_modes", "broken_sym", "max_steps", "below_floor"):
            flags = model[field]
            assert len(flags) == n_materials
            assert all(flag is None or isinstance(flag, bool) for flag in flags)
        floor_fraction = payload["identity"]["parameters"]["diffuson_floor_fraction"]
        for kappa, floor, flag in zip(
            model["kappa_ml"], model["kappa_min"], model["below_floor"], strict=True
        ):
            if kappa is not None and floor is not None:
                assert flag == (kappa < floor_fraction * floor)
        # materials that failed in every phonon run have no freq_pairs
        pairs = model["freq_pairs"]
        n_spectra = sum(dist is not None for dist in model["freq_w1"])
        n_pairs = n_spectra * len(payload["identity"]["parameters"]["qq_levels"])
        for spectra in pairs.values():
            assert_num_list(spectra, length=n_pairs)
        # materials without a spectrum only add to the mean
        mean_without_failures = sum(filter(None, model["freq_w1"])) / n_materials
        excess = model["freq_w1_mean"] - mean_without_failures
        assert excess > 0.01 if None in model["freq_w1"] else abs(excess) < 1e-4
        # the leaderboard's scores are means of these columns, failures count in full
        failed, kappa_ml = model["srme_censored"], np.array(model["kappa_ml"], float)
        rel_diffs = 2 * (kappa_ml - kappa_dft) / (kappa_ml + kappa_dft)
        rel_diffs[failed] = -2
        means = {
            "κ_SRME": np.mean([2 if val is None else val for val in model["srme"]]),
            "κ_SRE": np.mean(abs(rel_diffs)),
            "κ_SRD": np.mean(rel_diffs),
            "κ_failure_rate": np.mean(failed),
            "spectrum_w1": model["freq_w1_mean"],
        }
        metrics = Model.from_ref(model["model_key"]).metrics["phonons"]["kappa_103"]
        published = {key: metrics[key] for key in means}
        assert published == pytest.approx(means, rel=0, abs=6e-5), model["model_key"]


@pytest.mark.parametrize(
    ("value", "expected"),
    [(None, None), (float("nan"), None), (pd.NA, None), (1, True), (0, False)],
)
def test_kappa_103_analysis_row_flag(value: object, expected: bool | None) -> None:
    """Failure flags treat missing values as absent and present values as bools."""
    assert row_flag(pd.Series({"flag": value}), "flag") is expected


def check_relaxations() -> None:
    """Vote columns must track the model order and current data versions."""
    with open(relaxations.MANIFEST_PATH, encoding="utf-8") as file:
        manifest = json.load(file)
    data = load_payload("relaxation-transitions")
    assert manifest["sources"] == {
        ref.name: ref.yaml[ref.name]["md5"] for ref in relaxations.WBM_FILES
    }
    expected = [
        (model.key, model.metrics["geo_opt"]["symprec=1e-5"]["analysis_file"]["md5"])
        for model in Model.active()
        if model.has_geo_opt_analysis
    ]
    for part in (manifest, data):
        assert list(part["models"].items()) == expected
        assert part["covered"] == data["covered"]
    prefix = f"{relaxations.ASSET_PREFIX}-base"
    asset = manifest["base"]["asset"]
    assert re.fullmatch(rf"{prefix}-[0-9a-f]{{16}}\.json\.gz", asset)
    assert re.fullmatch(r"[0-9a-f]{64}", manifest["base"]["sha256"])
    assert len(data["transitions"]) == 2
    for subsets in data["transitions"]:
        totals = {subset["key"]: subset["total"] for subset in subsets}
        assert totals["stable"] + totals["sensitive"] == totals["all"]
        assert totals["more"] + totals["equal"] + totals["fewer"] == totals["all"]
        for subset in subsets:
            outcomes = subset["outcomes"]
            assert len(outcomes) == 3
            for outcome in outcomes:
                assert len(outcome["counts"]) == len(data["models"])
                assert [bool(count) for count in outcome["counts"]] == [
                    bool(example) for example in outcome["examples"]
                ]
            for counts in zip(*(row["counts"] for row in outcomes), strict=True):
                assert sum(counts) == subset["total"]
    blocks = load_payload("relaxation-blocks")
    for kind in ("initial", "relaxed"):
        previous, end = (0, 0), 0
        for first, start, stop, digest in blocks[kind]:
            key = tuple(map(int, first.split("-")[1:]))
            assert previous < key
            assert end < start < stop
            assert len(digest) == 64
            previous, end = key, stop


def test_transition_pairs_break_ties_by_space_groups() -> None:
    """Of 17 equally common transitions, the 15 with the smallest group pairs show."""
    starts = np.arange(17, 0, -1)  # listed largest first
    initial, dft = starts, starts + 100
    ids = pd.Index([f"wbm-1-{idx}" for idx in range(17)])
    stable = np.ones(17, dtype=bool)
    subsets = relaxations.transitions(ids, initial, dft, dft[:, None], stable)
    pairs = [entry["key"] for entry in subsets if "-" in entry["key"]]
    assert pairs == [f"{start}-{start + 100}" for start in range(1, 16)]


def test_build_explorer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Votes, manifest, transition outcomes and ID ranges of a three-model roster."""
    ids = ["wbm-1-1", "wbm-1-2", "wbm-1-3", "wbm-1-5", "wbm-2-1"]
    formulas = ["Fe", "FeO", "O2", "K", "K1 Cl1"]
    # starting and DFT space groups per material at 1e-2, then at 1e-5 Å
    initial = [[221, 47, 221, 2, 1]] * 2
    dft = [[221, 221, 47, 2, 2], [221, 221, 2, 2, 2]]
    groups = {  # per material at both precisions
        "a": [[221, 221], [221, 221], [47, 2], [1, 1], [2, 2]],
        "b": [[221, 221], [47, 47], [47, 221], [1, 1], [2, 2]],
        "c": [[221, 221], [1, 1], [47, 47], [1, 1]],  # no wbm-2-1: not covered
    }
    frames = {
        (key, prec): pd.DataFrame({"spg_num": votes}, index=ids[: len(rows)])
        for key, rows in groups.items()
        for prec, votes in zip((1e-2, 1e-5), zip(*rows, strict=True), strict=True)
    }
    models = [
        SimpleNamespace(
            key=key,
            metrics={"geo_opt": {"symprec=1e-5": {"analysis_file": {"md5": key * 32}}}},
            has_geo_opt_analysis=True,
            geo_opt_analysis_path=key,
        )
        for key in groups
    ]
    references = [
        pd.DataFrame(dict(init_spg_num=start, spg_num=end), index=ids)
        for start, end in zip(initial, dft, strict=True)
    ]
    summary = pd.DataFrame({"material_id": ids, "formula": formulas})
    summary.to_csv(tmp_path / "wbm_summary", index=False)
    for name in ("wbm_initial_atoms", "wbm_relaxed_atoms"):
        with zipfile.ZipFile(tmp_path / name, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr("wbm-1-1--wbm-2-1.extxyz", name)
    data_path = property(lambda source: f"{tmp_path}/{source.name}")
    monkeypatch.setattr(DataFiles, "path", data_path)
    monkeypatch.setattr(Model, "active", lambda: models)
    for name, stub in dict(
        SITE_FIG_DATA=str(tmp_path),
        ASSET_DIR=str(tmp_path),
        MANIFEST_PATH=str(tmp_path / "manifest.json"),
        # the paired layout and its checks are covered by tests/test_symmetry.py
        read_symmetry_file=lambda key, prec, columns: frames[key, prec][list(columns)],
        load_reference=lambda: dict(enumerate(references)),
    ).items():
        monkeypatch.setattr(relaxations, name, stub)

    # votes of an earlier build, which a failed ingest would go back to
    earlier = tmp_path / f"{relaxations.ASSET_PREFIX}-base-{'0' * 16}.json.gz"
    earlier.write_bytes(b"old")
    relaxations.build_explorer()
    assert earlier.exists()
    manifest = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    versions = {key: key * 32 for key in groups}
    asset_path = tmp_path / manifest["base"]["asset"]
    assert manifest == dict(
        asset_prefix=relaxations.ASSET_PREFIX,
        base=dict(asset=asset_path.name, sha256=file_digest(str(asset_path))),
        model_assets={},
        models=versions,
        covered=4,
        recipe=relaxations.RECIPE,
        sources={ref.name: ref.yaml[ref.name]["md5"] for ref in relaxations.WBM_FILES},
    )
    blocks = load_payload("relaxation-blocks", str(tmp_path))
    assert [row[0] for row in blocks["initial"]] == ["wbm-1-1"]
    data = load_payload("relaxation-transitions", str(tmp_path))
    assert (data["models"], data["covered"]) == (versions, 4)
    with gzip.open(asset_path) as file:
        votes = json.load(file)
    # a string per material: starting and DFT groups, then each model's, per tolerance
    rows = [[ord(char) - ord("0") for char in row] for row in votes.pop("groups")]
    assert rows == [
        [221, 221, 221, 221, 221, 221, 221, 221, 221, 221],
        [47, 47, 221, 221, 221, 47, 1, 221, 47, 1],
        [221, 221, 47, 2, 47, 47, 47, 2, 221, 47],
        [2, 2, 2, 2, 1, 1, 1, 1, 1, 1],
        [1, 1, 2, 2, 2, 2, 0, 2, 2, 0],  # model c skipped wbm-2-1
    ]
    assert votes == dict(
        id_ranges=[[1, 1, 3], [1, 5, 5], [2, 1, 1]],
        formulas=["Fe", "FeO", "O2", "K", "K1Cl1"],
    )
    # Unchanged votes stay as published: another zlib build would compress them
    # differently.
    asset_path.unlink()
    relaxations.build_explorer()
    assert not asset_path.exists()
    assert json.loads((tmp_path / "manifest.json").read_text("utf-8")) == manifest
    coarse, fine = ({sub["key"]: sub for sub in subs} for subs in data["transitions"])
    assert list(coarse)[:5] == ["all", "stable", "sensitive", "more", "fewer"]
    assert len(coarse) == 7  # no change kept the operation count, so no "equal"
    more, fewer = "wbm-1-2", "wbm-1-3"
    # models that recovered DFT's group, kept the starting one, or found another
    assert coarse["all"] == dict(
        key="all",
        total=2,
        outcomes=[
            dict(counts=[2, 1, 1], examples=[more, fewer, fewer]),
            dict(counts=[0, 1, 0], examples=[None, more, None]),
            dict(counts=[0, 0, 1], examples=[None, None, more]),
        ],
    )
    assert fine["all"]["outcomes"] == [
        dict(counts=[2, 0, 0], examples=[more, None, None]),
        dict(counts=[0, 2, 0], examples=[None, more, None]),
        dict(counts=[0, 0, 2], examples=[None, None, more]),
    ]
    assert coarse["sensitive"]["outcomes"][0]["counts"] == [1, 1, 1]
    twins = {"more": "stable", "47-221": "stable", "221-47": "sensitive"}
    for key, twin in twins.items():
        assert coarse[key] == coarse[twin] | {"key": key}
    # the same JSON from another gzip encoder is not rewritten
    path = tmp_path / "relaxation-transitions.json.gz"
    other = gzip.compress(gzip.decompress(path.read_bytes()), mtime=1)
    path.write_bytes(other)
    relaxations.build_explorer()
    assert path.read_bytes() == other


def check_xy_models(name: str, *stat_keys: str) -> None:
    """Generic check: per-model x/y series plus data-derived stat fields."""
    for model in assert_models(load_payload(name), *stat_keys):
        assert_xy(model)


# payloads whose models are plain x/y series with the given stat fields
XY_MODEL_STATS = {
    "struct-rmsd-cdf": ("auc",),
    "sym-ops-diff-bar": ("sigma",),
}

EXPECTED_PAYLOADS = {
    **{
        name: partial(check_xy_models, name, *stats)
        for name, stats in XY_MODEL_STATS.items()
    },
    "box-hull-dist-errors": check_box_hull_dist_errors,
    "cumulative-precision-recall": check_cumulative_precision_recall,
    "roc-models": check_roc_models,
    "rolling-mae-vs-hull-dist": check_rolling_mae,
    "hist-clf-pred-hull-dist": check_hist_clf,
    "element-prevalence-vs-error": check_element_prevalence,
    "per-element-each-errors": check_per_element_each_errors,
    "hist-wbm-e-form-per-atom": lambda: assert_xy(
        load_payload("hist-wbm-e-form-per-atom"), bar_width=True
    ),
    "hist-wbm-hull-dist": check_hist_wbm_hull_dist,
    "spacegroup-sunbursts": check_spacegroup_sunbursts,
    "mp-vs-mp-trj-vs-wbm-arity-hist": check_arity_hist,
    "mp-trj-hists": check_mp_trj_hists,
    "mp-elemental-ref-energies": lambda: assert_xy(
        load_payload("mp-elemental-ref-energies")
    ),
    "element-counts-mp-vs-wbm": check_element_counts,
    "symmetry-sensitivity": check_sensitivity,
    "kappa-103-analysis": check_kappa_103_analysis,
    **dict.fromkeys(("relaxation-blocks", "relaxation-transitions"), check_relaxations),
}


@pytest.mark.parametrize("name", EXPECTED_PAYLOADS)
def test_payload_shape(name: str) -> None:
    """Each committed payload matches the shape its consumer page expects."""
    EXPECTED_PAYLOADS[name]()


# === staleness guards ===
# catch partial/stale payloads: a non-full regen silently drops models (as happened
# before the geo-opt CDF was refreshed from 7 to its full roster)

# all discovery figures share one roster: every active model with discovery metrics
DISCOVERY_PAYLOADS = (
    "box-hull-dist-errors",
    "cumulative-precision-recall",
    "roc-models",
    "rolling-mae-vs-hull-dist",
    "hist-clf-pred-hull-dist",
)


GEO_OPT_PAYLOADS = ("struct-rmsd-cdf", "sym-ops-diff-bar")
ELEMENT_PAYLOADS = {"element-prevalence-vs-error", "per-element-each-errors"}
PREDICTION_ROLES = {"generator", "payload_numerics"}
DISCOVERY_ROLES = PREDICTION_ROLES | {
    "prediction_errors",
    "prediction_loader",
    "stability_metrics",
}
RECIPE_ROLES = dict.fromkeys({*DISCOVERY_PAYLOADS, *ELEMENT_PAYLOADS}, DISCOVERY_ROLES)
RECIPE_ROLES |= {
    "symmetry-sensitivity": {"generator", "wbm_symmetry"},
    "struct-rmsd-cdf": PREDICTION_ROLES | {"geo_opt_metrics", "symmetry_reader"},
    "sym-ops-diff-bar": {"generator", "symmetry_reader"},
    "kappa-103-analysis": {
        "generator",
        "kappa_metrics",
        "payload_numerics",
        "phonon_reader",
        "phonon_schema",
        "thermal_conductivity",
    },
}


def test_multi_model_payload_provenance_matches_computation() -> None:
    """Every JSONL validates and hashes exactly its current computation sources."""
    paths = {
        name.removesuffix(".jsonl"): f"{SITE_FIG_DATA}/{name}"
        for name in os.listdir(SITE_FIG_DATA)
        if name.endswith(".jsonl")
    }
    assert set(paths) == set(RECIPE_ROLES)
    for name, path in paths.items():
        base, _models = site_payloads.read_jsonl_payload(path)
        identity = base["identity"]
        sources = identity["recipe"]["sources"]
        for source in sources:
            code = site_payloads.recipe_source_code(f"{ROOT}/{source['path']}")
            assert source["size"] == len(code), source["path"]
            assert source["sha256"] == hashlib.sha256(code).hexdigest(), name

        assert {source["role"] for source in sources} == RECIPE_ROLES[name], name
        if name in ELEMENT_PAYLOADS:
            benchmark_roles = {item["role"] for item in identity["benchmark_inputs"]}
            assert benchmark_roles == {"wbm_summary", "mp_element_occurrences"}, name
            assert "pymatgen" in base["audit"]["runtime"]["packages"]


def has_kappa_preds(model: Model) -> bool:
    """Whether a model has kappa_103 predictions."""
    phonons = model.metrics.get("phonons") or {}
    return bool((phonons.get("kappa_103") or {}).get("pred_file"))


SPLICE_HINT = (
    "Run `uv run --with-editable . scripts/ingest_model.py <your-model> "
    "--payloads-only` to splice your model's entries into the committed payloads "
    "(needs your own prediction files; the relaxation explorer also downloads "
    "every active model's symmetry Parquet once, about 390 MB)."
)
GEO_OPT_HINT = (
    "Run `uv run --with-editable . "
    "scripts/site_payloads/geo_opt_symmetry_rmsd.py --full-roster`."
)
has_geo_opt = operator.attrgetter("has_geo_opt_analysis")
ROSTER_CASES = [
    ("symmetry-sensitivity", has_geo_opt, SPLICE_HINT),
    *(
        (name, lambda model: bool(model.metrics.get("discovery")), SPLICE_HINT)
        for name in DISCOVERY_PAYLOADS
    ),
    *((name, has_geo_opt, GEO_OPT_HINT) for name in GEO_OPT_PAYLOADS),
    ("kappa-103-analysis", has_kappa_preds, SPLICE_HINT),
]


@pytest.mark.parametrize(("name", "has_task_data", "hint"), ROSTER_CASES)
def test_payload_covers_active_models(
    name: str, has_task_data: Callable[[Model], bool], hint: str
) -> None:
    """Each multi-model payload covers every active model with that task's data."""
    expected = {model.key for model in Model.active() if has_task_data(model)}
    assert len(expected) > 30, f"sanity: too few {name} models ({len(expected)})"
    keys = {model["model_key"] for model in load_payload(name)["models"]}
    assert keys == expected, (
        f"{name} roster drift: missing={expected - keys}, extra={keys - expected}. "
        f"{hint}"
    )


def test_struct_rmsd_cdf_matches_yaml_rmsd_auc() -> None:
    """The CDF legend AUC and the YAML RMSD AUC are one score on one test set."""
    for record in load_payload("struct-rmsd-cdf")["models"]:
        yaml_auc = Model.from_ref(record["model_key"]).metrics["geo_opt"]["rmsd_auc"]
        # payload keeps 3 significant digits, YAML 4 decimals
        assert record["auc"] == pytest.approx(yaml_auc, abs=6e-4), record["model_key"]
        # the CDF counts every test structure, so failures keep it below 100%
        assert record["y"][-1] < 1, record["model_key"]
