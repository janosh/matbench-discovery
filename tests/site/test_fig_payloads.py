"""Shape guard for the committed data-only figure payloads in site/src/figs.

The Svelte pages type these payloads via the ambient module declarations in
site/src/figs/payloads.d.ts, so shape drift between the Python exporters and the site
only surfaces as broken figures. These tests mirror site_payloads.d.ts and fail fast.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import operator
import os
import zipfile
from collections import Counter
from collections.abc import Callable
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest

from matbench_discovery import ROOT, SITE_FIG_DATA, site_payloads
from matbench_discovery.enums import DataFiles, Model, TestSubset
from matbench_discovery.model_yaml import symprec_key
from scripts.site_payloads import relaxations
from scripts.site_payloads.kappa_103_analysis import row_flag
from scripts.site_payloads.relaxations import WBM_FILES


def reject_json_constant(const: str) -> None:
    """Reject NaN/Infinity literals in JSON figure payloads."""
    raise ValueError(f"non-finite JSON constant {const!r}")


def load_payload(name: str) -> dict[str, Any]:
    """Load a committed payload by stem from ``<name>.json.gz`` or ``<name>.jsonl``."""
    # the exporter writes allow_nan=False, so NaN/Infinity here means drift
    path = f"{SITE_FIG_DATA}/{name}.json.gz"
    if os.path.isfile(path):
        with gzip.open(path) as file:
            return json.load(file, parse_constant=reject_json_constant)
    return site_payloads.read_jsonl_payload(f"{SITE_FIG_DATA}/{name}.jsonl")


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
    payload = load_payload("per-element-each-errors")
    assert_num_list(list(payload["mp_occurrences"].values()))
    assert_num_list(list(payload["test_set_standard_deviation"].values()))
    columns = payload["models"]
    assert len(columns) > 10, f"expected >10 columns, got {len(columns)}"
    for column in columns:
        assert isinstance(column["model_key"], str)
        assert_num_list(list(column["values"].values()))


def check_box_hull_dist_errors() -> None:
    for model in assert_models(load_payload("box-hull-dist-errors")):
        assert_num_list(model["quantiles"], length=5)  # q05, q25, median, q75, q95


def check_cumulative_precision_recall() -> None:
    payload = load_payload("cumulative-precision-recall")
    assert payload["n_stable"] > 10_000
    for model in assert_models(payload):
        assert_num_list(model["x"])
        assert_num_list(model["precision"], length=len(model["x"]))
        assert_num_list(model["recall"], length=len(model["x"]))
        assert_num_list(model["end"], length=3)


def check_roc_models() -> None:
    for model in assert_models(load_payload("roc-models"), "auc"):
        assert 0.5 < model["auc"] <= 1
        assert_num_list(model["fpr"])
        assert_num_list(model["tpr"], length=len(model["fpr"]))


def check_rolling_mae() -> None:
    payload = load_payload("rolling-mae-vs-hull-dist")
    assert_num_list(payload["x"])
    for model in assert_models(payload):
        assert_num_list(model["y"], length=len(payload["x"]))
    assert_xy(payload["density"])


def check_hist_clf() -> None:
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
    payload = load_payload("element-prevalence-vs-error")
    elements = payload["elements"]
    assert all(isinstance(el, str) for el in elements)
    assert_num_list(payload["occurrences"], length=len(elements))
    for model in assert_models(payload):
        assert set(model) == {"model_key", "label", "input_artifacts", "y"}
        assert_num_list(model["y"], length=len(elements))


def check_hist_wbm_hull_dist() -> None:
    payload = load_payload("hist-wbm-hull-dist")
    assert_xy(payload["stable"])
    assert_xy(payload["unstable"])
    assert isinstance(payload["bar_width"], float)
    assert payload["std"] > 0


def check_spacegroup_sunbursts() -> None:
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
    payload = load_payload("mp-vs-mp-trj-vs-wbm-arity-hist")
    assert len(payload["datasets"]) == 3  # MP, MPtrj, WBM
    for dataset in payload["datasets"]:
        assert_xy(dataset)


def check_mp_trj_hists() -> None:
    payload = load_payload("mp-trj-hists")
    for key in ("e-form", "forces", "stresses", "magmoms", "n-sites"):
        assert_xy(payload[key], bar_width=True)
    n_sites = payload["n-sites"]
    assert_num_list(n_sites["cumulative"], length=len(n_sites["x"]))
    assert n_sites["cumulative"][-1] == pytest.approx(1, abs=1e-4)


def check_element_counts() -> None:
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
        for key in (
            "changed",
            "recovered",
            "preserved",
            "stable_matches",
            "first_match",
        ):
            assert len(model[key]) == len(payload["tolerances"])
        for idx, changed in enumerate(model["changed"]):
            assert 0 <= model["recovered"][idx] <= changed
            assert 0 <= model["preserved"][idx] <= count - changed
            assert 0 <= model["stable_matches"][idx] <= model["n_stable"] <= count


def check_kappa_103_analysis() -> None:
    payload = load_payload("kappa-103-analysis")
    material_ids = payload["material_ids"]
    n_materials = len(material_ids)
    assert n_materials == 103
    assert all(isinstance(mid, str) and mid for mid in material_ids)
    assert all(isinstance(formula, str) for formula in payload["formulas"])
    assert len(payload["formulas"]) == n_materials
    assert len(payload["spg_nums"]) == n_materials
    assert all(spg is None or 1 <= spg <= 230 for spg in payload["spg_nums"])
    assert_num_list(payload["kappa_dft"], length=n_materials)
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
        # freq_pairs may be empty for models whose phonon runs all failed
        pairs = model["freq_pairs"]
        if pairs["dft"] or pairs["ml"]:
            assert_num_list(pairs["dft"])
            assert_num_list(pairs["ml"], length=len(pairs["dft"]))
        else:
            assert model["freq_w1_mean"] is None


@pytest.mark.parametrize(
    "value, expected",
    [
        (None, None),
        (float("nan"), None),
        (pd.NA, None),
        (1, True),
        (0, False),
    ],
)
def test_kappa_103_analysis_row_flag(value: object, expected: bool | None) -> None:
    """Failure flags treat missing values as absent and present values as bools."""
    assert row_flag(pd.Series({"flag": value}), "flag") is expected


def explorer_payload(load: Callable[[str], dict[str, Any]]) -> dict[str, Any]:
    """Join the explorer files, whose vote tables share the model order and coverage."""
    data: dict[str, Any] = {}
    for name, keys in relaxations.PAYLOADS.items():
        part = load(name)
        assert tuple(part) == keys
        assert all(data.get(key, value) == value for key, value in part.items())
        data |= part
    return data


def check_relaxations() -> None:
    """Vote columns must track the model order and current data versions."""
    data = explorer_payload(load_payload)
    assert data["wbm"] == {ref.name: ref.yaml[ref.name]["md5"] for ref in WBM_FILES}
    ranges = data["id_ranges"]
    assert sum(last - first + 1 for _, first, last in ranges) == 256_963
    assert not any(batch == 1 and first <= 472 <= last for batch, first, last in ranges)
    assert list(data["models"].items()) == [
        (model.key, model.metrics["geo_opt"]["symprec=1e-5"]["analysis_file"]["md5"])
        for model in Model.active()
        if model.has_geo_opt_analysis
    ]
    assert len(data["transitions"]) == 2
    by_id = {row["material_id"]: row for row in data["examples"]}
    for prec, subsets in enumerate(data["transitions"]):
        totals = {subset["key"]: subset["total"] for subset in subsets}
        assert totals["stable"] + totals["sensitive"] == totals["all"]
        assert totals["more"] + totals["equal"] + totals["fewer"] == totals["all"]
        for subset in subsets:
            outcomes = subset["outcomes"]
            assert len(outcomes) == 3
            for idx, outcome in enumerate(outcomes):
                assert len(outcome["counts"]) == len(data["models"])
                for col, count in enumerate(outcome["counts"]):
                    example = outcome["examples"][col]
                    assert bool(count) == bool(example)
                    if example:
                        row = by_id[example]
                        start, end = row["initial"][prec], row["dft"][prec]
                        group = row["groups"][prec][col]
                        assert start != end
                        assert (group == end, group == start) == (idx == 0, idx == 1)
                        if "-" in subset["key"]:
                            assert subset["key"] == f"{start}-{end}"
            for counts in zip(*(row["counts"] for row in outcomes), strict=True):
                assert sum(counts) == subset["total"]
    examples = data["examples"]
    assert (
        0
        < len({row["material_id"] for row in examples})
        == len(examples)
        <= data["covered"]
    )
    for row in examples:
        assert row["formula"]
        assert len(row["groups"]) == 2
        consensus = True
        for dft, groups in zip(row["dft"], row["groups"], strict=True):
            assert len(groups) == len(data["models"])
            assert all(1 <= group <= 230 for group in [dft, *groups])
            ((winner, count),) = Counter(groups).most_common(1)
            consensus &= winner != dft and count >= 0.9 * len(groups)
        if row["consensus"] is not None:
            assert row["consensus"] == consensus
    for kind in ("initial", "relaxed"):
        previous = (0, 0)
        end = 0
        for first, start, stop, digest in data[kind]:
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
    """Votes, transition outcomes, examples and ID ranges of a three-model roster."""
    ids = ["wbm-1-1", "wbm-1-2", "wbm-1-3", "wbm-1-5", "wbm-2-1"]
    formulas = ["Fe", "FeO", "O2", "K", "KCl"]
    # starting and DFT space groups per material at 1e-2, then at 1e-5 Å
    initial = [[221, 47, 221, 2, 1]] * 2
    dft = [[221, 221, 47, 2, 2], [221, 221, 2, 2, 2]]
    groups = {  # per material at both precisions
        "a": [[221, 221], [221, 221], [47, 2], [1, 1], [2, 2]],
        "b": [[221, 221], [47, 47], [47, 221], [1, 1], [2, 2]],
        "c": [[221, 221], [1, 1], [47, 47], [1, 1]],  # no wbm-2-1: not covered
    }
    models = []
    for key, rows in groups.items():
        columns = ["spg_num@symprec=1e-2", "spg_num@symprec=1e-5"]
        frame = pd.DataFrame(rows, columns=columns, index=ids[: len(rows)])
        frame.rename_axis("material_id").reset_index().to_parquet(tmp_path / key)
        ref = dict(name=key, md5=key * 32)
        geo = {"pred_file": ref, "symprec=1e-5": {"analysis_file": ref}}
        models.append(
            SimpleNamespace(
                key=key,
                metrics={"geo_opt": geo},
                has_geo_opt_analysis=True,
                geo_opt_analysis_path=str(tmp_path / key),
            )
        )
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
        # the paired layout and its checks are covered by tests/test_symmetry.py
        read_symmetry_file=lambda path, prec, columns: (
            pd.read_parquet(path)
            .set_index("material_id")
            .rename(columns={f"spg_num@{symprec_key(prec)}": "spg_num"})[list(columns)]
        ),
        load_reference=lambda: dict(enumerate(references)),
    ).items():
        monkeypatch.setattr(relaxations, name, stub)

    relaxations.build_explorer()
    data = explorer_payload(
        lambda name: json.loads(
            gzip.decompress((tmp_path / f"{name}.json.gz").read_bytes())
        )
    )
    assert data["id_ranges"] == [[1, 1, 3], [1, 5, 5], [2, 1, 1]]
    assert data["models"] == {key: key * 32 for key in groups}
    assert data["covered"] == 4
    assert [row[0] for row in data["initial"]] == ["wbm-1-1"]
    # only a unanimous vote against DFT at both precisions is a consensus example
    examples = data["examples"]
    assert [(row["formula"], row["consensus"]) for row in examples] == [
        *zip(formulas[:3], [False] * 3, strict=True),
        ("K", True),
    ]
    assert examples[2]["initial"] == [221, 221]
    assert examples[2]["dft"] == [47, 2]
    assert examples[2]["groups"] == [[47, 47, 47], [2, 221, 47]]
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
    path = tmp_path / "relaxation-examples.json.gz"
    path.write_bytes(
        other := gzip.compress(gzip.decompress(path.read_bytes()), mtime=1)
    )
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
    **dict.fromkeys(relaxations.PAYLOADS, check_relaxations),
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
ERROR_ROLES = PREDICTION_ROLES | {"prediction_error_loader"}
# predicted hull distances come from metrics.discovery.pred_hull_dist
HULL_DIST_ROLES = PREDICTION_ROLES | {"stability_metrics"}
RECIPE_ROLES = dict.fromkeys(DISCOVERY_PAYLOADS, HULL_DIST_ROLES) | {
    "symmetry-sensitivity": {"generator", "wbm_symmetry"},
    "struct-rmsd-cdf": {
        "generator",
        "payload_numerics",
        "geo_opt_metrics",
        "symmetry_reader",
    },
    "sym-ops-diff-bar": {"generator", "symmetry_reader"},
    "element-prevalence-vs-error": ERROR_ROLES,
    "per-element-each-errors": {"generator", "prediction_error_loader"},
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
        payload = site_payloads.read_jsonl_payload(path)
        identity = payload["identity"]
        audit = payload["audit"]
        sources = identity["recipe"]["sources"]
        for source in sources:
            code = site_payloads.recipe_source_code(f"{ROOT}/{source['path']}")
            assert source["size"] == len(code), source["path"]
            assert source["sha256"] == hashlib.sha256(code).hexdigest(), name

        expected_roles = RECIPE_ROLES[name]
        roles = {source["role"] for source in sources}
        assert roles == expected_roles, name
        if name in ELEMENT_PAYLOADS:
            benchmark_roles = {item["role"] for item in identity["benchmark_inputs"]}
            expected_benchmarks = {"wbm_summary", "mp_element_occurrences"}
            assert benchmark_roles == expected_benchmarks, name
            assert "pymatgen" in audit["runtime"]["packages"]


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
ROSTER_CASES = [
    ("symmetry-sensitivity", operator.attrgetter("has_geo_opt_analysis"), SPLICE_HINT),
    *(
        (name, lambda model: bool(model.metrics.get("discovery")), SPLICE_HINT)
        for name in DISCOVERY_PAYLOADS
    ),
    *(
        (
            name,
            operator.attrgetter("has_geo_opt_analysis"),
            (
                "Run `uv run --with-editable . "
                "scripts/site_payloads/geo_opt_symmetry_rmsd.py --full-roster`."
            ),
        )
        for name in GEO_OPT_PAYLOADS
    ),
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
