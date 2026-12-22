"""Tests for scripts/evals/md.py aggregation."""

import hashlib
import os
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
import yaml

from matbench_discovery.enums import Model
from matbench_discovery.md import REFERENCE_THERMOSTATS
from matbench_discovery.metrics import md as md_metrics
from matbench_discovery.model_yaml import make_file_ref
from scripts.data.md_cost_estimates import estimate_times
from scripts.evals import md as eval_md
from tests.utils import DROPPED_SHORT_MD_SYSTEMS, patch_model_metadata

OTHER_ERRORS = {"adf_error": 1.0, "vdos_error": 3.0}
MD_ROW = {
    **OTHER_ERRORS,
    "scoring_protocol": md_metrics.MD_SCORING_PROTOCOL,
    "equilibration_fs": 1000.0,
    "scored_span_fs": 19_000.0,
    "rollout_duration_fs": 20_000.0,
}


def test_md_cost_estimates() -> None:
    """Reconstruct December 2026 totals from idle, mixed and shared windows."""
    times = estimate_times()
    expected = {
        "grace-1l-oam": 3406,
        "grace-2l-mptrj": 4635,
        "grace-2l-oam": 4404,
        "grace-2l-oam-l": 4601,
        "grace-3l-oam-l": 12154,
        "m3gnet": 4507,
        "mena-lam-6": 5442,
        "tace-oam-l": 7793,
        "tace-oam-rra-preview": 77097,
    }
    assert len(times) == 72
    for model, seconds in expected.items():
        total = sum(times[model, name] for name in REFERENCE_THERMOSTATS)
        assert round(total) == seconds


def patch_eval_md(monkeypatch: pytest.MonkeyPatch, *systems: str) -> None:
    """Use a tiny reference set with 20 ps trajectories."""
    monkeypatch.setattr(eval_md, "REFERENCE_THERMOSTATS", dict.fromkeys(systems))
    monkeypatch.setattr(md_metrics, "REFERENCE_FRAMES", dict.fromkeys(systems, 20_001))


@pytest.mark.parametrize("use_run_dir", [False, True], ids=["declared", "run-dir"])
@pytest.mark.parametrize(
    ("systems", "column", "problem"),
    [
        (["sysA"], "rdf_error", "missing"),
        (["sysA", "sysB", "sysC", "sysA"], "rdf_error", "duplicate"),
        (["sysA", "sysB", "sysC", "extra"], "rdf_error", "unexpected"),
        (["sysA", "sysB", "sysC"], "unknown_metric", "missing MD metric"),
    ],
)
def test_md_evals_preserves_precision_and_rejects_incomplete_coverage(
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    *,
    systems: list[str],
    column: str,
    problem: str,
    use_run_dir: bool,
) -> None:
    """Explicit source selection preserves precision and rejects incomplete coverage."""
    model, good_model = Model["mace_mp_0"], Model["chgnet_0_3_0"]
    patch_eval_md(monkeypatch, "sysA", "sysB", "sysC")

    written_models = []

    def record_write(model: Model, *_args: object, **_kwargs: object) -> None:
        """Record which models passed validation without changing their YAMLs."""
        written_models.append(model)

    monkeypatch.setattr(eval_md.md_metrics, "write_metrics_to_yaml", record_write)

    rdf_error = 2.6901295363762974  # needs all 17 digits
    invalid_metrics = pd.DataFrame({"system": systems, column: rdf_error, **MD_ROW})
    # Both sources exist: the unselected source is complete, so choosing it by mistake
    # would pass coverage and reach the YAML writer. Another model succeeds, so a
    # skipped invalid model would incorrectly let the batch report success.
    complete_metrics = pd.DataFrame(
        {"system": ["sysA", "sysB", "sysC"], "rdf_error": [1.0, 2.0, 3.0], **MD_ROW}
    )
    combined_csv = artifact_cache / "combined.csv.gz"
    (complete_metrics if use_run_dir else invalid_metrics).to_csv(
        combined_csv, index=False
    )
    good_csv = artifact_cache / "good.csv.gz"
    complete_metrics.to_csv(good_csv, index=False)
    monkeypatch.setattr(
        Model,
        "md_path",
        property(lambda self: str(combined_csv if self is model else good_csv)),
    )
    family = os.path.dirname(model.rel_path)
    md_dir = artifact_cache / "models" / family / "md-nvt[selected]"
    md_dir.mkdir(parents=True)
    shards = invalid_metrics if use_run_dir else complete_metrics
    for system, frame in shards.groupby("system"):
        # the names run_md_benchmark writes: --systems shards and one full run
        shard = f"2026-12-01-{model.name}-md-metrics-{system}.csv.gz"
        frame.to_csv(md_dir / shard, index=False)
    complete_metrics.to_csv(
        md_dir / f"2026-12-01-{good_model.name}-md-metrics.csv.gz", index=False
    )

    run_dir = str(md_dir) if use_run_dir else None
    resolved = eval_md.resolve_metrics(model, run_dir)
    assert resolved is not None
    assert bool(resolved[1]) is use_run_dir
    assert resolved[0].iloc[0][column] == rdf_error
    run_args = ["--md-run-dir", run_dir] if run_dir else []
    assert eval_md.main(["--models", str(model), str(good_model), *run_args]) == 1
    assert written_models == [good_model]
    assert problem in capsys.readouterr().out
    # the write-free scorer --check uses applies the same checks to the declared file
    if use_run_dir:
        assert eval_md.score(model)["n_systems"] == 3
    else:
        with pytest.raises(ValueError, match=problem):
            eval_md.score(model)
    if resolved[1]:
        assert not (artifact_cache / resolved[1]).is_file()


@pytest.mark.parametrize(
    ("protocols", "problem"),
    [
        ([md_metrics.MD_SCORING_PROTOCOL] * 2, None),
        (None, r"2 of 2 systems .* protocol none != current"),  # pre-versioning CSV
        ([md_metrics.MD_SCORING_PROTOCOL - 1] * 2, r"2 of 2 systems .* protocol \[1"),
        # one stale shard among current ones, by older code or without the column
        ([md_metrics.MD_SCORING_PROTOCOL, 1], r"1 of 2 systems .* e\.g\. sysB"),
        ([md_metrics.MD_SCORING_PROTOCOL, None], r"1 of 2 systems .* protocol none"),
        # rows from newer scoring code than this checkout
        ([md_metrics.MD_SCORING_PROTOCOL + 1] * 2, "2 of 2 systems .* update it"),
        ([md_metrics.MD_SCORING_PROTOCOL + 1, 1], r"2 of 2 systems .* --rescore"),
    ],
)
def test_score_systems_requires_current_scoring_protocol(
    monkeypatch: pytest.MonkeyPatch,
    protocols: list[int | None] | None,
    problem: str | None,
) -> None:
    """Rows scored under another MD scoring protocol must be rescored, not published."""
    patch_eval_md(monkeypatch, "sysA", "sysB")
    df_md = pd.DataFrame({"rdf_error": [1.0, 3.0], **MD_ROW}, index=["sysA", "sysB"])
    if protocols is None:
        del df_md["scoring_protocol"]
    else:
        df_md["scoring_protocol"] = pd.array(protocols, dtype="Int64")
    if problem is None:
        assert eval_md.score_systems(df_md) == {
            "rdf_error": 2.0,
            "n_systems": 2,
            **OTHER_ERRORS,
        }
        return
    with pytest.raises(ValueError, match=problem) as exc:
        eval_md.score_systems(df_md)
    # exactly one remedy: rescore stale rows, or update a checkout behind its rows
    assert ("--rescore" in str(exc.value)) != ("update it" in str(exc.value))


@pytest.mark.parametrize(
    ("change", "problem"),
    [
        ({"equilibration_fs": 1, "scored_span_fs": 3}, "window"),
        ({"equilibration_fs": 544, "scored_span_fs": 1636}, "window"),
        ({"scored_span_fs": None}, "missing MD window"),
        ({"equilibration_fs": float("nan")}, "window"),
        ({"rollout_duration_fs": 2180}, "20000 fs per rollout"),
    ],
)
def test_publication_requires_exact_window(
    change: dict[str, float | None], problem: str
) -> None:
    """A short reference still requires a full rollout. Local experiments may differ."""
    rows = pd.DataFrame({"rdf_error": 1, **MD_ROW}, index=list(REFERENCE_THERMOSTATS))
    rows["equilibration_fs"] = [1000, 1000, 1000, 1000, 1000, 753, 545, 1000]
    rows["scored_span_fs"] = [13757, 13715, 19000, 19000, 19000, 2261, 1635, 18999]
    assert eval_md.score_systems(rows)["n_systems"] == 8
    # Test the 2.18 ps reference so the full-duration check is independent of overlap.
    for key, value in change.items():
        if value is None:
            del rows[key]
        else:
            rows.loc["bulkLiMgAlZnSn_900K_J_Schmidt_VASP", key] = value
    with pytest.raises(ValueError, match=problem):
        eval_md.score_systems(rows)
    assert md_metrics.calc_md_metrics(rows)["n_systems"] == 8


def test_resolve_metrics_ignores_dropped_systems(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Rows of dropped reference systems, from runs that still simulated them, are
    left out of a run directory's combined file, scores, coverage and protocol
    checks, but a declared file must not hold them.
    """
    model = Model["mace_mp_0"]
    patch_eval_md(monkeypatch, "sysA", "sysB")
    protocol = md_metrics.MD_SCORING_PROTOCOL
    scored = pd.DataFrame(
        {"rdf_error": [1.0, 3.0], **MD_ROW},
        index=pd.Index(["sysA", "sysB"], name="system"),
    )
    # stale or missing protocol and outlier scores: counted, they would fail the
    # protocol check or move the mean, and their gaps read the column as float64
    dropped = pd.DataFrame(
        {"rdf_error": 99.0, "scoring_protocol": [protocol - 1, None]},
        index=pd.Index(DROPPED_SHORT_MD_SYSTEMS, name="system"),
    )
    run_dir, shard_dir = tmp_path / "run", tmp_path / "dropped-only"
    for directory in (run_dir, shard_dir):
        directory.mkdir()
        # a --systems shard of a dropped system by code predating scoring_protocol
        dropped.iloc[:1].drop(columns="scoring_protocol").to_csv(
            directory / f"2026-12-01-{model.name}-md-metrics-{dropped.index[0]}.csv.gz"
        )
    full_csv = run_dir / f"2026-12-01-{model.name}-md-metrics.csv.gz"
    pd.concat([scored, dropped]).to_csv(full_csv)
    resolved = eval_md.resolve_metrics(model, str(run_dir))
    assert resolved is not None
    # exact dtypes too: the combined file must not write scoring_protocol as 2.0
    pd.testing.assert_frame_equal(resolved[0], scored, check_exact=True)
    assert eval_md.score_systems(resolved[0]) == {
        "rdf_error": 2.0,
        "n_systems": 2,
        **OTHER_ERRORS,
    }
    with pytest.raises(ValueError, match="no mace_mp_0 rows for scored MD systems"):
        eval_md.resolve_metrics(model, str(shard_dir))
    # the YAML cost and site table of a registered file count every row
    monkeypatch.setattr(Model, "md_path", property(lambda _self: str(full_csv)))
    with pytest.raises(ValueError, match=r"DROPPED_REFERENCE_SYSTEMS: .*--md-run-dir"):
        eval_md.resolve_metrics(model, None)
    scored.assign(scoring_protocol=protocol + 0.9).to_csv(full_csv)
    with pytest.raises(ValueError, match="expected integers in scoring_protocol"):
        eval_md.resolve_metrics(model, str(run_dir))


def test_md_recompute_and_import_prediction_file_reference(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Recompute retains source metadata; importing shards writes a fresh artifact."""
    model = Model["mace_mp_0"]
    patch_eval_md(monkeypatch, "sysA")
    csv_path = artifact_cache / "2026-09-12-md-metrics.csv.gz"
    pd.DataFrame({"system": ["sysA"], "rdf_error": [2.5], **MD_ROW}).to_csv(
        csv_path, index=False
    )
    original_bytes = csv_path.read_bytes()
    ref = make_file_ref(
        str(csv_path),
        url="https://example.org/md.csv.gz",
        size=len(original_bytes),
        md5=hashlib.md5(original_bytes, usedforsecurity=False).hexdigest(),
    )
    metadata = {
        "model_name": "test model",
        "lifecycle": "active",
        "metrics": {"md": {"pred_file": ref}},
    }
    yaml_path = artifact_cache / "model.yml"
    yaml_path.write_text(yaml.safe_dump(metadata))
    patch_model_metadata(monkeypatch, model, metadata, yaml_path=str(yaml_path))
    monkeypatch.setattr(type(model), "md_path", property(lambda _self: str(csv_path)))

    assert eval_md.main(["--models", str(model)]) == 0
    result = yaml.safe_load(yaml_path.read_text())["metrics"]["md"]
    assert result == {
        "pred_file": ref,
        "rdf_error": 2.5,
        "n_systems": 1,
        **OTHER_ERRORS,
    }
    assert csv_path.read_bytes() == original_bytes

    run_dir = artifact_cache / "new-run"
    run_dir.mkdir()
    source = pd.DataFrame({"rdf_error": [2.6901295363762974], **MD_ROW}, index=["sysA"])
    source.index.name = "system"
    run_csv = run_dir / f"2026-12-01-{model.name}-md-metrics.csv.gz"
    run_args = ["--models", str(model), "--md-run-dir", str(run_dir)]
    source.drop(columns="rollout_duration_fs").to_csv(run_csv)
    assert eval_md.main(run_args) == 1
    source.to_csv(run_csv)
    assert eval_md.main(run_args) == 0
    result = yaml.safe_load(yaml_path.read_text())["metrics"]["md"]
    imported = pd.read_csv(
        artifact_cache / result["pred_file"]["name"],
        index_col="system",
    )
    pd.testing.assert_frame_equal(imported, source, check_exact=True)
    assert result == {
        "pred_file": {
            "name": f"models/mace/mace-mp-0/{eval_md.today}-md-metrics.csv.gz"
        },
        "rdf_error": 2.6901,
        **OTHER_ERRORS,
        "n_systems": 1,
    }
    assert csv_path.read_bytes() == original_bytes
    combined_path = artifact_cache / result["pred_file"]["name"]
    combined_bytes = combined_path.read_bytes()

    # a section blanked on purpose is never filled in by a run directory's results,
    # and a failed YAML write leaves the combined file as its metrics describe it
    source.assign(rdf_error=9.0).to_csv(run_csv)
    blanked = {"status": "pending", "reason": "authors rerun MD"}
    yaml_path.write_text(yaml.safe_dump(metadata | {"metrics": {"md": blanked}}))
    run_args = ["--md-run-dir", str(run_dir)]  # selects the models it has files for
    assert eval_md.main(run_args) == 1
    assert yaml.safe_load(yaml_path.read_text())["metrics"]["md"] == blanked
    assert combined_path.read_bytes() == combined_bytes

    # recombining the same rows reproduces the file, else each rerun needs an upload
    source.to_csv(run_csv)
    yaml_path.write_text(yaml.safe_dump(metadata))
    # the header timestamp of files gzip writes without an mtime
    monkeypatch.setattr("gzip.time", SimpleNamespace(time=lambda: 2e9))
    assert eval_md.main(run_args) == 0
    assert combined_path.read_bytes() == combined_bytes

    # misnamed files must not be left out silently
    source.to_csv(run_dir / "2026-12-01-mace_mp0-md-metrics.csv.gz")
    with pytest.raises(ValueError, match=r"unknown models \['mace_mp0'\]"):
        eval_md.main(["--models", str(model), *run_args])

    # An empty explicit directory must fail, even with a usable declared artifact.
    empty_dir = str(artifact_cache / "empty")
    with pytest.raises(FileNotFoundError, match="No MD metric CSVs"):
        eval_md.main(["--md-run-dir", empty_dir])
    assert yaml.safe_load(yaml_path.read_text())["metrics"]["md"] == result
