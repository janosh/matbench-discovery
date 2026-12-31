"""Tests for merging run metadata into YAML cost blocks and checking them."""

import gzip
import json
import warnings
from functools import partial
from pathlib import Path

import pytest

from matbench_discovery import cost


@pytest.mark.parametrize(
    ("units", "expected", "dropped"),
    [
        (
            [
                # unrelated keys like excluded_formula_reasons are ignored by merge
                {
                    "hardware": "H200",
                    "run_time_sec": 100,
                    "excluded_formula_reasons": {},
                },
                {"hardware": "H200", "run_time_sec": 50.5},
            ],
            {"hardware": "H200", "run_time_sec": 150.5},
            None,
        ),
        ([], {}, None),
        ([{}, {}], {}, None),  # no provenance -> empty (leaves existing YAML untouched)
        # all-or-nothing: a field missing from any unit is dropped, not summed
        # over the units that have it
        (
            [
                {"hardware": "H200", "run_time_sec": 10.0, "max_rss_gb": 4.0},
                {"hardware": "H200", "run_time_sec": 20.0},
            ],
            {"hardware": "H200", "run_time_sec": 30.0},
            r"partial max_rss_gb \(1/2 units\)",
        ),
        (
            # times, loads and process counts sum (a process charges its load to
            # one unit), memory peaks max
            [
                {"hardware": "H200", "run_time_sec": 10.0, "load_time_sec": 3.0}
                | {"n_processes": 1, "max_rss_gb": 4.2, "max_gpu_mem_gb": 9.0},
                {"hardware": "H200", "run_time_sec": 20.0, "load_time_sec": 0.0}
                | {"n_processes": 0, "max_rss_gb": 6.1, "max_gpu_mem_gb": 11.5},
            ],
            {"hardware": "H200", "run_time_sec": 30.0, "load_time_sec": 3.0}
            | {"n_processes": 1, "max_rss_gb": 6.1, "max_gpu_mem_gb": 11.5},
            None,
        ),
        (
            # GPU-dependent costs need a hardware label: unlabeled units keep only
            # host RSS and process counts
            [
                {"run_time_sec": 10.0, "max_rss_gb": 4.2, "max_gpu_mem_gb": 11.5},
                {"run_time_sec": 20.0, "max_rss_gb": 6.1, "max_gpu_mem_gb": 9.0},
            ],
            {"max_rss_gb": 6.1},
            "run_time_sec without a hardware label; max_gpu_mem_gb without",
        ),
        # NaN counts as missing, so the result can't depend on unit order
        ([{"max_rss_gb": float("nan")}, {"max_rss_gb": 2.0}], {}, "partial max_rss"),
        ([{"max_rss_gb": 2.0}, {"max_rss_gb": float("nan")}], {}, "partial max_rss"),
        # versions and labels only when every unit agrees (lists by value)
        ([{"versions": {"numpy": "1"}}, {}], {}, None),
        (
            [{"versions": {"numpy": "1"}, "acceleration": ["cuequivariance"]}] * 2,
            {"versions": {"numpy": "1"}, "acceleration": ["cuequivariance"]},
            None,
        ),
        (
            # latest completion time and sorted, de-duplicated host/job unions
            [
                {
                    "completed_at": "2026-07-02T00:00:00",
                    "hostname": "node-b",
                    "slurm_job_id": "2",
                    "slurm_array_task_id": "1",
                },
                {
                    "completed_at": "2026-07-03T00:00:00",
                    "hostname": "node-a",
                    "slurm_job_id": "2",
                    "slurm_array_task_id": "0",
                },
                {"completed_at": "2026-07-01T00:00:00", "hostname": "node-b"},
            ],
            {
                "completed_at": "2026-07-03T00:00:00",
                "hostnames": ["node-a", "node-b"],
                "slurm_job_ids": ["2"],
                "slurm_array_task_ids": ["0", "1"],
            },
            None,
        ),
        (  # unlike versions, packages and tuning variables may differ: all are kept
            [
                {"packages": {"tqdm": "4.2", "ase": "3"}, "cpu": "EPYC"},
                {"packages": {"tqdm": "4.1", "ase": "3"}, "cpu": "Xeon"},
                {"env_vars": {"OMP_NUM_THREADS": "8"}, "cpu": "Xeon"},
                {"env_vars": {"OMP_NUM_THREADS": "4"}, "cpu": "Xeon"},
            ],
            {
                "packages": {"ase": "3", "tqdm": "4.1, 4.2"},
                "env_vars": {"OMP_NUM_THREADS": "4, 8"},
                "cpus": ["EPYC", "Xeon"],
            },
            None,
        ),
    ],
)
def test_merge_audit_metadata(
    units: list[dict[str, object]], expected: dict[str, object], dropped: str | None
) -> None:
    """Cost fields merge all-or-nothing (dropped ones warn); audit fields take latest
    time + unions.
    """
    with (
        pytest.warns(UserWarning, match=f"Dropping affected cost fields.*{dropped}")
        if dropped
        else warnings.catch_warnings(action="error")
    ):
        assert cost.merge_audit_metadata(units) == expected


@pytest.mark.parametrize(
    "changed",
    [
        {"hardware": ""},
        {"hardware": "A100"},
        {"acceleration": []},
        {"cost_source": None},
        {"n_shards": 2},
    ],
)
def test_merge_audit_metadata_mixed_labels_drop_cost(
    changed: dict[str, object],
) -> None:
    """Mixed labels drop the cost; mixed versions or weights raise if strict."""
    labels = {"cost_source": "runner", "hardware": "H200", "acceleration": ["cueq"]}
    identity = {
        "versions": {"numpy": "1"},
        "worker_versions": {"tensorflow": "2"},
        "checkpoint_sha256": "a",
    }
    unit = labels | identity | {"n_shards": 1, "run_time_sec": 1.0}
    assert cost.merge_audit_metadata([unit] * 2, strict=True) == unit | {
        "run_time_sec": 2.0
    }
    with pytest.warns(UserWarning, match="Dropping the whole cost block"):
        merged = cost.merge_audit_metadata([unit, unit | changed], strict=True)
    assert merged == identity
    no_worker = {key: val for key, val in unit.items() if key != "worker_versions"}
    for key, other in (
        ("versions", unit | {"versions": {"numpy": "2"}}),
        ("worker_versions", unit | {"worker_versions": {"tensorflow": "3"}}),
        ("worker_versions", no_worker),  # a unit that didn't record its worker
        ("checkpoint_sha256", unit | {"checkpoint_sha256": "b"}),
    ):
        with pytest.raises(ValueError, match=f"mixed or missing {key}"):
            cost.merge_audit_metadata([unit, other], strict=True)


# flat artifact run metadata and the YAML cost mapping it yields
RUNNER_RUN = {"cost_source": "runner", "hardware": "NVIDIA H200", "run_time_sec": 5.0}
RUNNER_COST = {"source": "runner", "hardware": "NVIDIA H200", "run_time_sec": 5.0}
AUTHOR_COST = {"source": "author_reported", "hardware": "NVIDIA A100"}
ESTIMATED_COST = {"source": "estimated", "hardware": "NVIDIA H200", "run_time_sec": 3.0}
RETIMED_COST = ESTIMATED_COST | {"source": "retimed"}


@pytest.mark.parametrize(
    ("existing", "artifact", "same_artifact", "replace", "expected"),
    [
        # artifact cost wins whole: no stale key (max_rss_gb) survives next to it
        ({**RUNNER_COST, "max_rss_gb": 9.0}, RUNNER_RUN, True, False, RUNNER_COST),
        # legacy artifact (no cost_source) inherits an artifact-backed YAML tag and
        # contributes only its trustworthy keys (older runners recorded the
        # requested, not the actual, dtype)
        (
            {"source": "salvaged", "hardware": "NVIDIA H200"},
            {"hardware": "NVIDIA H200", "run_time_sec": 7.0, "dtype": "float64"},
            True,
            False,
            {"source": "salvaged", "hardware": "NVIDIA H200", "run_time_sec": 7.0},
        ),
        # author_reported blocks are kept untouched when recomputing an artifact
        # without cost (YAML-only author report) ...
        (AUTHOR_COST, {}, True, False, AUTHOR_COST),
        # ... re-derived but kept author_reported for an author-run artifact ...
        (
            AUTHOR_COST,
            {"hardware": "NVIDIA A100 80GB PCIe", "run_time_sec": 7.0},
            True,
            False,
            {**AUTHOR_COST, "hardware": "NVIDIA A100 80GB PCIe", "run_time_sec": 7.0},
        ),
        # ... replaced by a new run's cost only on explicit request ...
        (AUTHOR_COST, RUNNER_RUN, False, True, RUNNER_COST),
        (AUTHOR_COST, RUNNER_RUN, False, False, "refusing to replace author_reported"),
        # ... and dropped (warning) for a new artifact without cost
        (AUTHOR_COST, {}, False, False, "refusing to replace author_reported"),
        (AUTHOR_COST, {}, False, True, "dropping author_reported cost"),
        # a separate run's cost replaces its artifact's on recompute, not a new one's
        (ESTIMATED_COST, RUNNER_RUN, True, False, ESTIMATED_COST),
        (RETIMED_COST, RUNNER_RUN, True, False, RETIMED_COST),
        (ESTIMATED_COST, RUNNER_RUN, False, False, RUNNER_COST),
        # a runner-tagged artifact overrides a salvaged tag on recompute
        ({"source": "salvaged", "hardware": "x"}, RUNNER_RUN, True, False, RUNNER_COST),
        # merges that dropped hardware/run time leave nothing publishable
        (RUNNER_COST, {"cost_source": "runner", "max_rss_gb": 1.0}, False, False, None),
        # untagged, contradicted or invalid cost raises
        (RUNNER_COST, {}, True, False, "records no cost"),
        ({"hardware": "NVIDIA H200"}, RUNNER_RUN, True, False, "no valid source"),
        ({}, {"hardware": "x", "run_time_sec": 1.0}, False, False, "no cost_source"),
        ({}, RUNNER_RUN | {"cost_source": "guessed"}, False, False, "must be one"),
    ],
)
def test_with_cost_block(
    existing: dict[str, object],
    artifact: dict[str, object],
    same_artifact: bool,
    replace: bool,
    expected: dict[str, object] | str | None,
) -> None:
    """Cost comes whole from artifact or YAML, never mixed or silently replaced."""
    section = {"F1": 0.5, "pred_file": "a"} | ({"cost": existing} if existing else {})
    write = partial(
        cost.with_cost_block,
        section,
        artifact,
        after="pred_file",
        same_artifact=same_artifact,
        context="mace metrics.md",
        replace_author_reported=replace,
    )
    if isinstance(expected, str) and expected.startswith("dropping"):
        with pytest.warns(UserWarning, match=expected):
            assert "cost" not in write()
        return
    if isinstance(expected, str):
        with pytest.raises(ValueError, match=expected):
            write()
        return
    written = write()
    assert list(written) == ["F1", "pred_file", *(["cost"] if expected else [])]
    assert written.get("cost") == expected
    assert list(written.get("cost") or ()) == list(expected or ())  # canonical order


@pytest.mark.parametrize(
    ("run_metadata", "yaml_cost", "n_problems"),
    [
        (RUNNER_RUN, RUNNER_COST, 0),
        (RUNNER_RUN | {"run_time_sec": 5.04}, RUNNER_COST, 1),
        (RUNNER_RUN, {}, 1),  # publishable artifact cost the YAML never registered
        # mixed-hardware merge kept tag/RSS only: nothing publishable, nothing missed
        ({"cost_source": "runner", "max_rss_gb": 1.0}, {}, 0),
        ({}, RUNNER_COST, 1),
        ({}, AUTHOR_COST, 0),  # YAML-only author report
        # author-written run-infos predating run_metadata record no cost
        (None, {}, 0),
        (None, RUNNER_COST, 1),
        # author-run artifacts must match too, but their curated tag is not compared
        (RUNNER_RUN, RUNNER_COST | {"source": "author_reported"}, 0),
        (RUNNER_RUN, AUTHOR_COST, 2),  # hardware + run_time_sec differ
        # costs of a separate run describe other hardware, times and memory
        (RUNNER_RUN, ESTIMATED_COST | {"hardware": "NVIDIA A100"}, 0),
        (RUNNER_RUN, RETIMED_COST, 0),
        # legacy artifacts are compared on their trustworthy keys only
        ({"hardware": "NVIDIA H200"}, RUNNER_COST | {"dtype": "float32"}, 1),
        (
            {"hardware": "NVIDIA H200", "run_time_sec": 5.0},
            RUNNER_COST | {"dtype": "float32"},
            0,
        ),
    ],
)
def test_cost_provenance_problems(
    artifact_cache: Path,
    run_metadata: dict[str, object] | None,
    yaml_cost: dict[str, object],
    n_problems: int,
) -> None:
    """YAML cost mappings must equal their artifact's recorded cost."""
    # run_metadata=None: a run-info without run_metadata
    run_info = (
        {"method": "x"} if run_metadata is None else {"run_metadata": run_metadata}
    )
    costs = {"cost": yaml_cost} if yaml_cost else {}
    (artifact_cache / "models/x/y").mkdir(parents=True)
    for task, ref_key, suffix in (
        ("diatomics", "pred_file", "diatomics"),
        ("discovery", "run_info_file", "discovery-run-info"),
    ):
        file_ref = {"name": f"models/x/y/2026-01-01-{suffix}.json"}
        (artifact_cache / file_ref["name"]).write_text(json.dumps(run_info))
        section: dict[str, object] = {ref_key: file_ref} | costs
        timed_apart = yaml_cost.get("source") in cost.SEPARATE_RUN_COSTS
        problems = cost.cost_provenance_problems({task: section})
        assert len(problems) == n_problems + timed_apart, problems
        if timed_apart:
            assert problems[0].endswith("without a timing_file")
            timed = {"timing_file": {"name": "models/x/y/2026-01-01-timings.json.gz"}}
            metrics = {task: section, "discovery": timed}
            if task == "discovery":
                metrics = {task: section | timed}
            assert not cost.cost_provenance_problems(metrics)
            # the file, if cached, must hold the same cost
            timing_path = artifact_cache / timed["timing_file"]["name"]
            for timed_cost, n_missing in ((yaml_cost, 0), (RUNNER_COST, 1)):
                with gzip.open(timing_path, mode="wt", encoding="utf-8") as file:
                    json.dump({"runs": [{"cost": timed_cost}]}, file)
                problems = cost.cost_provenance_problems(metrics)
                assert len(problems) == n_missing, problems
                assert all(timing_path.name in problem for problem in problems)
            timing_path.unlink()
