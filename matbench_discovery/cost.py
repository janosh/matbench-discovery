"""Inference cost provenance: merge per-unit run metadata into YAML cost blocks
and cross-check them against the artifacts that record them.
"""

import gzip
import json
import math
import os
import warnings
from collections.abc import Mapping, Sequence
from typing import Any, Final, TypeIs

from matbench_discovery import artifact_path
from matbench_discovery.runs import RUN_LABEL_KEYS

# Where a cost block came from: measured by our current runners and recorded in the
# artifact (runner), our earlier runs predating that provenance, e.g. Slurm-log
# salvage or load-inclusive times (salvaged), the model authors, or another run than
# the artifact's, which shared its GPU or used an uncommon one: a full rerun on a
# dedicated GPU (retimed) or an extrapolation from part of one (estimated, without
# run_time_sec if nothing allows it). The last two are kept over the artifact's cost
SEPARATE_RUN_COSTS: Final = ("retimed", "estimated")
# tags valid without artifact-recorded cost (YAML-only numbers)
YAML_ONLY_COST_SOURCES: Final = ("salvaged", "author_reported", *SEPARATE_RUN_COSTS)
COST_SOURCES: Final = ("runner", *YAML_ONLY_COST_SOURCES)
# the YAML `cost: {...}` mapping next to a task artifact, in canonical order. Flat
# artifact run metadata spells its source key cost_source
COST_KEYS: Final = (
    *("source", "hardware", "device", "dtype", "acceleration", "n_shards"),
    *("n_processes", "run_time_sec", "load_time_sec", "max_rss_gb", "max_gpu_mem_gb"),
)
# trustworthy keys of artifacts predating cost_source: older runners recorded the
# requested (not the actual) dtype/device
LEGACY_ARTIFACT_COST_KEYS: Final = (
    *("hardware", "n_shards", "run_time_sec", "max_rss_gb", "max_gpu_mem_gb"),
)
# only published when hardware is uniform + complete
GPU_DEPENDENT_COST_KEYS: Final = (
    *("run_time_sec", "load_time_sec", "max_gpu_mem_gb", "gpu_mem_in_use_gb"),
)
# runtime overrides once a process's model load is charged to one of its units
# (rollout, element file, material): merges sum load time and process counts
LOAD_ALREADY_CHARGED: Final = {"load_time_sec": 0.0, "n_processes": 0}


def _is_finite_number(value: object) -> TypeIs[int | float]:
    """Whether value is a usable numeric cost field (NaN would make sums NaN and
    max() depend on unit order).
    """
    return (
        isinstance(value, int | float)
        and not isinstance(value, bool)
        and math.isfinite(value)
    )


def _uniform_label(values: Sequence[object]) -> object | None:
    """The one value every unit shares (compared as sorted JSON), else None.

    Missing (None/empty-string) entries count as disagreement: a label known for
    only some units cannot describe the merged run.
    """
    # `not value` would also drop 0/False labels
    if not values or any(value is None or value == "" for value in values):  # noqa: PLC1901
        return None
    normalized = {json.dumps(value, sort_keys=True, default=str) for value in values}
    return values[0] if len(normalized) == 1 else None


def merge_audit_metadata(
    units: Sequence[Mapping[str, object]], *, strict: bool = False
) -> dict[str, object]:
    """Merge per-unit cost and audit provenance into one run's metadata.

    Units (shards, rollout sessions, element files, materials) ran in parallel or in
    sequence, so run/load times and process counts are summed (~ one serial sweep;
    a process charges its load to one unit, see LOAD_ALREADY_CHARGED), memory peaks
    maxed. Cost is all-or-nothing and never blocks merging predictions: a numeric
    field missing from any unit is dropped, a mixed or partial run label drops the
    whole cost block (with a warning), and GPU-dependent costs need a hardware label.

    Raises:
        ValueError: If strict and the units' package ``versions`` (or, when any unit
            has them, ``worker_versions`` or ``checkpoint_sha256``) differ or are
            missing (not one reproducible prediction set).
    """
    identity: dict[str, object] = {}
    for key in ("versions", "worker_versions", "checkpoint_sha256"):
        values = [unit.get(key) for unit in units]
        if key != "versions" and not any(values):
            continue  # no unit ran a model worker or loaded a checkpoint file
        if value := _uniform_label(values):
            identity[key] = value
        elif strict:
            raise ValueError(f"Run units contain mixed or missing {key}")
    merged = dict(identity)

    dropped: list[str] = []
    for label_key in ("cost_source", *RUN_LABEL_KEYS, "n_shards"):
        values = [unit.get(label_key) for unit in units]
        if (label := _uniform_label(values)) is not None:
            merged[label_key] = label
        elif any(value is not None for value in values):
            distinct = sorted({json.dumps(value, default=str) for value in values})
            dropped.append(f"mixed or partial {label_key} {distinct}")
    if labels_mixed := bool(dropped):
        merged = identity
    numeric_keys = ("run_time_sec", "load_time_sec", "n_processes")
    peak_keys = ("max_rss_gb", "max_gpu_mem_gb", "gpu_mem_in_use_gb")
    for key in () if labels_mixed else (*numeric_keys, *peak_keys):
        values = [value for unit in units if _is_finite_number(value := unit.get(key))]
        if len(values) not in {0, len(units)}:
            dropped.append(f"partial {key} ({len(values)}/{len(units)} units)")
        elif values and "hardware" not in merged and key in GPU_DEPENDENT_COST_KEYS:
            dropped.append(f"{key} without a hardware label")
        elif values:
            merged[key] = round(sum(values), 2) if key in numeric_keys else max(values)
    if dropped:
        scope = "the whole cost block" if labels_mixed else "affected cost fields"
        warnings.warn(
            f"Dropping {scope} of {len(units)} merged units: {'; '.join(dropped)}",
            stacklevel=2,
        )

    if completed_at := [
        str(unit["completed_at"]) for unit in units if unit.get("completed_at")
    ]:
        merged["completed_at"] = max(completed_at)
    for source_key in (
        *("hostname", "slurm_job_id", "slurm_array_task_id"),
        *("git_commit", "source_digest", "cpu", "gpu_driver"),
    ):
        if values := sorted(
            {str(unit[source_key]) for unit in units if unit.get(source_key)}
        ):
            merged[f"{source_key}s"] = values
    # unlike `versions`, unrelated packages may differ between units: keep every value
    for key in ("packages", "worker_packages", "env_vars"):
        found: dict[str, set[str]] = {}
        for unit in units:
            entries: Any = unit.get(key) or {}
            for name, value in entries.items():
                found.setdefault(name, set()).add(value)
        if found:
            merged[key] = {
                name: ", ".join(sorted(found[name])) for name in sorted(found)
            }
    return merged


def cost_block(metadata: Mapping[str, object]) -> dict[str, object]:
    """The YAML cost mapping (COST_KEYS, canonical order, None values omitted) of
    flat run metadata, whose ``cost_source`` becomes ``source``. Legacy metadata
    without a cost_source keeps only its trustworthy LEGACY_ARTIFACT_COST_KEYS.
    """
    flat = {**metadata, "source": metadata.get("cost_source")}
    keys = LEGACY_ARTIFACT_COST_KEYS if flat["source"] is None else COST_KEYS
    return {key: flat[key] for key in keys if flat.get(key) is not None}


# a cost names hardware and run time (merges dropping either leave labels/RSS only)
PUBLISHABLE_COST_KEYS: Final = {"hardware", "run_time_sec"}


def with_cost_block(
    section: Mapping[str, Any],
    artifact_cost: Mapping[str, object] | None,
    *,
    after: str,
    same_artifact: bool,
    context: str,
    existing: Mapping[str, Any] | None = None,
    replace_author_reported: bool = False,
) -> dict[str, Any]:
    """Return ``section`` with its ``cost`` replaced, as one flow-style YAML line
    right after key ``after`` (first when absent), keeping every other key's order.

    Cost is never mixed from two sources: it is derived wholly from the artifact's
    flat run metadata ``artifact_cost``, or the YAML-only cost of ``existing`` (the
    section before this write, default ``section``) is kept, or there is none.

    1. The artifact records publishable cost: it wins. Recomputing the same artifact
       (``same_artifact``) keeps the YAML's curated ``source`` (an author-run
       artifact stays author_reported); registering a new artifact over an
       author_reported cost needs ``replace_author_reported``.
       A SEPARATE_RUN_COSTS cost is kept instead.
    2. Otherwise a YAML_ONLY_COST_SOURCES cost is kept when
       recomputing the same artifact and dropped (with a warning) for a new one; a
       runner cost is dropped for a new artifact but an error on recompute.

    Raises:
        ValueError: On an undeterminable or invalid source, YAML cost the artifact
            does not back, or an unconfirmed author_reported replacement (messages
            start with ``context``, e.g. ``"mace_mp_0 metrics.md"``).
    """
    cost = _resolve_cost(
        section if existing is None else existing,
        artifact_cost,
        same_artifact=same_artifact,
        context=context,
        replace_author_reported=replace_author_reported,
    )
    out: dict[str, Any] = {} if after in section else dict(cost)
    for key, value in section.items():
        if key != "cost":
            out[key] = value
        if key == after:
            out |= cost
    return out


def _resolve_cost(
    existing: Mapping[str, Any],
    artifact_cost: Mapping[str, object] | None,
    *,
    same_artifact: bool,
    context: str,
    replace_author_reported: bool,
) -> dict[str, object]:
    """with_cost_block's ``{"cost": <flow mapping>}`` entry, or ``{}`` for none."""
    from ruamel.yaml.comments import CommentedMap

    existing_block = dict(existing.get("cost") or {})
    existing_source = existing_block.get("source")
    new_block = cost_block(artifact_cost or {})
    if existing_block and existing_source not in COST_SOURCES:
        raise ValueError(
            f"{context}: existing cost {existing_block} has no valid source "
            f"(expected one of {COST_SOURCES})"
        )
    if existing_source == "author_reported" and not (
        same_artifact or replace_author_reported
    ):
        raise ValueError(
            f"{context}: refusing to replace author_reported cost {existing_block} "
            f"with artifact cost {new_block}; pass replace_author_reported=True to "
            "confirm"
        )
    if existing_source in SEPARATE_RUN_COSTS and same_artifact:
        return {"cost": existing.get("cost")}
    if not new_block.keys() >= PUBLISHABLE_COST_KEYS:
        if existing_source in YAML_ONLY_COST_SOURCES and same_artifact:
            return {"cost": existing.get("cost")}
        if existing_block and same_artifact:
            raise ValueError(
                f"{context}: YAML cost {existing_block} is tagged {existing_source!r} "
                "but the registered artifact records no cost"
            )
        if existing_source in YAML_ONLY_COST_SOURCES:
            warnings.warn(
                f"{context}: dropping {existing_source} cost {existing_block}: it "
                "describes the replaced artifact, and the new one records no "
                "publishable cost",
                stacklevel=2,
            )
        return {}
    if same_artifact and existing_source == "author_reported":  # author-run artifact
        new_block["source"] = existing_source
    elif "source" not in new_block and existing_source not in {"runner", "salvaged"}:
        raise ValueError(
            f"{context}: artifact cost {new_block} records no cost_source and the "
            f"YAML has no artifact-backed tag ({existing_source=})"
        )
    new_block.setdefault("source", existing_source)
    if new_block["source"] not in COST_SOURCES:
        raise ValueError(
            f"{context}: artifact cost_source {new_block['source']!r} must be one of "
            f"{COST_SOURCES}"
        )
    cost = CommentedMap({key: new_block[key] for key in COST_KEYS if key in new_block})
    cost.fa.set_flow_style()  # one YAML line, units implied by the key suffixes
    return {"cost": cost}


# YAML task sections (dotted under metrics) holding a cost mapping, and the file ref
# whose artifact records that cost
COST_SECTIONS: Final = {
    "discovery": "run_info_file",
    "diatomics": "pred_file",
    "md": "pred_file",
    "phonons.kappa_103": "run_info_file",
    "phonons.kappa_103.harmonic": "run_info_file",
}


def cost_provenance_problems(metrics: Mapping[str, object]) -> list[str]:
    """Cross-check every COST_SECTIONS ``cost`` in a model's ``metrics`` against its
    artifact's recorded cost (aggregated MD CSV, else ``run_metadata``) when that
    exists locally in the cache dir (never downloaded). Publishable artifact cost
    must match key for key (numbers to 1e-6; an author_reported source is curated,
    SEPARATE_RUN_COSTS describe another run and are not compared), legacy artifacts
    (no cost_source) on LEGACY_ARTIFACT_COST_KEYS only. Otherwise only YAML-only
    sources are valid, and tagged cost the YAML omits is flagged. Times of separate
    runs need the discovery section's timing_file, which holds the same cost blocks.
    """
    from matbench_discovery.model_yaml import file_ref_name

    problems: list[str] = []
    discovery: Any = metrics.get("discovery") or {}
    timing_name = file_ref_name(discovery.get("timing_file"))
    timed_costs: list[dict[str, object]] | None = None
    if timing_name and os.path.isfile(timing_path := artifact_path(timing_name)):
        with gzip.open(timing_path, mode="rt", encoding="utf-8") as file:
            timed_costs = [run["cost"] for run in json.load(file)["runs"]]
    for section_path, ref_key in COST_SECTIONS.items():
        section: Any = metrics
        for key in section_path.split("."):
            section = section.get(key) if isinstance(section, Mapping) else None
        if not isinstance(section, Mapping):
            continue
        yaml_cost = dict(section.get("cost") or {})
        yaml_only = yaml_cost.get("source") in YAML_ONLY_COST_SOURCES
        if (
            yaml_cost.get("source") in SEPARATE_RUN_COSTS
            and "run_time_sec" in yaml_cost
        ):
            if timing_name is None:
                problems.append(f"{section_path}: {yaml_cost} without a timing_file")
            elif timed_costs is not None and yaml_cost not in timed_costs:
                problems.append(f"{section_path}: {yaml_cost} not in {timing_name}")
        ref_name = file_ref_name(section.get(ref_key))
        if ref_name is None or not os.path.isfile(
            local_path := artifact_path(ref_name)
        ):
            if ref_name is None and yaml_cost and not yaml_only:
                problems.append(f"{section_path}: {yaml_cost} without a {ref_key}")
            continue
        if section_path == "md":
            import pandas as pd

            from matbench_discovery.metrics.md import aggregate_md_cost

            df_md = pd.read_csv(local_path, index_col="system")
            artifact_cost = cost_block(aggregate_md_cost(df_md))
        else:
            open_fn = gzip.open if local_path.endswith(".gz") else open
            with open_fn(local_path, mode="rt", encoding="utf-8") as file:
                data = json.load(file)
            # diatomics files and author-written run-infos (e.g. DPA-4.1's) predating
            # run_metadata record no cost, which only a non-YAML-only cost contradicts
            if not isinstance(run_metadata := data.get("run_metadata", {}), dict):
                raise TypeError(f"{local_path} has a non-mapping run_metadata")
            artifact_cost = cost_block(run_metadata)
        if not artifact_cost.keys() >= PUBLISHABLE_COST_KEYS:
            if yaml_cost and not yaml_only:
                problems.append(
                    f"{section_path}: cost {yaml_cost} but the artifact records none"
                )
            continue
        if not yaml_cost:
            if "source" in artifact_cost:
                problems.append(f"{section_path}: unregistered cost {artifact_cost}")
            continue
        if yaml_cost["source"] in SEPARATE_RUN_COSTS:
            continue
        legacy = "source" not in artifact_cost
        for key in LEGACY_ARTIFACT_COST_KEYS if legacy else COST_KEYS:
            if key == "source" and yaml_cost["source"] == "author_reported":
                continue  # author-run artifact: the YAML tag is curated
            yaml_val, artifact_val = yaml_cost.get(key), artifact_cost.get(key)
            if _is_finite_number(yaml_val) and _is_finite_number(artifact_val):
                if math.isclose(yaml_val, artifact_val, rel_tol=0, abs_tol=1e-6):
                    continue
            elif yaml_val == artifact_val:
                continue
            problems.append(
                f"{section_path}: {key}: YAML {yaml_val!r} != artifact {artifact_val!r}"
            )
    return problems
