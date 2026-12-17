"""Unified dependency-isolated WBM discovery runner for ASE calculators.

Examples:
    uv run scripts/run_discovery.py --list-models
    uv run scripts/run_discovery.py --model mace_mp_0 --dry-run
    uv run scripts/run_discovery.py --model mace_mp_0
    uv run scripts/run_discovery.py --model mace_mp_0 --merge-shards --write-yaml
    uv run scripts/run_discovery.py --model mace_mp_0 --print-cmd  # for job scripts
"""

# /// script
# requires-python = ">=3.14"
# dependencies = [
#   "ase>=3.29",
#   "numpy",
#   "pandas",
#   "pymatgen>=2026.9.24",
#   "tqdm",
#   "matbench-discovery",
# ]
#
# [tool.uv.sources]
# matbench-discovery = { path = "../", editable = true }
# ///

from __future__ import annotations

import argparse
import glob
from dataclasses import asdict, replace
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from matbench_discovery.calculators import CalcModel

from matbench_discovery import artifact_name, artifact_path, today
from matbench_discovery.calculators import (
    CALCULATORS,
    load_calculator,
    resolve_cli_calculator,
)
from matbench_discovery.cost import with_cost_block
from matbench_discovery.discovery import (
    ARCHIVED_DISCOVERY_MODELS,
    DiscoveryArtifacts,
    RelaxationSettings,
    load_wbm_atoms,
    merge_discovery_shards,
    run_discovery_shard,
    write_discovery_artifacts,
)
from matbench_discovery.enums import Key, Model
from matbench_discovery.metrics.discovery import (
    calc_discovery_metrics,
    write_metrics_to_yaml,
)
from matbench_discovery.model_yaml import (
    artifact_date_from_prefix,
    artifact_filename,
    make_file_ref,
    update_yaml_file,
)
from matbench_discovery.relaxed_structures import (
    GEO_OPT_SCHEMA,
    geo_index_path,
    read_geo_opt_index,
)
from matbench_discovery.runners import (
    add_common_runner_args,
    add_shard_args,
    isolated_run_args,
    resolve_sharded_prefix,
    run_isolated,
    validate_sharded_write_args,
)
from matbench_discovery.runs import partition_material_ids, shard_selection
from matbench_discovery.wbm import load_df_wbm


def build_parser() -> argparse.ArgumentParser:
    """Build the discovery runner command-line parser."""
    parser = add_common_runner_args(
        argparse.ArgumentParser(description=__doc__),
        dry_run_help="Relax four WBM structures for at most two optimizer steps "
        "(custom relaxations run in full)",
    )
    add_shard_args(
        parser,
        merge_shards_help="Strictly merge complete shards and write final artifacts",
        write_yaml_help=(
            "On a complete merge, update artifact paths and discovery metrics"
        ),
    )
    parser.add_argument("--max-force", type=float)
    parser.add_argument("--max-steps", type=int)
    parser.add_argument("--struct-optimizer")
    parser.add_argument(
        "--cell-filter",
        help="ASE filter class name, or 'none' for fixed-cell relaxation",
    )
    return parser


def _resolve_output_paths(
    *,
    out_dir: str,
    settings: RelaxationSettings,
    dry_run: bool,
    shard_dir: str | None,
) -> tuple[str, str, str]:
    """Reuse one prior shard directory and emit canonical final artifact names."""
    dry_suffix = "-dry-run" if dry_run else ""
    run_name = f"{today}-wbm-IS2RE-{settings.struct_optimizer}{dry_suffix}"
    default_prefix = f"{out_dir}/{run_name}"
    selected_shard_dir, artifact_prefix = resolve_sharded_prefix(
        default_prefix=default_prefix,
        prior_shard_pattern=(
            f"{out_dir}/*-wbm-IS2RE-{settings.struct_optimizer}{dry_suffix}-shards"
        ),
        task="discovery",
        shard_dir=shard_dir,
    )
    artifact_date = artifact_date_from_prefix(artifact_prefix, fallback=today)
    artifact_dir = f"{out_dir}/dry-run" if dry_run else out_dir
    return (
        selected_shard_dir,
        f"{artifact_dir}/{artifact_filename(artifact_date, 'discovery')}",
        f"{artifact_dir}/{artifact_filename(artifact_date, 'geo_opt')}",
    )


def _print_cmd_args(args: argparse.Namespace, model: CalcModel) -> list[str]:
    """Forward meaningful CLI options into a dependency-isolated uv command."""
    return isolated_run_args(
        args,
        model,
        {
            "dtype": args.dtype,
            "device": args.device,
            "out-dir": args.out_dir,
            "shard-dir": args.shard_dir,
            "max-force": args.max_force,
            "max-steps": args.max_steps,
            "struct-optimizer": args.struct_optimizer,
            "cell-filter": args.cell_filter,
            "n-shards": args.n_shards,
            "shard-index": args.shard_index,
        },
        ("dry-run", "merge-shards", "write-yaml", "replace-author-reported"),
    )


def _write_yaml_results(
    model: Model,
    artifacts: DiscoveryArtifacts,
    run_metadata: Mapping[str, Any],
    *,
    replace_author_reported: bool = False,
) -> None:
    """Register the new artifacts, their cost block and all discovery subsets."""

    def update_discovery(section: dict[str, Any]) -> dict[str, Any]:
        """Swap in the new pred/run-info refs and the run's own cost block."""
        for key, path in (
            ("pred_file", artifacts.pred_file_path),
            ("run_info_file", artifacts.run_info_path),
        ):
            section[key] = make_file_ref(artifact_name(path))
        return with_cost_block(
            section,
            run_metadata,
            after="run_info_file",
            same_artifact=False,
            context=f"{model.name} metrics.discovery",
            replace_author_reported=replace_author_reported,
        )

    geo_name = artifact_name(artifacts.geo_opt_file_path)
    read_geo_opt_index(artifacts.geo_opt_file_path)
    geo_refs = {
        "pred_file": make_file_ref(geo_name),
        "format_version": GEO_OPT_SCHEMA,
        "index_file": make_file_ref(geo_index_path(geo_name)),
    }

    def update_geometry(section: dict[str, Any]) -> dict[str, Any]:
        # A new relaxation invalidates the previous analysis even on a same-day rerun.
        for key in ("analysis_input_md5", "rmsd_auc", "symprec=1e-2", "symprec=1e-5"):
            section.pop(key, None)
        return section | geo_refs

    for task, update in (
        ("discovery", update_discovery),
        ("geo_opt", update_geometry),
    ):
        update_yaml_file(model.yaml_path, f"metrics.{task}", update)
        print(f"Updated {task} file refs; re-upload if a prior Figshare URL existed")
    write_metrics_to_yaml(
        model,
        calc_discovery_metrics(load_df_wbm(), artifacts.predictions[Key.e_form_pred]),
    )


def main(raw_args: Sequence[str] | None = None) -> int:
    """Run, resume, or merge the unified WBM discovery benchmark."""
    parser = build_parser()
    args = parser.parse_args(raw_args)

    calc_model = resolve_cli_calculator(
        parser,
        args.model,
        list_models=args.list_models,
        archived_reasons=ARCHIVED_DISCOVERY_MODELS,
        task="discovery",
    )
    if calc_model is None:
        return 0
    validate_sharded_write_args(parser, args)

    command = CALCULATORS[calc_model].uv_run_cmd(
        "scripts/run_discovery.py", *_print_cmd_args(args, calc_model)
    )
    if (code := run_isolated(command, print_only=args.print_cmd)) is not None:
        return code

    try:
        settings = RelaxationSettings.from_model(
            calc_model,
            max_force=args.max_force,
            max_steps=args.max_steps,
            struct_optimizer=args.struct_optimizer,
            cell_filter=args.cell_filter,
        )
        if args.dry_run and settings.max_steps:
            settings = replace(settings, max_steps=min(settings.max_steps, 2))
    except (TypeError, ValueError) as exc:
        parser.error(str(exc))

    # the submission Model (None for the emt debug calculator, which has no YAML)
    model = None if calc_model == "emt" else calc_model
    model_dir = model.artifact_dir if model else f"models/{calc_model}"
    out_dir = args.out_dir or artifact_path(model_dir)
    try:
        shard_dir, pred_file_path, geo_opt_file_path = _resolve_output_paths(
            out_dir=out_dir,
            settings=settings,
            dry_run=args.dry_run,
            shard_dir=args.shard_dir,
        )
    except ValueError as exc:
        parser.error(str(exc))

    if args.merge_shards:
        shard_suffix = f"{args.n_shards:03d}" if args.n_shards is not None else "*"
        shard_paths = sorted(glob.glob(f"{shard_dir}/shard-*-of-{shard_suffix}.jsonl"))
        if args.dry_run:
            expected_material_ids = list(load_wbm_atoms(calc_model, dry_run=True))
        else:
            expected_material_ids = list(map(str, load_df_wbm().index))
        try:
            merged_run = merge_discovery_shards(
                shard_paths,
                model=calc_model,
                expected_material_ids=expected_material_ids,
            )
        except (OSError, TypeError, ValueError) as exc:
            parser.error(str(exc))
        # a merge where every relaxation failed must not register as a run
        if all(record.error is not None for record in merged_run.records):
            parser.error(
                f"{calc_model}: merged shards hold 0 successful relaxations out of "
                f"{len(merged_run.records):,} attempts"
            )
        if args.write_yaml and model is not None:
            # official metrics must come from the model's verified protocol
            settings = merged_run.run_metadata["settings"]
            verified_settings = asdict(RelaxationSettings.from_model(model))
            if settings != verified_settings:
                parser.error(
                    "Cannot write discovery YAML metrics from CLI-overridden "
                    f"relaxation settings: shards used {settings}, {model} YAML "
                    f"specifies {verified_settings}"
                )
        artifacts = write_discovery_artifacts(
            merged_run,
            pred_file_path=pred_file_path,
            geo_opt_file_path=geo_opt_file_path,
            # models trained on MP2020-corrected energies must not be corrected twice
            apply_mp2020=not (model and model.metadata.get("mp2020_corrected_targets")),
        )
        print(
            f"Wrote {artifacts.n_success:,} predictions "
            f"({artifacts.n_failed:,} failures) to {artifacts.pred_file_path}"
        )
        print(f"Wrote relaxed structures to {artifacts.geo_opt_file_path}")
        print(f"Wrote run provenance to {artifacts.run_info_path}")
        if args.write_yaml:
            if model is None:
                print(f"Skipping YAML write: {calc_model!r} is not a Model")
            else:
                _write_yaml_results(
                    model,
                    artifacts,
                    merged_run.run_metadata,
                    replace_author_reported=args.replace_author_reported,
                )
                print(f"Updated discovery and geo-opt metadata in {model.yaml_path}")
        return 0

    try:
        n_shards, shard_index = shard_selection(args.n_shards, args.shard_index)
        atoms_by_id = load_wbm_atoms(calc_model, dry_run=args.dry_run)
        shard_assignments = partition_material_ids(atoms_by_id, n_shards)
    except ValueError as exc:
        parser.error(str(exc))
    dataset_material_ids = list(atoms_by_id)
    assigned_material_ids = shard_assignments[shard_index]
    atoms_by_id = {
        material_id: atoms_by_id[material_id] for material_id in assigned_material_ids
    }
    shard_path = f"{shard_dir}/shard-{shard_index:03d}-of-{n_shards:03d}.jsonl"
    calculator, runtime = load_calculator(
        calc_model, device=args.device, dtype=args.dtype
    )
    shard = run_discovery_shard(
        calculator=calculator,
        runtime=runtime,
        model=calc_model,
        atoms_by_id=atoms_by_id,
        assigned_material_ids=assigned_material_ids,
        shard_path=shard_path,
        shard_index=shard_index,
        n_shards=n_shards,
        settings=settings,
        dataset_material_ids=dataset_material_ids,
    )
    n_failures = sum(record.error is not None for record in shard.records)
    print(
        f"Wrote shard {shard_index + 1}/{n_shards} with "
        f"{len(shard.records):,} records ({n_failures:,} failures) to {shard_path}"
    )
    return int(n_failures > 0)


if __name__ == "__main__":
    raise SystemExit(main())
