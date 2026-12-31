"""Unified molecular dynamics benchmark runner for all MLIP models.

Every model registered in matbench_discovery.calculators runs through this one script.
Model dependency trees conflict, so the script relaunches itself in the model's own
``uv run --with`` environment (--print-cmd prints that command instead). Usage:

    # smoke-test a model end-to-end in seconds before committing to the long run
    uv run scripts/run_md.py --model orb_v3 --dry-run

    # full 20 ps NVT rollouts + metrics over the 8 scored DynaMat systems,
    # each with its reference's time step and thermostat
    uv run scripts/run_md.py --model orb_v3 --write-yaml

    # maintainer-only: add private-label energy/force diagnostics
    MBD_MD_PRIVATE_REF_FILE=/path/to/private-ref.h5 \
        uv run scripts/run_md.py --model orb_v3

    # one slurm array task per system: --systems "${SYSTEMS[$SLURM_ARRAY_TASK_ID]}"
    # (faster for MACE-MP: compiled, it pads every system to the largest one so far)

    # CPU-only, no calculator: rescore a finished run directory's per-system CSVs
    # from its stored rollouts after a scoring change (MD_SCORING_PROTOCOL bump)
    uv run scripts/run_md.py --model orb_v3 --out-dir <run-dir> --rescore --workers 4
"""

# /// script
# requires-python = ">=3.14"
# dependencies = ["ase>=3.30", "numpy", "pandas", "scipy", "tqdm", "matbench-discovery"]
#
# [tool.uv.sources]
# matbench-discovery = { path = "../", editable = true }
# ///

import argparse
import os

from matbench_discovery import artifact_path, today
from matbench_discovery.calculators import (
    CALCULATORS,
    load_calculator,
    resolve_cli_calculator,
)
from matbench_discovery.md import (
    REFERENCE_THERMOSTATS,
    rescore_md_run,
    run_md_benchmark,
)
from matbench_discovery.metrics import md as md_metrics
from matbench_discovery.model_yaml import artifact_filename
from matbench_discovery.runners import (
    add_common_runner_args,
    isolated_run_args,
    run_isolated,
)


def main() -> int:
    """Parse args and run (or dry-run) the MD benchmark for one model."""
    parser = add_common_runner_args(
        argparse.ArgumentParser(description=__doc__),
        dry_run_help="Smoke test: 1 system, a few MD steps, capped reference slice",
        out_dir_help="Defaults to $MBD_CACHE_DIR/models/<family>/<today>-md-nvt/"
        "<model>",
    )
    parser.add_argument(
        "--ref-file",
        help="Reference HDF5. Defaults to auto-downloaded DynaMat v1.0 set",
    )
    parser.add_argument(
        "--private-ref-file",
        default=os.getenv("MBD_MD_PRIVATE_REF_FILE"),
        help=(
            "Private labeled reference HDF5 for maintainer-only energy/force RMSE "
            "diagnostics. Defaults to $MBD_MD_PRIVATE_REF_FILE when set."
        ),
    )
    parser.add_argument("--systems", nargs="+", help="Subset of system names")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument(
        "--device", choices=("cpu", "cuda"), help="Calculator device. default auto"
    )
    parser.add_argument(
        "--write-yaml", action="store_true", help="Write metrics to the model YAML"
    )
    parser.add_argument(
        "--rescore",
        action="store_true",
        help="Recompute the metrics of --out-dir's per-system CSVs from its stored "
        "rollouts and rewrite them in place. CPU-only: loads no calculator and runs "
        "no MD, so it needs neither a GPU nor the model's dependencies.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="With --rescore: systems scored at once, one process each (up to a few "
        "GB of memory per process for the largest rollouts)",
    )
    args = parser.parse_args()

    calc_model = resolve_cli_calculator(
        parser,
        args.model,
        list_models=args.list_models,
        task="md",
        write_yaml=args.write_yaml,
    )
    if calc_model is None:
        return 0
    if args.write_yaml and args.dry_run:
        parser.error("--write-yaml is incompatible with --dry-run")
    # a subset run writes model-level metrics from incomplete coverage; aggregation
    # over all systems belongs to scripts/evals/md.py with an explicit run directory
    if args.write_yaml and args.systems:
        parser.error(
            "--write-yaml needs a full run; a --systems subset would write partial "
            "model metrics. Aggregate with scripts/evals/md.py --md-run-dir <dir>."
        )

    if args.workers < 1:
        parser.error(f"--workers must be >= 1, got {args.workers}")
    if args.workers != 1 and not args.rescore:
        parser.error("--workers only applies to --rescore")
    if args.rescore:
        if (
            not args.out_dir
            or args.dry_run
            or args.print_cmd
            or args.write_yaml
            or args.systems
        ):
            parser.error(
                "--rescore needs --out-dir and takes no --dry-run, --print-cmd, "
                "--write-yaml or --systems; publish with scripts/evals/md.py "
                "--md-run-dir <dir>"
            )
        rescore_md_run(
            model=calc_model,
            out_dir=args.out_dir,
            ref_file=args.ref_file,
            seed=args.seed,
            workers=args.workers,
        )
        return 0

    run_args = isolated_run_args(
        args,
        calc_model,
        {
            "out-dir": args.out_dir,
            "ref-file": args.ref_file,
            "private-ref-file": args.private_ref_file,
            "seed": args.seed,
            "dtype": args.dtype,
            "device": args.device,
        },
        ("write-yaml", "dry-run", "replace-author-reported"),
    )
    if args.systems is not None:
        run_args.extend(("--systems", *args.systems))
    command = CALCULATORS[calc_model].uv_run_cmd("scripts/run_md.py", *run_args)
    if (code := run_isolated(command, print_only=args.print_cmd)) is not None:
        return code

    # the submission Model (None for the emt debug calculator, which has no YAML); its
    # family gives the arch subdir (orb_v3 -> models/orb)
    model = None if calc_model == "emt" else calc_model
    arch_dir = model.family if model else calc_model
    # md_pack_rollouts.py packs <run_dir>/<model>/ folders
    out_dir = args.out_dir or artifact_path(
        f"models/{arch_dir}/{today}-md-nvt/{calc_model}"
    )

    calculator, runtime = load_calculator(
        calc_model, device=args.device, dtype=args.dtype, task="md"
    )
    df_md = run_md_benchmark(
        calculator=calculator,
        model=calc_model,
        out_dir=out_dir,
        ref_file=args.ref_file,
        private_ref_file=args.private_ref_file,
        systems=args.systems,
        seed=args.seed,
        dry_run=args.dry_run,
        runtime=runtime,
    )

    model_metrics = md_metrics.calc_md_metrics(
        df_md,
        expected_systems=set(REFERENCE_THERMOSTATS)
        if args.write_yaml and model
        else None,
        source=f"Not writing metrics.md for {calc_model}",
    )
    print(f"\n{calc_model} model-level MD metrics:")
    for key, val in model_metrics.items():
        print(f"  {key}: {val:.4f}" if isinstance(val, float) else f"  {key}: {val}")

    if args.write_yaml and model:
        md_metrics.register_md_predictions(
            model,
            df_md,
            model_metrics,
            f"{model.artifact_dir}/{artifact_filename(today, 'md_metrics')}",
            replace_author_reported=args.replace_author_reported,
        )
        print(f"Wrote metrics.md to {model.yaml_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
