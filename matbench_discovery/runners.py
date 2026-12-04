"""Small helpers shared by dependency-isolated benchmark runners."""

from __future__ import annotations

import glob
import os
import shlex
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import argparse
    from collections.abc import Mapping, Sequence

    from matbench_discovery.calculators import CalcModel


# set in the relaunched process so it runs instead of relaunching again
ISOLATED_ENV_VAR = "MBD_ISOLATED_RUNNER"


def run_isolated(command: Sequence[str], *, print_only: bool) -> int | None:
    """Print the model's dependency-isolated uv command (--print-cmd) or replace this
    process with it, unless this process already is that command (returns None).
    """
    if print_only:
        print(shlex.join(command))
        return 0
    if os.environ.get(ISOLATED_ENV_VAR) != "1":
        os.execvpe(command[0], list(command), {**os.environ, ISOLATED_ENV_VAR: "1"})  # noqa: S606
    return None


def add_common_runner_args(
    parser: argparse.ArgumentParser,
    *,
    dry_run_help: str,
    out_dir_help: str = "Defaults to $MBD_CACHE_DIR/models/<family>/<model_key>",
    list_models_help: str = "Print registered models and exit",
) -> argparse.ArgumentParser:
    """Add the model-selection and dependency-isolation flags every runner shares."""
    parser.add_argument(
        "--model", help="Model enum name or model_key (or emt for the debug calculator)"
    )
    parser.add_argument("--list-models", action="store_true", help=list_models_help)
    parser.add_argument(
        "--print-cmd",
        action="store_true",
        help="Print the dependency-isolated uv command and exit instead of running it",
    )
    parser.add_argument("--dry-run", action="store_true", help=dry_run_help)
    parser.add_argument("--out-dir", help=out_dir_help)
    parser.add_argument(
        "--dtype",
        choices=("float64", "float32"),
        default="float64",
        help="Calculator float precision; non-default values need a calculator "
        "with a dtype option (MACE, AlphaNet, PET). default float64",
    )
    parser.add_argument(
        "--replace-author-reported",
        action="store_true",
        help="With --write-yaml: allow this run's measured cost to replace an "
        "author_reported cost block (refused by default)",
    )
    return parser


def add_shard_args(
    parser: argparse.ArgumentParser, *, merge_shards_help: str, write_yaml_help: str
) -> None:
    """Add the merge/shard flags that sharded runners layer on the common flags."""
    parser.add_argument("--merge-shards", action="store_true", help=merge_shards_help)
    parser.add_argument("--write-yaml", action="store_true", help=write_yaml_help)
    parser.add_argument("--shard-dir", help="Override the resumable shard directory")
    parser.add_argument(
        "--device", choices=("cpu", "cuda"), help="Calculator device. default auto"
    )
    parser.add_argument(
        "--n-shards",
        type=int,
        help="Number of atom-balanced shards. default 1",
    )
    parser.add_argument(
        "--shard-index",
        type=int,
        help="Zero-based shard index, required with --n-shards > 1 and in Slurm "
        "arrays (e.g. --shard-index $SLURM_ARRAY_TASK_ID with --array=0-<n-1>)",
    )


def resolve_sharded_prefix(
    *,
    default_prefix: str,
    prior_shard_pattern: str,
    task: str,
    shard_dir: str | None,
) -> tuple[str, str]:
    """Select one resumable shard directory and its aligned artifact prefix."""
    selected_shard_dir = shard_dir or f"{default_prefix}-shards"
    if shard_dir is None and not os.path.isdir(selected_shard_dir):
        candidates = sorted(
            path for path in glob.glob(prior_shard_pattern) if os.path.isdir(path)
        )
        if len(candidates) > 1:
            raise ValueError(
                f"Multiple {task} shard directories found: {candidates}. "
                "Select one with --shard-dir."
            )
        if candidates:
            selected_shard_dir = candidates[0]
    selected_shard_dir = os.path.normpath(selected_shard_dir)
    return selected_shard_dir, selected_shard_dir.removesuffix("-shards")


def isolated_run_args(
    args: argparse.Namespace,
    model: CalcModel,
    value_options: Mapping[str, object],
    flags: Sequence[str],
) -> list[str]:
    """Forward set values and enabled flags to a dependency-isolated command."""
    run_args = ["--model", str(model)]
    for option, value in value_options.items():
        if value is not None:
            run_args.extend((f"--{option}", str(value)))
    run_args.extend(
        f"--{flag}" for flag in flags if getattr(args, flag.replace("-", "_"))
    )
    return run_args


def validate_sharded_write_args(
    parser: argparse.ArgumentParser,
    args: argparse.Namespace,
    *,
    write_requires_merge: bool = True,
) -> None:
    """Reject write/merge/shard combinations shared by sharded runners.

    write_requires_merge=False allows --write-yaml without --merge-shards, for
    runners whose unsharded run writes the final artifact (the caller must then
    reject --write-yaml on a single shard of a multi-shard run itself).
    """
    if write_requires_merge and args.write_yaml and not args.merge_shards:
        parser.error("--write-yaml is only supported with --merge-shards")
    if args.write_yaml and args.dry_run:
        parser.error("--write-yaml is incompatible with --dry-run")
    if args.merge_shards and args.shard_index is not None:
        parser.error("--shard-index is incompatible with --merge-shards")
