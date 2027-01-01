"""Small helpers shared by dependency-isolated benchmark runners."""

from __future__ import annotations

import argparse
import glob
import os
import shlex
from typing import TYPE_CHECKING

from matbench_discovery import today
from matbench_discovery.model_yaml import artifact_date_from_prefix

if TYPE_CHECKING:
    from collections.abc import Sequence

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


def runner_parser(
    description: str | None,
    *,
    dry_run_help: str,
    write_yaml_help: str,
    out_dir_help: str = "Defaults to $MBD_CACHE_DIR/models/<family>/<model_key>",
    list_models_help: str = "Print registered models and exit",
) -> argparse.ArgumentParser:
    """Parser with the model-selection and dependency-isolation flags every runner
    shares. Its help shows the description (a runner's docstring) line by line.
    """
    parser = argparse.ArgumentParser(
        description=description, formatter_class=argparse.RawDescriptionHelpFormatter
    )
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
    parser.add_argument("--write-yaml", action="store_true", help=write_yaml_help)
    parser.add_argument("--out-dir", help=out_dir_help)
    parser.add_argument(
        "--device", choices=("cpu", "cuda"), help="Calculator device. default auto"
    )
    parser.add_argument(
        "--dtype",
        choices=("float64", "float32"),
        help="Calculator float precision, only for calculators with a dtype option "
        "(MACE, AlphaNet, PET, ...); default: the calculator's own precision",
    )
    parser.add_argument(
        "--replace-author-reported",
        action="store_true",
        help="With --write-yaml: allow this run's measured cost to replace an "
        "author_reported cost block (refused by default)",
    )
    return parser


def add_shard_args(parser: argparse.ArgumentParser, *, merge_shards_help: str) -> None:
    """Add the merge/shard flags that sharded runners layer on the common flags."""
    parser.add_argument("--merge-shards", action="store_true", help=merge_shards_help)
    parser.add_argument("--shard-dir", help="Override the resumable shard directory")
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


def resolve_shard_dir(
    parser: argparse.ArgumentParser,
    args: argparse.Namespace,
    out_dir: str,
    run_name: str,
) -> tuple[str, str]:
    """Return the resumable shard directory and the date its final artifacts carry.

    Picks --shard-dir, else today's directory, else the only earlier one, so a run can
    be resumed and merged on a later day. Dry runs have their own directories: a smoke
    test can never clobber a real run.
    """
    suffix = f"{run_name}{'-dry-run' if args.dry_run else ''}-shards"
    shard_dir = args.shard_dir or f"{out_dir}/{today}-{suffix}"
    if not args.shard_dir and not os.path.isdir(shard_dir):
        prior_dirs = sorted(filter(os.path.isdir, glob.glob(f"{out_dir}/*-{suffix}")))
        if len(prior_dirs) > 1:
            parser.error(
                f"Multiple shard directories found: {prior_dirs}. "
                "Select one with --shard-dir."
            )
        shard_dir = prior_dirs[0] if prior_dirs else shard_dir
    shard_dir = os.path.normpath(shard_dir)
    return shard_dir, artifact_date_from_prefix(shard_dir, fallback=today)


def isolated_run_args(args: argparse.Namespace, model: CalcModel) -> list[str]:
    """Forward every option that holds a value to a dependency-isolated command."""
    run_args = ["--model", str(model)]
    for name, value in vars(args).items():
        if name in {"model", "print_cmd"} or value is None or value is False:
            continue
        run_args += [f"--{name.replace('_', '-')}"]
        if value is not True:
            run_args += map(str, value if isinstance(value, list) else [value])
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
