"""Compare independent reruns of a task to its registered pred_file and write the
verdict to metrics.<task>.reproducibility in the model YAML (rules in
matbench_discovery/metrics/reproducibility.py).

Each NAME is a canonical artifact name (models/<family>/<key>/..., resolved in the
cache dir) in the model dir or a subfolder like repeat/ (for MD a combined per-system
CSV), scored with the task's own metric code. `rel_changes` lists
each nonzero max relative change, `repeat_rel_change` (--repeat A B) the noise floor
between identical runs. `status` is `reproduced` when every diatomic metric (including
the number of scored curves), or for MD the frame-wise energy_rmse/force_rmse,
changed by at most 1e-3, else `drifted` (needs --cause and --note); a verdict metric
missing from any file gives `inconclusive` (needs --note). Registering a new pred_file
drops the block.

Example:
    uv run scripts/evals/reproducibility.py --task diatomics --models mace_mp_0 \
        --run "published run (2026-06-28, H100)" \
        models/mace/mace-mp-0/2026-06-28-diatomics.json.gz [URL]
"""

import os
import posixpath

from matbench_discovery import artifact_path, file_digest
from matbench_discovery.cli import eval_parser, parse_cli_args
from matbench_discovery.enums import Model
from matbench_discovery.metrics import reproducibility as repro
from matbench_discovery.model_yaml import (
    make_file_ref,
    update_yaml_file,
    validate_artifact_path,
)
from matbench_discovery.remote.download import resolve_verified_file


def main() -> int:
    """Score the registered file and every run, then write the verdict block."""
    parser = eval_parser()
    group = parser.add_argument_group("reproducibility")
    group.add_argument("--task", choices=("diatomics", "md"), required=True)
    group.add_argument(
        "--run",
        nargs="+",
        action="append",
        required=True,
        metavar="LABEL NAME [URL]",
        help="Independent run (repeatable): artifact NAME (models/<family>/<key>/...) "
        "in the cache dir, downloaded from URL if missing",
    )
    group.add_argument(
        "--repeat",
        nargs="+",
        default=[],
        metavar="NAME",
        help=">= 2 identical same-env runs (artifact names) to measure the noise floor",
    )
    group.add_argument("--cause", choices=repro.REPRO_CAUSES)
    group.add_argument("--note", help="One sentence, required unless reproduced")
    group.add_argument(
        "-n",
        "--dry-run",
        action="store_true",
        help="Print the verdict block without writing it to the model YAML",
    )
    args = parse_cli_args(parser=parser)
    if args.full_roster:
        parser.error("--full-roster selects site payloads, not eval models")
    if len(args.models) != 1:
        parser.error("run names belong to one model: pass exactly one --models")
    if any(len(run_spec) not in {2, 3} for run_spec in args.run):
        parser.error(f"--run takes LABEL NAME [URL], got {args.run}")
    if len(args.repeat) == 1:
        parser.error("--repeat takes at least 2 names")
    model: Model = args.models[0]
    task: repro.ReproTask = args.task
    if (registered_path := getattr(model, f"{task}_path")) is None:
        raise ValueError(f"{model.name} has no registered metrics.{task}.pred_file")

    runs: list[dict[str, object]] = []
    run_paths: list[str] = []
    for label, raw_name, *maybe_url in args.run:
        url = maybe_url[0] if maybe_url else None
        name = posixpath.normpath(raw_name)
        validate_artifact_path(name, model.artifact_dir)
        abs_path = resolve_verified_file(
            artifact_path(name), url=url, label=label, md5=None
        )
        file_ref = make_file_ref(
            name,
            url=url,
            size=os.path.getsize(abs_path),
            md5=file_digest(abs_path, "md5"),
        )
        runs.append({"label": label, "file": file_ref})
        run_paths.append(abs_path)

    repeat_names = [posixpath.normpath(name) for name in args.repeat]
    for name in repeat_names:  # same model-dir confinement as --run names
        validate_artifact_path(name, model.artifact_dir)
    repeat_paths = [artifact_path(name) for name in repeat_names]
    registered, *scores = repro.score_files(
        task, model, [registered_path, *run_paths, *repeat_paths]
    )
    block = repro.make_verdict_block(
        task,
        registered,
        scores[: len(runs)],
        runs=runs,
        repeat_scores=scores[len(runs) :],
        cause=args.cause,
        note=args.note,
    )
    print(f"{model.name} {task}: {block}")
    if not args.dry_run:
        key = f"metrics.{task}.reproducibility"
        update_yaml_file(model.yaml_path, key, block, preserve_existing=False)
        print(f"Wrote {key} to {model.yaml_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
