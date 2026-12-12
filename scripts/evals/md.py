"""Aggregate per-system MD metric files and write model-level metrics to YAML."""

from glob import glob

import pandas as pd

from matbench_discovery import today
from matbench_discovery.cli import (
    eval_models,
    eval_parser,
    models_arg,
    parse_cli_args,
)
from matbench_discovery.enums import Model
from matbench_discovery.md import REFERENCE_THERMOSTATS, find_md_metric_csvs
from matbench_discovery.metrics import md as md_metrics
from matbench_discovery.model_yaml import artifact_filename
from scripts.evals import evaluate_models

parser = eval_parser()
md_group = parser.add_argument_group("md")
md_group.add_argument(
    "--md-run-dir",
    help="Combine MD metric CSVs from this directory instead of the declared file. "
    "Without --models, evaluates the models it has CSVs for.",
)
md_group.add_argument(
    "--replace-author-reported",
    action="store_true",
    help="Let artifact-backed cost replace an author_reported YAML cost block.",
)


def run_dir_models(run_dir: str) -> list[Model]:
    """Models with MD metric CSVs in ``run_dir``, raising on file names without one."""
    paths = glob("*-md-metrics*.csv.gz", root_dir=run_dir)
    if not paths:
        raise FileNotFoundError(f"No MD metric CSVs in {run_dir!r}")
    # <date>-<model>-md-metrics*, as find_md_metric_csvs matches; names have no dash
    names = {path.partition("-md-metrics")[0][len("2026-01-01-") :] for path in paths}
    if unknown := sorted(names - set(Model.__members__)):
        raise ValueError(f"{run_dir} has MD metric CSVs of unknown models {unknown}")
    return [Model[name] for name in sorted(names)]


def resolve_metrics(
    model: Model, run_dir: str | None
) -> tuple[pd.DataFrame, str | None] | None:
    """Read the declared prediction or the explicitly selected run directory.

    Return a destination only for a fresh combination that the caller must persist.
    """
    if run_dir is None:
        # getter verifies/downloads the declared file and raises if it is missing
        if (md_path := model.md_path) is None:
            return None
        df_md = pd.read_csv(md_path, index_col="system")
        if (
            model.metadata["lifecycle"] == "pending"
            and "rollout_duration_fs" not in df_md
        ):
            raise ValueError(f"{md_path}: missing rollout_duration_fs, rescore the run")
        # its YAML cost (cost.cost_provenance_problems) and the site table count every
        # row, so a registered file must not hold rows that scores leave out
        if dropped := sorted(set(df_md.index) & md_metrics.DROPPED_REFERENCE_SYSTEMS):
            raise ValueError(
                f"{md_path} has rows for {dropped} in metrics.md."
                "DROPPED_REFERENCE_SYSTEMS: re-combine its run without them via "
                "scripts/evals/md.py --md-run-dir <run-dir>"
            )
        return df_md, None
    # Rows of dropped reference systems are left out of scores and the combined
    # file; skipping emptied shards keeps their columns from changing dtypes.
    frames = [
        df_shard
        for path in find_md_metric_csvs(run_dir, model)
        if not (df_shard := md_metrics.read_md_metric_csv(path)).empty
    ]
    if not frames:
        raise ValueError(f"{run_dir} has no {model} rows for scored MD systems")
    # Retain duplicates so the coverage check rejects ambiguous reruns.
    pred_file = f"{model.artifact_dir}/{artifact_filename(today, 'md_metrics')}"
    return pd.concat(frames), pred_file


def score_systems(df_md: pd.DataFrame) -> dict[str, object]:
    """MD metrics, once the per-system rows cover exactly the reference systems
    and were all scored with the current metrics.md.MD_SCORING_PROTOCOL.
    """
    return md_metrics.calc_md_metrics(
        df_md, expected_systems=set(REFERENCE_THERMOSTATS)
    )


def score(model: Model) -> dict[str, object]:
    """MD metrics of the model's declared prediction file (writes nothing)."""
    if (resolved := resolve_metrics(model, None)) is None:
        raise ValueError(f"{model.name} declares no md pred_file")
    return score_systems(resolved[0])


def main(raw_args: list[str] | None = None) -> int:
    """Evaluate MD metrics with the shared sweep's failure and skip handling."""
    args = parse_cli_args(raw_args, parser=parser)
    models = eval_models(args)
    if args.md_run_dir:
        found = run_dir_models(args.md_run_dir)
        if args.models is models_arg.default:
            models = found

    def evaluate_one(model: Model) -> str | None:
        resolved = resolve_metrics(model, args.md_run_dir)
        if resolved is None:
            return "no declared MD prediction"
        df_md, new_pred_file = resolved
        metrics = score_systems(df_md)
        for key, value in metrics.items():
            shown = f"{value:.4f}" if isinstance(value, float) else value
            print(f"\t{key}={shown}")
        if new_pred_file is None:  # recompute: keep the file's URL, size and checksum
            md_metrics.write_metrics_to_yaml(model, metrics)
        else:
            md_metrics.register_md_predictions(
                model,
                df_md,
                metrics,
                new_pred_file,
                replace_author_reported=args.replace_author_reported,
            )
            print(f"\tCombined {len(df_md)} systems into {new_pred_file}")
        print(f"\tUpdated {model.yaml_path}")
        return None

    return evaluate_models("MD", models, evaluate_one)


if __name__ == "__main__":
    raise SystemExit(main())
