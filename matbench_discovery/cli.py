"""Central argument parser for Matbench Discovery scripts."""

import sys
import traceback
from argparse import ArgumentParser, ArgumentTypeError, Namespace
from collections.abc import Callable, Sequence

from matbench_discovery.enums import Model, TestSubset


def parse_model(value: str) -> Model:
    """Parse a CLI model name into a Model enum member."""
    try:
        return Model.from_ref(value)
    except ValueError as exc:
        raise ArgumentTypeError(f"invalid model: {value}") from exc


cli_parser = ArgumentParser(
    description="CLI flags for evaluation, payload and analysis scripts.",
    allow_abbrev=False,
)

models_arg = cli_parser.add_argument(
    "--models",
    nargs="+",
    type=parse_model,
    choices=Model,
    default=list(Model.active()),
    help="Models to analyze. Defaults to active models, but to every non-pending one "
    "in scripts/evals (reproducibility.py needs exactly one).",
)
payload_group = cli_parser.add_argument_group(
    "payload", "Arguments for controlling payload generation"
)
payload_group.add_argument(
    "--test-subset",
    type=TestSubset,
    default=TestSubset.uniq_protos,
    choices=list(TestSubset),
    help="Which subset of the WBM test set to use for evaluation. "
    "Default is to only use unique Aflow protostructures. "
    "Training sets like MPtrj, sAlex and Omat24 were filtered to remove protostructures"
    " overlap with WBM, resulting in a slightly more out-of-distribution test set.",
)
payload_group.add_argument(
    "--full-roster",
    action="store_true",
    help="Regenerate the complete payload roster instead of selected model records.",
)


def eval_parser() -> ArgumentParser:
    """Extend shared options without leaking task-specific flags to other commands."""
    return ArgumentParser(parents=[cli_parser], add_help=False, allow_abbrev=False)


def parse_cli_args(
    raw_args: Sequence[str] | None = None, *, parser: ArgumentParser = cli_parser
) -> Namespace:
    """Parse shared flags and any script-specific options from raw_args or sys.argv.

    Unknown flags exit with an error so typos can't silently fall back to defaults.
    The one exception is Jupyter: kernels pass their own flags (e.g. --f=kernel.json)
    when running a script's ``# %%`` cells interactively.
    """
    args, unknown = parser.parse_known_args(raw_args)
    if unknown and "ipykernel" not in sys.modules:
        parser.error(f"unrecognized arguments: {' '.join(unknown)}")
    return args


def payload_target_models(cli_args: Namespace) -> list[Model] | None:
    """Models whose site-payload entries to update: None for a --full-roster run,
    which rewrites the whole payload. Exactly one of the two must be selected.
    """
    if cli_args.full_roster == (cli_args.models is not models_arg.default):
        cli_parser.error("select exactly one of --models or --full-roster")
    return None if cli_args.full_roster else cli_args.models


def eval_models(cli_args: Namespace) -> list[Model]:
    """Models an eval script scores: those named with --models, else every registered
    model that isn't pending, so superseded models' published metrics stay current.
    Exits on --full-roster, a payload flag evals would otherwise silently ignore.
    """
    if cli_args.full_roster:
        cli_parser.error("--full-roster selects site payloads, not eval models")
    if cli_args.models is not models_arg.default:
        return list(dict.fromkeys(cli_args.models))
    return [model for model in Model if model.metadata["lifecycle"] != "pending"]


def evaluate_models(
    task: str, models: Sequence[Model], evaluate_one: Callable[[Model], str | None]
) -> int:
    """Run one evaluator per model, returning 0 only if nothing failed.

    Evaluators return a reason string to skip an expected gap (e.g. a force model
    without kappa predictions). Skips are not failures, even when every model is
    skipped, but an unexpected error is, even when other models succeed.
    """
    print(f"Evaluating {task} metrics for {len(models)} model(s)...")
    n_success = n_failed = 0
    for model in models:
        try:
            skip_reason = evaluate_one(model)
        except (ValueError, OSError, KeyError, RuntimeError) as exc:
            print(f"\tError processing {model.label}: {exc}")
            traceback.print_exc()  # unexpected, so keep the full context
            n_failed += 1
            continue
        if skip_reason is None:
            n_success += 1
        else:
            print(f"Skipping {model.label}: {skip_reason}")

    tally = f"{len(models) - n_success - n_failed} skipped, {n_failed} failed"
    if n_success == 0:
        print(f"\nNo models evaluated successfully ({tally})")
    else:
        print(f"\nSuccessfully evaluated {n_success} model(s), {tally}")
    return int(n_failed > 0)


def selected_discovery_models(cli_args: Namespace) -> list[Model]:
    """Return CLI-selected active models that have discovery prediction files, for
    leaderboard payloads. Eval scripts use eval_models instead.
    """
    return [
        model
        for model in cli_args.models
        if model.is_active and (model.metrics.get("discovery") or {}).get("pred_file")
    ]
