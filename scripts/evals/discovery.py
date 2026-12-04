"""Calculate discovery metrics for selected models and write them to model YAMLs."""

from matbench_discovery.cli import (
    cli_args,
    is_full_roster_run,
    selected_discovery_models,
)
from matbench_discovery.enums import Model
from matbench_discovery.metrics.discovery import write_discovery_metrics
from scripts.evals import evaluate_models


def main() -> int:
    """Evaluate complete discovery models and fail if any evaluation fails."""
    models = selected_discovery_models()
    inactive = []  # predictions but not active: a named model must not pass unscored
    for model in cli_args.models:
        if model not in models:
            has_preds = (model.metrics.get("discovery") or {}).get("pred_file")
            reason = f"lifecycle {model.metadata['lifecycle']}" if has_preds else ""
            print(
                f"\nSkipping {model.label}: {reason or 'incomplete discovery metrics'}"
            )
            inactive += [model] if has_preds else []
    if inactive and not is_full_roster_run():
        return 1
    if not models:  # nothing selected has predictions, which is not an error
        return 0

    # deferred: loading every model's WBM predictions costs several GB
    from matbench_discovery.wbm import load_wbm_preds

    # unrounded, like scripts/run_discovery.py: write_discovery_metrics masks outliers
    # before rounding, so both writers must hand it the same raw values
    df_preds = load_wbm_preds(models=models)

    def evaluate_one(model: Model) -> None:
        print(f"\nProcessing {model.label}...")
        written = write_discovery_metrics(model, df_preds, df_preds[model.key])
        for test_subset in written:
            print(f"\tUpdated discovery metrics for {test_subset}")

    return evaluate_models("discovery", models, evaluate_one)


if __name__ == "__main__":
    raise SystemExit(main())
