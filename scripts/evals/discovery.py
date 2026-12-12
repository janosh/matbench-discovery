"""Calculate discovery metrics for selected models and write them to model YAMLs."""

from collections.abc import Sequence

import pandas as pd

from matbench_discovery import wbm
from matbench_discovery.cli import eval_models, parse_cli_args
from matbench_discovery.enums import Model, TestSubset
from matbench_discovery.metrics import discovery
from scripts.evals import evaluate_models


def score(
    model: Model, df_wbm: pd.DataFrame | None = None
) -> dict[TestSubset, dict[str, float]]:
    """Discovery metrics of the model's WBM predictions (writes nothing).

    df_wbm defaults to loading only this model's predictions; pass a frame loaded
    for several models to share one load.
    """
    if df_wbm is None:
        df_wbm = wbm.load_wbm_preds(models=[model])
    if df_wbm[model.key].isna().all():
        raise ValueError(f"{model.name} has no usable discovery predictions")
    return discovery.calc_discovery_metrics(df_wbm, df_wbm[model.key])


def main(raw_args: Sequence[str] | None = None) -> int:
    """Score every selected model with discovery predictions, superseded ones
    included, and fail if any evaluation fails.
    """
    models = []
    for model in eval_models(parse_cli_args(raw_args)):
        if (model.metrics.get("discovery") or {}).get("pred_file"):
            models += [model]
        else:
            print(f"\nSkipping {model.label}: no discovery pred_file")
    if not models:  # nothing selected has predictions, which is not an error
        return 0

    df_preds = wbm.load_wbm_preds(models=models)

    def evaluate_one(model: Model) -> None:
        print(f"\nProcessing {model.label}...")
        discovery.write_metrics_to_yaml(model, score(model, df_preds))
        print(f"\tUpdated metrics.discovery in {model.yaml_path}")

    return evaluate_models("discovery", models, evaluate_one)


if __name__ == "__main__":
    raise SystemExit(main())
