"""Calculate diatomic curve metrics for all models and write them to YAML files."""

import gzip
import json
import numbers
from collections.abc import Sequence
from typing import Any

from matbench_discovery.cli import eval_models, parse_cli_args
from matbench_discovery.enums import Model
from matbench_discovery.metrics import diatomics
from scripts.evals import evaluate_models


def score(model: Model) -> dict[str, Any]:
    """Score the model's declared predictions without writing metrics."""
    if (path := model.diatomics_path) is None:
        raise ValueError(f"{model.name} declares no diatomics pred_file")
    with gzip.open(path) as file:
        return diatomics.score_predictions(model, json.load(file))


def evaluate_one(model: Model) -> str | None:
    """Score one model's diatomic predictions and write its metrics to YAML."""
    if model.diatomics_path is None:
        return "no pred_file in diatomics config"

    mean_metrics = diatomics.write_metrics_to_yaml(model, **score(model))
    print(f"{model.label}:")
    for metric, value in mean_metrics.items():
        value_str = f"{value:.5}" if isinstance(value, numbers.Real) else str(value)
        print(f"  {metric}: {value_str}")
    return None


def main(raw_args: Sequence[str] | None = None) -> int:
    """Evaluate diatomic metrics with the shared sweep's failure and skip handling."""
    cli_args = parse_cli_args(raw_args)
    return evaluate_models("diatomic", eval_models(cli_args), evaluate_one)


if __name__ == "__main__":
    raise SystemExit(main())
