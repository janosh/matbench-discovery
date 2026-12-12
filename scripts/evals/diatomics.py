"""Calculate diatomic curve metrics for all models and write them to YAML files."""

import gzip
import json
import numbers
from collections.abc import Sequence
from typing import Any

from matbench_discovery.cli import eval_models, parse_cli_args
from matbench_discovery.enums import Model
from matbench_discovery.metrics import diatomics
from matbench_discovery.metrics.diatomics import DiatomicCurves
from scripts.evals import evaluate_models


def score(model: Model) -> dict[str, Any]:
    """Score the model's declared diatomic predictions (writes nothing), returning
    the metrics, run_metadata and vib_freq_coverage write_metrics_to_yaml takes.
    """
    # getter validates the artifact path and downloads/md5-verifies the file
    if (prediction_path := model.diatomics_path) is None:
        raise ValueError(f"{model.name} declares no diatomics pred_file")
    with gzip.open(prediction_path, mode="rb") as file:
        pred_data = json.load(file)

    pbe_ref_curves = diatomics.load_dft_reference_curves("PBE")
    pred_curves = DiatomicCurves.from_dict(pred_data)
    metrics = diatomics.score_diatomic_curves(model, pbe_ref_curves, pred_curves)
    return {
        "metrics": metrics,
        # YAML cost is re-derived from the file's own run_metadata
        "run_metadata": pred_data.get("run_metadata", {}),
        "vib_freq_coverage": diatomics.calc_vib_freq_coverage(
            pbe_ref_curves, pred_curves, metrics
        ),
    }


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
