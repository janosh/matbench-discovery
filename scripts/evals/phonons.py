"""Evaluate MLIP-predicted thermal conductivity metrics against DFT results without
non-analytical correction term (NAC).
"""

from collections.abc import Sequence

from matbench_discovery.cli import eval_models, parse_cli_args
from matbench_discovery.enums import Model
from matbench_discovery.metrics import phonons
from matbench_discovery.phonons import read_kappa_json
from scripts.evals import evaluate_models


def score(model: Model) -> dict[str, float]:
    """Kappa metrics of the model's declared kappa-103 predictions (writes nothing)."""
    # resolves (downloading if needed) and md5-verifies the file, raising if missing
    if (kappa_103_path := model.kappa_103_path) is None:
        raise ValueError(f"{model.name} declares no kappa_103 pred_file")
    df_preds = read_kappa_json(kappa_103_path)
    if rerun_spectra := phonons.load_rerun_spectra(model, df_preds):
        print(f"\tSpectra from the harmonic rerun: {', '.join(rerun_spectra)}")
    return phonons.calc_kappa_metrics(df_preds, rerun_spectra)


def evaluate_one(model: Model) -> str | None:
    """Recompute one model's kappa metrics and update its YAML."""
    if not (kappa_103_path := model.kappa_103_path):
        return "no kappa_103_path found"

    print(f"\nProcessing {model.label}...")
    metrics = score(model)

    for key in ("srme", "sre", "srd"):
        print(f"\tκ_{key.upper()}={metrics[key]:.4f}")
    print(f"\tκ failure rate={metrics['failure_rate']:.2%}")
    print(f"\tImaginary-mode rate={metrics['imaginary_mode_rate']:.2%}")
    print(f"\tSpectrum W1={metrics['spectrum_w1']:.4f} THz")

    phonons.write_metrics_to_yaml(model, metrics, kappa_103_path)
    print(f"\tUpdated {model.yaml_path}")
    return None


def main(raw_args: Sequence[str] | None = None) -> int:
    """Evaluate kappa metrics with the shared sweep's failure and skip handling."""
    cli_args = parse_cli_args(raw_args)
    return evaluate_models("phonons", eval_models(cli_args), evaluate_one)


if __name__ == "__main__":
    raise SystemExit(main())
