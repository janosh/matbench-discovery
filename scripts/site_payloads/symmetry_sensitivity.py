"""Compare MoyoPy over a fixed sample without expanding the scored model files."""

from concurrent.futures import ProcessPoolExecutor
from typing import Any

import pandas as pd

from matbench_discovery import site_payloads, wbm_symmetry
from matbench_discovery.cli import parse_cli_args, payload_target_models
from matbench_discovery.enums import DataFiles, Model
from matbench_discovery.wbm_symmetry import TOLERANCES

SAMPLE_SIZE, SEED = 20_000, 42


def analyze(model: Model, references: dict[float, pd.DataFrame]) -> dict[str, Any]:
    """Use one sample across models and tolerances, regardless of prediction order."""
    path = model.geo_opt_path
    if not path:
        raise ValueError(f"Missing geometry file for {model.key}")
    groups, excluded = wbm_symmetry.scan_model(path, references[TOLERANCES[0]].index)
    print(f"{model.key}: {len(groups)} analyzed, {excluded} overlapping", flush=True)
    return {
        **site_payloads.model_payload_identity(model, "geometry", path),
        **wbm_symmetry.tolerance_metrics(groups, references),
        "overlapping": excluded,
    }


if __name__ == "__main__":
    args = parse_cli_args()
    targets = payload_target_models(args)
    models = [model for model in args.models if model.has_geo_opt_analysis]
    if models:
        reference = wbm_symmetry.load_reference(TOLERANCES)
        ids = (
            pd.read_csv(DataFiles.wbm_summary.path, usecols=["material_id"])
            .set_index("material_id")
            .sort_index()
            .sample(n=SAMPLE_SIZE, random_state=SEED)
            .index
        )
        sample = {prec: frame.loc[ids] for prec, frame in reference.items()}
        with ProcessPoolExecutor(max_workers=min(6, len(models))) as pool:
            records = list(pool.map(analyze, models, [sample] * len(models)))
    else:
        records = []
    site_payloads.write_site_payload(
        "symmetry-sensitivity",
        {
            **site_payloads.build_payload_provenance(
                generator=__file__,
                benchmark_inputs={
                    "wbm_summary": DataFiles.wbm_summary.path,
                    "wbm_symmetry": DataFiles.wbm_symmetry.path,
                },
                source_files={"wbm_symmetry": wbm_symmetry.__file__},
                parameters={"sample_size": SAMPLE_SIZE, "seed": SEED},
                packages=("moyopy", "pymatgen", "pandas", "numpy"),
            ),
            "tolerances": list(TOLERANCES),
            "models": records,
        },
        target_models=targets,
    )
