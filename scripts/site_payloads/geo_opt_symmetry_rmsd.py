"""Generate geometry-optimization payloads from ML-vs-DFT structure analyses.

To compute paired Parquet analyses and write metrics for a new model, first run
scripts/evals/geo_opt.py.

RMSD values (structure_rmsd_vs_dft) are normalized by (volume per atom)^1/3 and
thus unitless, not in Ångström. Every model is evaluated on all DFT reference
structures: missing predictions and structures the matcher couldn't pair with
their DFT counterpart never enter the CDF, which therefore plateaus at the
model's match rate, and they score 0 in the AUC (metrics.geo_opt.rmsd_auc).
"""

# %%
import numpy as np
import pandas as pd

from matbench_discovery import (
    payload_numerics,
    site_payloads,
    symmetry_files,
)
from matbench_discovery.cli import parse_cli_args, payload_target_models
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.metrics import geo_opt

cli_args = parse_cli_args()
# validate --models/--full-roster before minutes of loading, not at the first write
target_models = payload_target_models(cli_args)
full_roster = target_models is None

symprec = 1e-5
ref_ids = pd.Index(
    pd.read_csv(DataFiles.wbm_summary.path, usecols=["material_id"]).material_id
)


# %% Load all model data
model_data: dict[str, pd.DataFrame] = {}
model_identities: dict[str, dict[str, object]] = {}
for model in cli_args.models:
    if not model.has_geo_opt_analysis:
        continue
    # fetches the (small) analysis if missing so payloads can be regenerated on
    # machines/CI that never ran the model locally
    if (analysis_path := model.geo_opt_analysis_path) is None:
        raise ValueError(f"Missing symmetry analysis for {model.label}")
    print(f"Found {model.label} analysis file:\n  {analysis_path}")
    model_data[model.key] = symmetry_files.read_symmetry_file(
        analysis_path,
        symprec,
        columns=(Key.n_sym_ops_diff, Key.structure_rmsd_vs_dft),
    ).reindex(ref_ids)
    model_identities[model.key] = site_payloads.model_payload_identity(
        model, "geo_opt_analysis", analysis_path
    )

if not model_data:
    print("No geo-opt analysis data for requested models")
    if full_roster:
        raise SystemExit(1)


def payload_provenance(
    parameters: dict[str, object], *, source_files: dict[str, str] | None = None
) -> dict[str, object]:
    """Build shared provenance for one geo-opt payload."""
    return site_payloads.build_payload_provenance(
        generator=__file__,
        benchmark_inputs={"wbm_summary": DataFiles.wbm_summary.path},
        source_files={
            "symmetry_reader": symmetry_files.__file__,
            **(source_files or {}),
        },
        parameters={"symprec": symprec} | parameters,
        packages=("numpy", "pandas", "pyarrow"),
    )


# %% Difference in symmetry-operation counts for ML vs DFT-relaxed structures
sym_ops_models: list[dict[str, object]] = []
for model_key, frame in model_data.items():
    # sort_index + int cast: reindexing to all WBM IDs pads with NaN, so counts come
    # back as floats whose 0.0-vs-0 JSON repr and tie order must not vary
    sym_ops_diff = frame[Key.n_sym_ops_diff]
    value_counts = sym_ops_diff.value_counts().sort_index()
    sym_ops_models.append(
        {
            **model_identities[model_key],
            "sigma": float(f"{sym_ops_diff.std():.3g}"),
            "x": [int(val) for val in value_counts.index],
            "y": value_counts.tolist(),
        }
    )

site_payloads.write_site_payload(
    "sym-ops-diff-bar",
    {
        **payload_provenance({"sigma_significant_digits": 3}),
        "models": sym_ops_models,
    },
    target_models=target_models,
)


# %% Cumulative distribution of RMSD vs DFT over all reference structures
x_max = geo_opt.RMSD_AUC_CUTOFF
rmsd_cdf_models: list[dict[str, object]] = []
for model_key, frame in model_data.items():
    rmsds = frame[Key.structure_rmsd_vs_dft]
    sorted_rmsds = np.sort(rmsds.dropna())
    # denominator is the full test set, so unmatched/missing structures cap the CDF
    cumulative = np.arange(1, len(sorted_rmsds) + 1) / len(rmsds)

    # Sample at most 200 distinct points evenly across the range
    indices = payload_numerics.evenly_spaced_indices(len(sorted_rmsds), 200)
    rmsd_cdf_models.append(
        {
            **model_identities[model_key],
            "auc": float(f"{geo_opt.rmsd_auc(rmsds, ref_ids):.3g}"),
            "x": payload_numerics.round_list(sorted_rmsds[indices]),
            "y": payload_numerics.round_list(cumulative[indices]),
        }
    )

site_payloads.write_site_payload(
    "struct-rmsd-cdf",
    {
        **payload_provenance(
            {
                "auc_significant_digits": 3,
                "cdf_samples": 200,
                "coordinate_decimals": payload_numerics.COORD_DECIMALS,
                "x_max": x_max,
            },
            source_files={
                "payload_numerics": payload_numerics.__file__,
                "geo_opt_metrics": geo_opt.__file__,
            },
        ),
        "models": rmsd_cdf_models,
    },
    target_models=target_models,
)
