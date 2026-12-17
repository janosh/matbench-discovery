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
import operator

import numpy as np
import pandas as pd

from matbench_discovery import (
    artifact_path,
    payload_numerics,
    site_payloads,
    symmetry_files,
)
from matbench_discovery.cli import parse_cli_args, payload_target_models
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.metrics import geo_opt
from matbench_discovery.model_yaml import file_ref_name, file_ref_url, symprec_key
from matbench_discovery.remote.download import resolve_verified_file

cli_args = parse_cli_args()
# validate --models/--full-roster before minutes of loading, not at the first write
target_models = payload_target_models(cli_args)
full_roster = target_models is None

symprec = 1e-5
metric_lvl = "metric"
symprec_str = symprec_key(symprec)
df_dft_analysis = pd.read_csv(DataFiles.wbm_dft_geo_opt_symprec_1e_5.path, index_col=0)


# %% Load all model data
model_data: dict[str, pd.DataFrame] = {}
model_identities: dict[str, dict[str, object]] = {}
for model in cli_args.models:
    metrics = model.metrics.get("geo_opt") or {}
    if not file_ref_name(metrics.get("pred_file")):
        continue

    symprec_metrics = metrics.get(symprec_str) or {}
    analysis_ref = symprec_metrics.get("analysis_file")
    if not (analysis_name := file_ref_name(analysis_ref)):
        print(f"Warning: {model.label} has no analysis file for {symprec_str}")
        continue

    analysis_path = artifact_path(analysis_name)
    # fetch the (small) symmetry analysis from figshare if missing so payloads can
    # be regenerated on machines/CI that never ran the model locally
    resolve_verified_file(
        analysis_path,
        url=file_ref_url(analysis_ref),
        label=model.label,
        md5=analysis_ref.get("md5") if isinstance(analysis_ref, dict) else None,
    )

    print(f"Found {model.label} analysis file:\n  {analysis_name}")
    model_data[model.key] = symmetry_files.read_symmetry_file(
        analysis_path,
        symprec,
        columns=(Key.spg_num, Key.n_sym_ops_diff, Key.structure_rmsd_vs_dft),
    )
    model_identities[model.key] = site_payloads.model_payload_identity(
        model, "geo_opt_analysis", analysis_path
    )

if not model_data:
    print("No geo-opt analysis data for requested models")
    if full_roster:
        raise SystemExit(1)

model_keys = tuple(model_data)
print(f"\nLoaded {len(model_data)=} models, joined with DFT data into df_all")
df_all = pd.concat(
    model_data | {Key.dft.label: df_dft_analysis},
    axis="columns",
    names=["model", "metric"],
).reindex(df_dft_analysis.index)  # the test set: drops IDs outside the DFT reference
del model_data


# %% ML-vs-DFT relaxed spacegroup correspondence
df_spg = df_all.xs(Key.spg_num, level=metric_lvl, axis="columns").convert_dtypes()
spg_sankey_models: list[dict[str, object]] = []
for model_key in model_keys:
    # get most common pairs of DFT/Model spacegroups
    common_dft_spgs, common_model_spgs = zip(
        *df_spg[[Key.dft.label, model_key]].value_counts().head(10).index,
        strict=True,
    )
    df_spg_common = df_spg[
        df_spg[Key.dft.label].isin(common_dft_spgs)
        & df_spg[model_key].isin(common_model_spgs)
    ].sort_values(by=Key.dft.label)
    spg_sankey_models.append(
        {
            **model_identities[model_key],
            **payload_numerics.sankey_payload(df_spg_common, Key.dft.label, model_key),
        }
    )


def payload_provenance(
    parameters: dict[str, object], *, source_files: dict[str, str] | None = None
) -> dict[str, object]:
    """Build shared provenance for one geo-opt payload."""
    return site_payloads.build_payload_provenance(
        generator=__file__,
        benchmark_inputs={
            "wbm_dft_geo_opt_symprec_1e_5": (
                DataFiles.wbm_dft_geo_opt_symprec_1e_5.path
            )
        },
        source_files={
            "symmetry_reader": symmetry_files.__file__,
            **(source_files or {}),
        },
        parameters={"symprec": symprec} | parameters,
        packages=("numpy", "pandas", "pyarrow", "pymatviz"),
    )


# one combined payload for all models (writer sorts entries for determinism)
site_payloads.write_site_payload(
    "spg-sankeys",
    {
        **payload_provenance(
            {
                "coordinate_decimals": payload_numerics.COORD_DECIMALS,
                "top_spacegroup_pairs": 10,
            },
            source_files={"payload_numerics": payload_numerics.__file__},
        ),
        "models": spg_sankey_models,
    },
    target_models=target_models,
)


# %% Difference in symmetry-operation counts for ML vs DFT-relaxed structures
df_sym_ops_diff = pd.DataFrame(
    {model_key: df_all[model_key, Key.n_sym_ops_diff] for model_key in model_keys}
)
models_by_std = sorted(df_sym_ops_diff.std().items(), key=operator.itemgetter(1))
sym_ops_models: list[dict[str, object]] = []
for raw_model_key, std_dev in models_by_std:
    # sort_index + int cast: multi-model runs concat to a NaN-padded float column but
    # single-model runs stay int, which flips both value_counts' tie order and the
    # 0.0-vs-0 JSON repr, breaking merge == full-regen byte identity
    model_key = str(raw_model_key)
    value_counts = df_sym_ops_diff[model_key].value_counts().sort_index()
    sym_ops_models.append(
        {
            **model_identities[model_key],
            "sigma": float(f"{std_dev:.3g}"),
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
df_rmsd = df_all.xs(Key.structure_rmsd_vs_dft, level=metric_lvl, axis="columns")
rmsd_cdf_models: list[dict[str, object]] = []
for model_key in model_keys:
    rmsds = df_rmsd[model_key]
    sorted_rmsds = np.sort(rmsds.dropna())
    # denominator is the full test set, so unmatched/missing structures cap the CDF
    cumulative = np.arange(1, len(sorted_rmsds) + 1) / len(rmsds)

    # Sample at most 200 distinct points evenly across the range
    indices = payload_numerics.evenly_spaced_indices(len(sorted_rmsds), 200)
    rmsd_cdf_models.append(
        {
            **model_identities[model_key],
            "auc": float(f"{geo_opt.rmsd_auc(rmsds, df_rmsd.index):.3g}"),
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
