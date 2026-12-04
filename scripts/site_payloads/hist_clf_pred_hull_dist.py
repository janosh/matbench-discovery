"""Generate binned stability-classification payload data for each model.

The histograms use model-predicted energy to the convex hull for materials in the WBM
data set and separate true/false positives/negatives.
"""

# %%
from matbench_discovery import STABILITY_THRESHOLD, payload_numerics, site_payloads
from matbench_discovery.cli import (
    is_full_roster_run,
    parse_cli_args,
    selected_discovery_models,
)
from matbench_discovery.enums import Key
from matbench_discovery.metrics import discovery
from matbench_discovery.wbm import load_wbm_preds

cli_args = parse_cli_args()
# check --models/--full-roster before loading, not at the write
target_models = None if is_full_roster_run(cli_args) else cli_args.models

models_to_plot = selected_discovery_models(cli_args)
df_preds = load_wbm_preds(models=models_to_plot, subset=cli_args.test_subset)


# %%
# site payload: per-model stability-classification counts on shared hull-dist bins
# (binned over the displayed x-range only)
n_bins = 64
hist_range = (-0.45, 0.45)
clf_models: list[dict[str, object]] = []
for model in models_to_plot:
    # leaderboard rounding, so F1 and TP/FN/FP/TN masks match the YAML's metrics
    metric_reference, model_preds = discovery.prepare_model_predictions(
        df_preds, df_preds[model.key]
    )
    each_true = metric_reference[Key.each_true]
    each_pred = discovery.pred_hull_dist(
        model_preds, each_true, metric_reference[Key.e_form_dft]
    )
    true_pos, false_neg, false_pos, true_neg = discovery.classify_stable(
        each_true, each_pred
    )
    f1_score = discovery.stable_metrics(each_true, each_pred)["F1"]
    clf_models.append(
        {
            **site_payloads.discovery_model_identity(model),
            "f1": round(f1_score, 4),
        }
        | {
            key: payload_numerics.histogram(
                each_pred[mask], bins=n_bins, value_range=hist_range
            )["y"]
            for key, mask in (
                ("tp", true_pos),
                ("fn", false_neg),
                ("fp", false_pos),
                ("tn", true_neg),
            )
        }
    )
# bin centers depend only on the bin count/range, not the per-model data
bin_centers = payload_numerics.histogram([], bins=n_bins, value_range=hist_range)["x"]
provenance = site_payloads.build_discovery_payload_provenance(
    generator=__file__,
    test_subset=cli_args.test_subset.value,
    parameters={
        "coordinate_decimals": payload_numerics.COORD_DECIMALS,
        "f1_decimals": 4,
        "histogram_bins": n_bins,
        "histogram_range": list(hist_range),
        "stability_threshold": STABILITY_THRESHOLD,
    },
    packages=("scikit-learn",),
)
site_payloads.write_site_payload(
    "hist-clf-pred-hull-dist",
    {
        **provenance,
        "bin_centers": bin_centers,
        "models": clf_models,
    },
    target_models=target_models,
)
