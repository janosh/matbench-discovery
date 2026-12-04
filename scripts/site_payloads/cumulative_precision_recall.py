"""Generate cumulative precision and recall payload data for all models.

Cumulative here means descending the list of test-set materials ranked by
model-predicted stability, starting from the most stable, and updating each metric
after every new material. This simulates a materials screening campaign and shows the
expected hit rate for a given DFT calculation budget.
"""

# %%
import numpy as np

from matbench_discovery import STABILITY_THRESHOLD, payload_numerics, site_payloads
from matbench_discovery.cli import (
    is_full_roster_run,
    parse_cli_args,
    selected_discovery_models,
)
from matbench_discovery.enums import Key
from matbench_discovery.metrics.discovery import classify_stable
from matbench_discovery.metrics.element_errors import load_hull_dist_preds

cli_args = parse_cli_args()
# check --models/--full-roster before loading, not at the write
target_models = None if is_full_roster_run(cli_args) else cli_args.models

models = selected_discovery_models(cli_args)
df_preds, df_each_pred = load_hull_dist_preds(models, cli_args.test_subset)


# %%
cum_pr_models = []
for model in models:
    each_pred = (
        df_each_pred[model.key].sort_index(kind="stable").sort_values(kind="stable")
    )
    each_true = df_preds[Key.each_true].loc[each_pred.index]
    true_pos, false_neg, false_pos, _true_neg = classify_stable(
        each_true, each_pred, stability_threshold=STABILITY_THRESHOLD
    )
    n_true_pos_cum = true_pos.cumsum()  # all pd.Series, cumsum stays a Series
    precision_cum = n_true_pos_cum / (n_true_pos_cum + false_pos.cumsum())
    recall_cum = n_true_pos_cum / (n_true_pos_cum + false_neg.cumsum()).iloc[-1]
    # number of materials the model predicts stable = where its curve ends
    n_pred_stable = int((each_pred <= STABILITY_THRESHOLD).sum())
    if n_pred_stable < 2:  # can't happen for real models (thousands stable)
        raise ValueError(f"{model.label} predicts {n_pred_stable} stable materials")
    # log2-spaced sampling for higher density at the start of the discovery campaign
    # where metrics fluctuate most. Rounded to ints since x counts screened materials
    # (also compresses better).
    log_xs = np.logspace(0, np.log2(n_pred_stable - 1), 100, base=2)
    xs = np.unique([*log_xs.round().astype(int), n_pred_stable])
    # xs are 1-based material counts, so the curves are sampled exactly by indexing
    precision, recall = (
        curve.to_numpy()[xs - 1] for curve in (precision_cum, recall_cum)
    )
    cum_pr_models.append(
        {
            **site_payloads.discovery_model_identity(model),
            "x": payload_numerics.round_list(xs),
            "precision": payload_numerics.round_list(precision),
            "recall": payload_numerics.round_list(recall),
            # [n materials predicted stable, precision there, recall there]
            "end": [
                n_pred_stable,
                round(float(precision_cum.iloc[n_pred_stable - 1]), 5),
                round(float(recall_cum.iloc[n_pred_stable - 1]), 5),
            ],
        }
    )
n_stable = int((df_preds[Key.each_true] <= STABILITY_THRESHOLD).sum())
provenance = site_payloads.build_discovery_payload_provenance(
    generator=__file__,
    test_subset=cli_args.test_subset.value,
    parameters={
        "coordinate_decimals": payload_numerics.COORD_DECIMALS,
        "curve_end_decimals": 5,
        "log_sample_count": 100,
        "stability_threshold": STABILITY_THRESHOLD,
    },
    packages=("scikit-learn",),
)
site_payloads.write_site_payload(
    "cumulative-precision-recall",
    {**provenance, "n_stable": n_stable, "models": cum_pr_models},
    target_models=target_models,
)
