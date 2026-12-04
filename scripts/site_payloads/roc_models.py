"""Generate receiver-operating-characteristic curve payloads for each model."""

# %%
import sklearn.metrics as sk_metrics

from matbench_discovery import STABILITY_THRESHOLD, payload_numerics, site_payloads
from matbench_discovery.cli import (
    is_full_roster_run,
    parse_cli_args,
    selected_discovery_models,
)
from matbench_discovery.enums import Key
from matbench_discovery.metrics.element_errors import load_hull_dist_preds

cli_args = parse_cli_args()
# check --models/--full-roster before loading, not at the write
target_models = None if is_full_roster_run(cli_args) else cli_args.models

models = selected_discovery_models(cli_args)
df_preds, df_each_pred = load_hull_dist_preds(models, cli_args.test_subset)


# %% Convert E_(hull dist) continuous targets to binary classification labels
binary_targets = (df_preds[Key.each_true] > STABILITY_THRESHOLD).astype(int)


# %%
roc_models: list[dict[str, object]] = []
for model in models:
    model_scores = df_each_pred[model.key].dropna()
    targets = binary_targets.loc[model_scores.index]
    fpr, tpr, _thresholds = sk_metrics.roc_curve(targets, model_scores)
    auc = sk_metrics.roc_auc_score(targets, model_scores)
    # ROC staircases at full resolution are ~4x over-resolved for a 480px panel
    fpr, tpr = payload_numerics.lttb(fpr, tpr, 200)
    model_data: dict[str, object] = {
        **site_payloads.discovery_model_identity(model),
        "auc": round(float(auc), 2),
        "fpr": payload_numerics.round_list(fpr),
        "tpr": payload_numerics.round_list(tpr),
    }
    roc_models.append(model_data)
provenance = site_payloads.build_discovery_payload_provenance(
    generator=__file__,
    test_subset=cli_args.test_subset.value,
    parameters={
        "auc_decimals": 2,
        "coordinate_decimals": payload_numerics.COORD_DECIMALS,
        "lttb_points": 200,
        "stability_threshold": STABILITY_THRESHOLD,
    },
    packages=("scikit-learn",),
)
site_payloads.write_site_payload(
    "roc-models", {**provenance, "models": roc_models}, target_models=target_models
)
