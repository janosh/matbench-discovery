"""Generate per-model hull-distance error box statistics for the site."""

# %%
from matbench_discovery import payload_numerics, site_payloads
from matbench_discovery.cli import (
    is_full_roster_run,
    parse_cli_args,
    selected_discovery_models,
)
from matbench_discovery.metrics.element_errors import load_prediction_errors

cli_args = parse_cli_args()
# check --models/--full-roster before loading, not at the write
target_models = None if is_full_roster_run(cli_args) else cli_args.models

models = selected_discovery_models(cli_args)
_df_preds, df_each_err = load_prediction_errors(models, cli_args.test_subset)


# %%
box_models: list[dict[str, object]] = [
    {
        **site_payloads.discovery_model_identity(model),
        "quantiles": payload_numerics.round_list(
            df_each_err[model.key].quantile((0.05, 0.25, 0.5, 0.75, 0.95))
        ),
    }
    for model in models
]


# %%
provenance = site_payloads.build_discovery_payload_provenance(
    generator=__file__,
    test_subset=cli_args.test_subset.value,
    parameters={
        "coordinate_decimals": payload_numerics.COORD_DECIMALS,
        "quantiles": [0.05, 0.25, 0.5, 0.75, 0.95],
    },
)
site_payloads.write_site_payload(
    "box-hull-dist-errors",
    {**provenance, "models": box_models},
    target_models=target_models,
)
