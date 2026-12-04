"""Generate rolling MAE and hull-distance density payloads for all models."""

# %%
import numpy as np

from matbench_discovery import payload_numerics, site_payloads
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

window = 0.04
rolling_x = np.arange(-0.2, 0.2, 0.005)
rolling_models: list[dict[str, object]] = []
for model in models:
    each_pred = df_each_pred[model.key].dropna()
    each_true = df_preds[Key.each_true].loc[each_pred.index]
    abs_error = (each_pred - each_true).abs()
    rolling_mae = [
        abs_error[
            (each_true <= bin_center + window / 2)
            & (each_true > bin_center - window / 2)
        ].mean()
        for bin_center in rolling_x
    ]
    rolling_models.append(
        {
            **site_payloads.discovery_model_identity(model),
            "y": payload_numerics.round_list(rolling_mae),
        }
    )

# add negligible noise to prevent strange binning artifacts in the marginal plot
small_noise = np.random.default_rng(seed=0).random(len(df_preds)) * 1e-12
counts, bins = np.histogram(
    df_preds[Key.each_true] + small_noise,
    bins=200,  # finer than the clf histograms' 64 bins over +/-0.45 eV/atom
    range=(-0.7, 0.7),
)
# rolling count of test-set structures per hull-dist bin (drawn on y2)
density = {
    "x": payload_numerics.round_list((bins[:-1] + bins[1:]) / 2),
    "y": counts.tolist(),
}
provenance = site_payloads.build_discovery_payload_provenance(
    generator=__file__,
    test_subset=cli_args.test_subset.value,
    parameters={
        "coordinate_decimals": payload_numerics.COORD_DECIMALS,
        "density_bins": 200,
        "density_range": [-0.7, 0.7],
        "noise_magnitude": 1e-12,
        "noise_seed": 0,
        "rolling_start": -0.2,
        "rolling_step": 0.005,
        "rolling_stop": 0.2,
        "rolling_window": window,
    },
)
site_payloads.write_site_payload(
    "rolling-mae-vs-hull-dist",
    {
        **provenance,
        "x": payload_numerics.round_list(rolling_x),
        "models": rolling_models,
        "density": density,
    },
    target_models=target_models,
)
