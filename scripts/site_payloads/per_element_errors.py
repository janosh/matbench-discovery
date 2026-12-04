"""Generate per-element discovery-error payloads."""

# %%
import json

import pandas as pd

from matbench_discovery import payload_numerics, site_payloads
from matbench_discovery.cli import (
    is_full_roster_run,
    parse_cli_args,
    selected_discovery_models,
)
from matbench_discovery.enums import Key
from matbench_discovery.metrics import element_errors

cli_args = parse_cli_args()
# check --models/--full-roster before loading, not at the write
target_models = None if is_full_roster_run(cli_args) else cli_args.models

models_to_plot = selected_discovery_models(cli_args)

df_predictions, df_each_err = element_errors.load_prediction_errors(
    models_to_plot, subset=cli_args.test_subset
)
df_comp = element_errors.atomic_fractions(df_predictions[Key.formula])
df_elem_err = element_errors.element_benchmark_stats(
    df_comp, df_predictions[Key.each_true]
)
prediction_error_source = {"prediction_error_loader": element_errors.__file__}
model_identities = {
    model.key: site_payloads.discovery_model_identity(model) for model in models_to_plot
}


# %%
# Mean model error for structures containing each element against MP prevalence.
element_prevalence_errors = {
    model.key: element_errors.mean_abs_error_by_element(
        df_comp.notna(), df_each_err[model.key]
    ).reindex(df_elem_err.index)
    for model in models_to_plot
}

site_payloads.write_site_payload(
    "element-prevalence-vs-error",
    {
        "elements": [str(symbol) for symbol in df_elem_err.index],
        "occurrences": payload_numerics.round_list(
            df_elem_err[element_errors.TRAIN_COUNT_COL]
        ),
        "models": [
            model_identities[model.key]
            | {"y": payload_numerics.round_list(element_prevalence_errors[model.key])}
            for model in models_to_plot
        ],
        **site_payloads.build_discovery_payload_provenance(
            generator=__file__,
            test_subset=cli_args.test_subset.value,
            benchmark_inputs={"mp_element_occurrences": element_errors.MP_COUNTS_PATH},
            source_files=prediction_error_source
            | {"payload_numerics": payload_numerics.__file__},
            parameters={
                "analysis": "element_prevalence",
                "coordinate_decimals": payload_numerics.COORD_DECIMALS,
            },
            packages=("pymatgen",),
            hull_dist=False,
        ),
    },
    target_models=target_models,
)


# %%
# Per-element MAE weighting each structure by the element's atomic fraction.
model_element_errors = pd.DataFrame(
    {
        model.key: element_errors.mean_abs_error_by_element(
            df_comp, df_each_err[model.key]
        )
        for model in models_to_plot
    }
)
df_elem_err = pd.concat([df_elem_err, model_element_errors], axis="columns")


# %%
expected_cols = {
    element_errors.TRAIN_COUNT_COL,
    element_errors.TEST_SET_STD_COL,
    *model_identities,
}
if missing_cols := expected_cols - {*df_elem_err}:
    raise ValueError(f"{missing_cols=} not in {df_elem_err.columns=}")
if any(df_elem_err.isna().sum() > 35):
    raise ValueError("Too many NaNs in df_elem_err")

elem_err_models = [
    {
        **model_identities[model.key],
        "values": json.loads(df_elem_err[model.key].round(4).to_json()),
    }
    for model in models_to_plot
]
site_payloads.write_site_payload(
    "per-element-each-errors",
    {
        **site_payloads.build_discovery_payload_provenance(
            generator=__file__,
            test_subset=cli_args.test_subset.value,
            benchmark_inputs={"mp_element_occurrences": element_errors.MP_COUNTS_PATH},
            source_files=prediction_error_source,
            parameters={"output_decimals": 4},
            packages=("pymatgen",),
            hull_dist=False,
        ),
        "mp_occurrences": json.loads(
            df_elem_err[element_errors.TRAIN_COUNT_COL].to_json()
        ),
        "test_set_standard_deviation": json.loads(
            df_elem_err[element_errors.TEST_SET_STD_COL].to_json()
        ),
        "models": elem_err_models,
    },
    target_models=target_models,
)
