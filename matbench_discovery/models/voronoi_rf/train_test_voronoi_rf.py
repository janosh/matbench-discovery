"""Train and test a Voronoi RandomForestRegressor model."""

# %%
import os
from glob import glob
from importlib.metadata import version

import joblib
import pandas as pd
import wandb
from featurizer import featurizer  # sibling module (script dir is on sys.path)
from sklearn.ensemble import RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.metrics import r2_score
from sklearn.pipeline import Pipeline

from matbench_discovery import artifact_path, today
from matbench_discovery.enums import DataFiles, Key, Task
from matbench_discovery.wbm import load_df_wbm

__author__ = "Janosh Riebesell"
__date__ = "2022-11-26"


# %%
data_dir = artifact_path("models/voronoi_rf")  # featurizer outputs + runs
task_type = Task.IS2RE
print(f"{task_type=}")

out_dir = f"{data_dir}/{today}-train-test"
os.makedirs(out_dir, exist_ok=True)
out_path = f"{out_dir}/e-form-preds-{task_type}.csv.gz"
model_path = f"{out_dir}/voronoi-rf-model.joblib"
if os.path.isfile(out_path):
    raise SystemExit(f"{out_path=} already exists, exiting early")

job_name = "train-test-voronoi-rf"

# trained with: sbatch --account matgen --time 6:0:0
#   --wrap 'python train_test_voronoi_rf.py'


# %%
train_path = f"{data_dir}/2022-11-25-features-mp/voronoi-features-mp-*.csv.bz2"
if not (train_files := glob(train_path)):
    raise FileNotFoundError(f"No files matching glob {train_path=}")
df_train = pd.concat(map(pd.read_csv, train_files)).set_index(Key.mat_id)
print(f"{df_train.shape=}")

df_mp = pd.read_csv(DataFiles.mp_energies.path, na_filter=False).set_index(Key.mat_id)
df_wbm = load_df_wbm()

test_path = f"{data_dir}/2022-11-18-features-wbm-{task_type}.csv.bz2"
df_test = pd.read_csv(test_path).set_index(Key.mat_id)
print(f"{df_test.shape=}")


for df, df_targets, e_form_col in (
    (df_train, df_mp, Key.formation_energy_per_atom),
    (df_test, df_wbm, Key.e_form_dft),
):
    df[Key.form_energy] = df_targets[e_form_col]
    n_nans = df_targets[e_form_col].isna().sum()
    if n_nans != 0:
        raise ValueError(f"{e_form_col=} has {n_nans} NaNs")

model_name = "Voronoi RandomForestRegressor"
n_estimators = 150
random_forest = RandomForestRegressor(n_estimators=n_estimators, n_jobs=-1, verbose=1)


run_params = dict(
    train_path=train_path,
    test_path=test_path,
    mp_energies_path=DataFiles.mp_energies.path,
    versions={dep: version(dep) for dep in ("scikit-learn", "matminer", "numpy")},
    model_name=model_name,
    train_target_col=Key.form_energy,
    test_target_col=Key.e_form_dft,
    df_train=dict(shape=str(df_train.shape)),
    df_test=dict(shape=str(df_test.shape)),
    n_estimators=n_estimators,
)

wandb.init(project="matbench-discovery", name=job_name, config=run_params)
if wandb.run is None:
    raise RuntimeError("wandb.run is None")


# %%
feature_names = featurizer.feature_labels()
n_nans = df_train[feature_names].isna().any(axis=1).sum()

print(f"train set NaNs: {n_nans:,} / {len(df_train):,} = {n_nans / len(df_train):.2%}")

df_train = df_train.dropna(subset=[*feature_names, Key.form_energy])


# %% SimpleImputer for the failed structures
model = Pipeline([("imputer", SimpleImputer()), ("model", random_forest)])


# %% model needs to be fit to create random_forest.estimators_
model.fit(df_train[feature_names], df_train[Key.form_energy])

# counting only the threshold values for node splitting, see https://stackoverflow.com/a/75995417
n_trainable_params = sum(tree.tree_.node_count for tree in random_forest.estimators_)
print(f"{n_trainable_params=:,}")
run_params["n_trainable_params"] = n_trainable_params

print(f"Saving model to {model_path}")
joblib.dump(model, model_path)
model_desc = f"Voronoi RandomForestRegressor model trained for {task_type} task"
artifact = wandb.Artifact(
    name=f"voronoi_rf_model_{task_type}", type="model", description=model_desc
)
artifact.add_file(model_path)
wandb.run.log_artifact(artifact)


# %%
n_nans = df_test[feature_names].isna().any(axis=1).sum()
print(f"test set NaNs: {n_nans:,} / {len(df_test):,} = {n_nans / len(df_test):.2%}")

df_test = df_test.dropna(subset=feature_names)

pred_col = "e_form_per_atom_voronoi_rf"
df_test[pred_col] = model.predict(df_test[feature_names])
# saving preds first to df_test, then df_wbm avoids length mismatch errors between
# output array and df_wbm
df_wbm[pred_col] = df_test[pred_col]

df_wbm[pred_col].round(4).to_csv(out_path)

table = wandb.Table(
    dataframe=df_wbm[[Key.formula, Key.e_form_dft, pred_col]].reset_index()
)

n_nans = df_wbm[pred_col].isna().sum()
print(f"NaNs in predictions: {n_nans:,} / {len(df_wbm):,} = {n_nans / len(df_wbm):.2%}")

MAE = (df_wbm[Key.e_form_dft] - df_wbm[pred_col]).abs().mean()
R2 = r2_score(*df_wbm[[Key.e_form_dft, pred_col]].dropna().to_numpy().T)
title = f"{model_name} {task_type} {MAE=:.3} {R2=:.3}"
print(title)

scatter_plot = wandb.plot_table(
    vega_spec_name="janosh/scatter-parity",
    data_table=table,
    fields={"x": Key.e_form_dft, "y": pred_col},
    string_fields={
        "title": title,
        "x_label": "DFT formation energy (eV/atom)",
        "y_label": "Predicted formation energy (eV/atom)",
    },
)
wandb.log({"true_pred_scatter": scatter_plot})
