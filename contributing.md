# How to submit new models to Matbench Discovery

## 🔨 &thinsp; Installation

In an activated Python 3.14+ virtual environment, clone [the repo](https://github.com/janosh/matbench-discovery) and install `matbench-discovery`:

```zsh
# uv venv --python 3.14 matbench && source matbench/bin/activate
git clone https://github.com/janosh/matbench-discovery --depth 1
uv pip install -e ./matbench-discovery
```

## 🐍 &thinsp; Python package

`matbench-discovery` is the benchmark's reference implementation: it fetches the datasets, provides the shared task runners and computes every leaderboard metric. To reproduce a model's discovery metrics:

```python
from matbench_discovery.data import load_df_wbm_with_preds
from matbench_discovery.enums import Model, TestSubset
from matbench_discovery.metrics import discovery

model = Model.mace_mp_0
df_wbm = load_df_wbm_with_preds(models=[model])  # cached in ~/.cache/matbench-discovery
df_ref, preds = discovery.prepare_model_predictions(df_wbm, df_wbm[model.key])
metrics = discovery.calc_discovery_metrics(
    df_ref, preds, uniq_proto_prevalence=discovery.wbm_uniq_proto_prevalence()
)
print(metrics[TestSubset.full_test_set])  # {'F1': 0.668, 'DAF': 3.411, ...}
```

- `enums` holds the `Model` and `DataFiles` registries and column names; `data` loads them into dataframes.
- `metrics.{discovery,geo_opt,phonons,md,diatomics}` compute each task's leaderboard numbers.
- `discovery`, `phonons`, `md` and `diatomics` run the tasks, `calculators` builds each model's ASE calculator.

Set `MBD_CACHE_DIR` to move the download cache. Submitting a model only needs a registered calculator; the shared runners call these modules for you.

## ✨ &thinsp; How to submit a new model

To add a model to the leaderboard, open a model-submission pull request to the [`main` branch][repo] as described in [Step 4](#step-4-open-a-pr-to-the-matbench-discovery-repo). The PR must include 3 items:

1. Your model's predictions, shared through cloud storage (we recommend [Figshare](https://figshare.com)) with stable direct-download links in your model YAML. Each artifact lives directly under `models/<family>/<model_key>/` and follows the canonical filename grammar:

   - geometry optimization: `<yyyy-mm-dd>-geo-opt.jsonl.gz`: final relaxed structures with `energy`, `converged`, `n_steps`, and WBM material IDs in [JSON Lines format](https://jsonlines.org). Optional analysis files use `<yyyy-mm-dd>-geo-opt-symprec=<symprec>-moyo=<version>.csv.gz`.
   - discovery: `<yyyy-mm-dd>-discovery.csv.gz`: compressed CSV with `material_id` and final `e_form_per_atom` columns.
   - phonons: `<yyyy-mm-dd>-phonons-kappa-103.json.gz`: predictions for exactly the 103 PhononDB material IDs, using canonical fields `material_id`, `init_spg_num`, `final_spg_num`, `has_imag_ph_modes`, and `ph_freqs`. Legacy spellings such as `mp_id`, `spg_num`, and `frequencies` are rejected on load, not converted. The shared runner also writes `-phonons.json.gz` (YAML key `phonon_file`): unrounded compact FC2 (primitive-atom rows, which phonopy expands losslessly) with cell bases and masses, weighted mesh spectra, seekpath bands with eigenvectors and group velocities, tetrahedron DOS, and thermal properties. Restore schema v3 records with `matbench_discovery.phonons.harmonic.phonopy_from_harmonic_data(record)` to evaluate new metrics without MLIP force calls. Each harmonic analysis reports its own `errors`, which also appear as `phonon_errors` in predictions and never invalidate successful conductivity. Resume skips recorded failures unless `--retry-failures` is passed. The site displays modes for successful band paths. The runner also writes the raw FC2/FC3 finite-displacement force sets to `-forces.h5` (YAML key `force_file`, ~42 MB): per material the relaxed unit cell, supercell and primitive matrices, phono3py displacement datasets and float32 forces. Refit force constants from them without MLIP calls via `ph3 = matbench_discovery.phonons.force_sets.load_phono3py(path, material_id)`, then `ph3.produce_fc2()` / `ph3.produce_fc3()`. Set `save_forces: false` in the kappa hyperparams to skip it. Run provenance goes in `-run-info.json`.
   - molecular dynamics: `<yyyy-mm-dd>-md-metrics.csv.gz`.
   - diatomics: `<yyyy-mm-dd>-diatomics.json.gz`.

   `matbench_discovery.data.parse_artifact_filename` validates paths. Record each artifact as a nested object:

   ```yaml
   pred_file:
     name: models/<family>/<model_key>/<yyyy-mm-dd>-discovery.csv.gz
     url: https://figshare.com/files/<id>
     size: 1234567  # optional
     md5: <32-char hex>  # optional; required together with size
   ```

   The same shape is used for `analysis_file`, `force_file`, `phonon_file`, and `run_info_file`.

   Optionally, also share full relaxation trajectories (per-step energies, forces and stresses): they help diagnose relaxations that failed or went haywire.

2. Reproducible inference code. If your model exposes an ASE calculator, register its constructor in [`matbench_discovery/calculators.py`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/calculators.py) and declare its isolated `uv` dependencies in YAML `environment`. The shared runners run on Python 3.14 with `matbench-discovery`'s own `ase`, `numpy`, `pymatgen`, `phonopy`, etc., so they install only your model-specific packages from `environment.dependencies` (e.g. your package, `torch`, PyG wheels) and treat `python_version` and pins of packages `matbench-discovery` already depends on as submission provenance. Your calculator stack must therefore resolve on Python 3.14 alongside those versions (check with `--print-cmd ... --dry-run`). The shared runners [`models/run_discovery.py`](https://github.com/janosh/matbench-discovery/blob/main/models/run_discovery.py), [`models/run_kappa.py`](https://github.com/janosh/matbench-discovery/blob/main/models/run_kappa.py), [`models/run_md.py`](https://github.com/janosh/matbench-discovery/blob/main/models/run_md.py), and [`models/run_diatomics.py`](https://github.com/janosh/matbench-discovery/blob/main/models/run_diatomics.py) are the only entry points for calculator-backed models: don't add per-model forks or join scripts. Calculator integration belongs in the same model PR, where CI tests it.

   Models without an ASE calculator may need a task-specific `test_<model_key>_<task>.py` or an archived direct-prediction submission; discuss this before opening the PR. If the model was trained specifically for this benchmark, include `train_<model_key>.py` or a family-level `train_<family>.py`.

   Custom `test_<model_key>_<task>.py` scripts must declare their dependencies as [PEP 723 inline metadata](https://docs.astral.sh/uv/guides/scripts/#declaring-script-dependencies) so `uv run test_<model_key>_<task>.py` reproduces them, and should download and cache their checkpoint on first run (e.g. under `~/.cache/<model_key>/`).

3. `models/<family>/<model_key>.yml`: records the model's identity, release, provenance, environment, training data and artifacts, validated by [`tests/model-schema.yml`](https://github.com/janosh/matbench-discovery/blob/main/tests/model-schema.yml). Copy a recent model YAML (e.g. [`models/mace/mace-mp-0.yml`](https://github.com/janosh/matbench-discovery/blob/main/models/mace/mace-mp-0.yml)) and adapt it. Fields that often go wrong:

   - `lifecycle: pending`: ingestion sets it `active`.
   - `model_key`: lowercase kebab-case, also the URL slug; the parent folder `models/<family>/` is lowercase snake_case.
   - `checkpoint_url`: a direct download link, while `license.checkpoint_url` points to the checkpoint's license.
   - `environment.dependencies`: your model-specific packages (see item 2).
   - `training_sets`: keys from [`datasets.yml`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/datasets.yml) in registry order; `openness` ends in `OD` exactly when they're all public.
   - `hyperparams.evaluation.kappa`: the phonon protocol your κ run used.
   - Metrics (scores, `cost`) are written by the shared runners' `--write-yaml`, not by hand. Put free-form context under `notes`; the schema rejects unknown keys.

   Set `test_set_informed` to every task (`discovery`, `geo_opt`, `phonons`, `diatomics`, `md`) whose test materials or results influenced the submitted model, directly or through earlier checkpoints. This includes test materials in the training or validation data, architecture or hyperparameter choices made from test-set ablations (even on a subsample), design changes prompted by test-set errors, checkpoint selection by benchmark score, and fine-tuning judged on the test task. Explain each case in one sentence under `notes.disclosure`, citing its source. Standard training sets (MPtrj, OMat24, sAlex, ...) and choices validated only on non-test data don't count. Flagged models are marked † on the leaderboards, not excluded.

See the subdirectories of [`models/`](https://github.com/janosh/matbench-discovery/tree/main/models) for example submissions. Step-by-step instructions follow.

### Step 1: Clone the repo

```sh
git clone https://github.com/janosh/matbench-discovery --depth 1
cd matbench-discovery
git checkout -b <model_key>
```

Tip: `--depth 1` clones only the latest commit, not the full `git history`, which is faster for repos with large data files that changed over time.

### Step 2: Commit model metadata and task-specific code to the repo

Create the model family folder

```sh
mkdir -p models/<family>
```

and place the above files there:

```txt
matbench-discovery-root
└── models
    └── <family>
        ├── readme.md  # optional
        ├── <model_key>.yml
        ├── <model_key>/  # prediction artifacts
        ├── test_<model_key>_<task>.py  # only without a shared runner
        └── train_<family>.py  # optional
```

You may include other supporting files such as metadata and model features (below 10MB total to keep `git clone` fast) if they are needed to run the model or reproduce your results. Upload larger files to [Figshare](https://figshare.com) or similar and link them in your PR description.

Models exposing an ASE calculator need no per-model scripts for discovery, phonons, molecular dynamics, or diatomics. Register the calculator once in [`matbench_discovery/calculators.py`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/calculators.py), declare its isolated dependencies in `environment`, put the verified phonon protocol under `hyperparams.evaluation.kappa`, smoke-test the exact isolated command, and run the task-specific shared runner. Model-specific phonon batching or relaxation belongs in a typed adapter under `matbench_discovery/phonons/adapters`, not a forked executable.

```sh
# WBM discovery: relax/resume shards, then strictly merge and write YAML metrics
uv run models/run_discovery.py --print-cmd --model <model_key> --dry-run
eval "$(uv run models/run_discovery.py --print-cmd --model <model_key>)"
eval "$(uv run models/run_discovery.py --print-cmd --model <model_key> --merge-shards --write-yaml)"

# PhononDB thermal conductivity: resumable per-material records + strict merge
uv run models/run_kappa.py --print-cmd --model <model_key> --dry-run
eval "$(uv run models/run_kappa.py --print-cmd --model <model_key>)"
eval "$(uv run models/run_kappa.py --print-cmd --model <model_key> --merge-shards --write-yaml)"

# 20 ps NVT molecular dynamics. Writes observable metrics only: energy/force RMSEs need
# the private labeled DynaMat references, so maintainers add them after submission
uv run models/run_md.py --print-cmd --model <model_key> --dry-run
eval "$(uv run models/run_md.py --print-cmd --model <model_key> --write-yaml)"

# homonuclear diatomic curves
uv run models/run_diatomics.py --print-cmd --model <model_key> --dry-run
eval "$(uv run models/run_diatomics.py --print-cmd --model <model_key> --write-yaml)"
```

For a full contiguous Slurm discovery or kappa array, the runner infers shard selection from `SLURM_ARRAY_TASK_COUNT`, `SLURM_ARRAY_TASK_ID`, `SLURM_ARRAY_TASK_MIN`, and `SLURM_ARRAY_TASK_MAX`. Reruns of a shard subset (contiguous or sparse) must pass the original `--n-shards`; zero-based task IDs are then reused as the original shard indices. Kappa shards are balanced deterministically by atom count and resume from atomic per-material records. Only a strict, complete `--merge-shards --write-yaml` step updates model metadata, and official YAML writes reject protocol overrides and noncanonical dataset content.

The MD runner's `--write-yaml` records model-level metrics under `metrics.md` and writes the per-system predictions to `<yyyy-mm-dd>-md-metrics.csv.gz`. Public runs compute only observable metrics; energy/force RMSEs are maintainer-computed private-label diagnostics, not required from external submissions. Upload generated artifacts to Figshare (or similar) and set their download URLs in the corresponding YAML `pred_file.url` fields ([Step 3](#step-3-upload-results-files-to-figshare-or-similar) has the upload conventions).

For parallel MD runs, aggregate one selected run directory with `uv run scripts/evals/md.py --models <model_key> --md-run-dir <run_directory>`. Missing, duplicate, or unexpected systems abort the update. Without `--md-run-dir`, the evaluator only recomputes the YAML's declared prediction and preserves its download URL and checksums.

#### Inference cost provenance

Each task section (`metrics.discovery`, `metrics.diatomics`, `metrics.md`, `metrics.phonons.kappa_103` and its `harmonic` rerun) may hold one `cost` mapping for the run that produced its artifact. The shared runners write it on `--write-yaml`; don't edit it by hand, since recomputes re-derive it from the artifact.

```yaml
cost: {source: runner, hardware: NVIDIA H200, device: cuda, dtype: float64, acceleration: [cuequivariance], n_shards: 8, n_processes: 9, run_time_sec: 540.47, load_time_sec: 96.0, max_rss_gb: 4.632, max_gpu_mem_gb: 2.729}
```

`source` is `runner` (recorded in the artifact), `salvaged` (our earlier cluster runs) or `author_reported` (your own hardware; must match the artifact if it records a cost). `hardware` uses `torch.cuda.get_device_name` spelling or `CPU (<arch>)`. `run_time_sec` is steady-state compute summed over units and `load_time_sec` model load/compile summed over processes; memory fields are peaks.

The `Model` enum is built at import from every model YAML's `model_key`, so a new YAML is all a submission needs. Submit with `lifecycle: pending`: CI validates the model without requiring site payloads, and ingestion sets it `active` when it adds them. Models with `lifecycle: aborted` are omitted; `Model.active()` selects those with `lifecycle: active`.

> **Warning:** don't include a `filter_bad_preds.py` script or equivalent. That filtering stage was a historical flaw in the evaluation; OOM outlier predictions are now handled internally and consistently.

### Step 3: Upload results files to Figshare (or similar)

Upload the canonical prediction artifacts for each submitted task to [Figshare](https://figshare.com) (or any cloud storage with stable direct-download links) and record their URLs in the corresponding `pred_file.url`, `analysis_file.url`, `force_file.url`, `phonon_file.url`, or `run_info_file.url` keys. Automated ingestion downloads these URLs, so they must resolve without authentication. During ingestion we archive copies to the project's Figshare articles and update those URLs (optionally adding `size`/`md5`).

### Step 4: Open a PR to the [Matbench Discovery repo][repo]

Commit and push your files on a branch called `<model_key>`:

```sh
git add models/<family> matbench_discovery/calculators.py  # prediction artifacts are gitignored
git commit -m 'add <model_key> to Matbench Discovery leaderboard'
git push -u origin <model_key>
```

Then replace `YOUR_GITHUB_USER` and `MODEL_KEY` in this branch-specific URL, whose explicit base and head branches make GitHub load the model checklist:

```text
https://github.com/janosh/matbench-discovery/compare/main...YOUR_GITHUB_USER:MODEL_KEY?expand=1&template=new_model.md
```

Or use the GitHub CLI from the repository checkout:

```sh
gh pr create --repo janosh/matbench-discovery --base main \
  --head YOUR_GITHUB_USER:MODEL_KEY --draft \
  --template .github/PULL_REQUEST_TEMPLATE/new_model.md
```

Done! Once tests pass, a maintainer reviews and ingests your model (see below), and after merge it appears on the leaderboard and in all site figures! 🎉

### Step 5: Validate your submission

Before marking your draft PR ready for review, validate your submission with the ingestion script (via [`uv`](https://docs.astral.sh/uv), no extra install needed; `scripts/ingest_model.py --help` lists all flags).

#### Running the validation

```sh
uv run --with-editable . scripts/ingest_model.py <model_key>
# e.g. mace-mpa-0 or mace_mpa_0 (dashes and underscores both work)
```

It will:

1. **Check PR requirements**: model metadata, prediction URLs, shared-runner registration, and any task-specific scripts
2. **Run evaluation scripts**: discovery, kappa (phonon), geo-opt analysis, and diatomic metrics for your model
3. **Generate figures**: the energy and kappa parity assets
4. **Activate and refresh payloads**: if every check passes, set `lifecycle: active` and splice the model into the committed site payloads (incl. per-element errors)

## 🤖 &thinsp; Ingestion (what happens after your PR is opened)

After review, a maintainer runs `scripts/ingest_model.py <model_key> --archive` and pushes the result onto your PR as one commit: evals rerun, your prediction files are archived to the project's Figshare articles (rewriting your YAML's URLs), parity assets and site payloads are regenerated and the model is set `active`. Merging the PR puts your model on the leaderboard. Maintainer details: `scripts/ingest_model.py --help`.

## 😵‍💫 &thinsp; Troubleshooting

Having problems? [Open an issue on GitHub](https://github.com/janosh/matbench-discovery/issues). We're happy to help! 😊

[repo]: https://github.com/janosh/matbench-discovery
