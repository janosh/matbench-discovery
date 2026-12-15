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
from matbench_discovery.wbm import load_wbm_preds
from matbench_discovery.enums import Model, TestSubset
from matbench_discovery.metrics import discovery

model = Model.mace_mp_0
df_wbm = load_wbm_preds(models=[model])  # cached in ~/.cache/matbench-discovery
metrics = discovery.calc_discovery_metrics(df_wbm, df_wbm[model.key])
print(metrics[TestSubset.full_test_set])  # {'F1': 0.665, 'DAF': 3.469, ...}
```

- `enums` holds the `Model` and `DataFiles` registries and column names; `wbm` loads the WBM summary and model predictions into dataframes, `model_yaml` reads and updates model YAMLs, and `datasets` reads the training-set files.
- `metrics.{discovery,geo_opt,phonons,md,diatomics}` compute each task's leaderboard numbers.
- `discovery`, `phonons`, `md` and `diatomics` run the tasks, `calculators` builds each model's ASE calculator.

Set `MBD_CACHE_DIR` to move the cache of downloads and runner outputs. Submitting a model only needs a registered calculator; the shared runners call these modules for you.

## ✨ &thinsp; How to submit a new model

To add a model to the leaderboard, open a model-submission pull request to the [`main` branch][repo] as described in [Step 5](#step-5-open-a-pr-to-the-matbench-discovery-repo). The PR must include 3 items:

1. Your model's predictions, shared through cloud storage (we recommend [Figshare](https://figshare.com)) with stable direct-download links in your model YAML. Each artifact lives under `$MBD_CACHE_DIR/models/<family>/<model_key>/` (the shared runner puts harmonic-only reruns in a `harmonic/` subdirectory) and follows the canonical filename grammar:

   - geometry optimization: `<yyyy-mm-dd>-geo-opt.jsonl.gz`: final relaxed structures with `energy`, `converged`, `n_steps`, and WBM material IDs in [JSON Lines format](https://jsonlines.org). `converged` means the optimizer reached its force threshold, so it's `null` for custom relaxations. Optional analysis files use `<yyyy-mm-dd>-geo-opt-symprec=<symprec>-moyo=<version>.csv.gz`.
   - discovery: `<yyyy-mm-dd>-discovery.csv.gz`: compressed CSV with `material_id` and final `e_form_per_atom` columns.
   - phonons: `<yyyy-mm-dd>-phonons-kappa-103.json.gz`: predictions for exactly the 103 PhononDB material IDs, using canonical fields `material_id`, `init_spg_num`, `final_spg_num`, `has_imag_ph_modes`, and `ph_freqs`. Conductivities go in `kappa_tot_rta` (3x3 or Voigt tensor in W/mK at 300 K only, null if the calculation failed). Each one also needs `mode_weights` and `mode_kappa_tot_rta` (or its directional average `mode_kappa_tot_avg`) on the reference's irreducible q-points. Their sum over modes divided by the sum of `mode_weights` must equal the total. Scoring raises otherwise. Legacy spellings such as `mp_id`, `spg_num`, and `frequencies` are rejected on load, not converted. The shared runner also writes `-phonons.json.gz` (YAML key `phonon_file`, required for every phonon submission and must be schema v4, which the shared phonons runner writes): unrounded compact FC2 (primitive-atom rows, which phonopy expands losslessly) with cell bases and masses, weighted mesh spectra, seekpath bands with eigenvectors at segment endpoints, tetrahedron DOS, thermal properties, and the unit of every numeric field in `units`. Restore schema v4 records with `matbench_discovery.phonons.harmonic.phonopy_from_harmonic_data(record)` to evaluate new metrics without MLIP force calls. Each harmonic analysis reports its own `errors`, which also appear as `phonon_errors` in predictions and never invalidate successful conductivity. Resume skips recorded failures unless `--retry-failures` is passed. The site displays modes for successful band paths. The runner also writes the raw FC2/FC3 finite-displacement force sets to `-forces.h5` (YAML key `force_file`, ~45 MB for a full run, ~2-3 MB for a harmonic-only FC2 run): per material the relaxed unit cell, supercell and primitive matrices, phono3py displacement datasets and float32 forces. Refit force constants from them without MLIP calls via `ph3 = matbench_discovery.phonons.force_sets.load_phono3py(path, material_id)`, then `ph3.produce_fc2()` / `ph3.produce_fc3()`. Set `save_forces: false` in the kappa hyperparams to skip it. Run provenance goes in `-run-info.json`.
   - molecular dynamics: `<yyyy-mm-dd>-md-metrics.csv.gz`.
   - diatomics: `<yyyy-mm-dd>-diatomics.json.gz`.

   Submit all five tasks. A task your model can't run needs an explicit `metrics.<task>: {status: not_available, reason: <why>}` (`not_applicable` for tasks that don't apply; energy-only models get this for the force tasks automatically). Only models with unreleased weights may submit fewer tasks, since nobody else can run the rest. Ingestion and CI enforce this same rule.

   `matbench_discovery.model_yaml.parse_artifact_filename` validates paths. Record each artifact as a nested object:

   ```yaml
   pred_file:
     name: models/<family>/<model_key>/<yyyy-mm-dd>-discovery.csv.gz
     url: https://figshare.com/files/<id>
     size: 1234567  # optional
     md5: <32-char hex>  # optional; required together with size
   ```

   The same shape is used for `analysis_file`, `force_file`, `phonon_file`, and `run_info_file`.

   Artifact `name`s resolve relative to the cache dir: the shared runners write their outputs to `$MBD_CACHE_DIR/models/<family>/<model_key>/` (default `~/.cache/matbench-discovery/models/...`). The runners live in the repo's `scripts/`, so run them from a clone. `--out-dir` overrides this, but `--write-yaml` requires outputs inside `$MBD_CACHE_DIR/models/`. Until you upload them (Step 3), these files are the only copy of your predictions, so don't point `MBD_CACHE_DIR` at purgeable scratch storage or clear the cache before uploading. Clones from before model files moved into the package keep old artifacts in a repo-root `models/` folder: move them once with `rsync -a --remove-source-files models/ "${MBD_CACHE_DIR:-$HOME/.cache/matbench-discovery}/models/"`.

   Optionally, also share full relaxation trajectories (per-step energies, forces and stresses): they help diagnose relaxations that failed or went haywire.

2. Reproducible inference code. If your model exposes an ASE calculator, register its constructor in [`matbench_discovery/calculators.py`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/calculators.py) and declare its isolated `uv` dependencies in YAML `environment`. The shared runners run on Python 3.14 with `matbench-discovery`'s own `ase`, `numpy`, `pymatgen`, `phonopy`, etc., so they install only your model-specific packages from `environment.dependencies` (e.g. your package, `torch`, PyG wheels) and treat `python_version` and pins of packages `matbench-discovery` already depends on as submission provenance. Your calculator stack must therefore resolve on Python 3.14 alongside those versions (`scripts/ingest_model.py` checks this). The shared runners [`scripts/run_discovery.py`](https://github.com/janosh/matbench-discovery/blob/main/scripts/run_discovery.py), [`scripts/run_phonons.py`](https://github.com/janosh/matbench-discovery/blob/main/scripts/run_phonons.py), [`scripts/run_md.py`](https://github.com/janosh/matbench-discovery/blob/main/scripts/run_md.py), and [`scripts/run_diatomics.py`](https://github.com/janosh/matbench-discovery/blob/main/scripts/run_diatomics.py) are the only entry points for calculator-backed models: don't add per-model forks or join scripts. Calculator integration belongs in the same model PR, where CI tests it.

   Models that relax structures with their own procedure instead of an ASE optimizer set `struct_optimizer: custom` (see item 3) and give their ASE calculator a `relax(atoms)` method. It updates positions and cell in place and returns the number of steps; the shared discovery runner then takes the energy from the same calculator. Discuss models without an ASE calculator before opening the PR. If the model was trained specifically for this benchmark, include `train_<model_key>.py` or a family-level `train_<family>.py`.

   Custom `test_<model_key>_<task>.py` scripts must declare their dependencies as [PEP 723 inline metadata](https://docs.astral.sh/uv/guides/scripts/#declaring-script-dependencies) so `uv run test_<model_key>_<task>.py` reproduces them, and should download and cache their checkpoint on first run (e.g. under `~/.cache/<model_key>/`).

3. `matbench_discovery/models/<family>/<model_key>.yml`: records the model's identity, release, provenance, environment, training data and artifacts, validated by [`tests/model-schema.yml`](https://github.com/janosh/matbench-discovery/blob/main/tests/model-schema.yml). Copy a recent model YAML (e.g. [`mace-mp-0.yml`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/models/mace/mace-mp-0.yml)) and adapt it. Fields that often go wrong:

   - `lifecycle: pending`: ingestion sets it `active`.
   - `model_key`: lowercase kebab-case, also the URL slug; the parent folder `<family>/` is lowercase snake_case.
   - `checkpoint_url`: a direct download link, while `license.checkpoint_url` points to the checkpoint's license.
   - `environment.dependencies`: your model-specific packages (see item 2).
   - `training_sets`: keys from [`datasets.yml`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/datasets.yml) in registry order. The site derives openness from these and `license`: source code and weights count as open unless `license.code`/`license.checkpoint` is `unreleased` (gated downloads anyone can request count as open), training data only when every training set has `access: public`.
   - `mp2020_corrected_targets: true`: only if your training energies already include MP2020 anion and +U corrections (as CHGNet's do). The discovery runner then scores your predicted energies as-is instead of correcting them again. Training on MPtrj alone doesn't decide this: most MPtrj models learn uncorrected energies.
   - `hyperparams.evaluation.geo_opt`: how your model relaxed the WBM structures, required for `test_task: IS2RE-SR`. Give the `struct_optimizer`, `max_force`, `max_steps` and `cell_filter` of your ASE relaxation, or only `struct_optimizer: custom` if the model has its own procedure, and describe it in `notes.evaluation`.
   - `hyperparams.evaluation.phonons`: the phonon protocol your κ run used.
   - `hyperparams.architecture` and `hyperparams.training`: settings shared by many models, under the keys listed in the schema. Values are compact: `radial_basis: 16 Bessel`, `channels: 128x0e+64x1o`, `optimizer: AdamW(weight_decay=0.001)`, `learning_rate_schedule: CosineWarmupLR(warmup_epochs=0.1, min_lr=1e-6)`, `loss: MAE energy, L2MAE force, MAE stress`, `gradient_clip: 10 norm`. `batch_size` is the global batch size, summed over devices. If your optimizer, schedule, loss, basis or envelope isn't in the schema's pattern yet, add its name there. Put settings without a shared key in `upstream_config` under the names your code uses.
   - Metrics (scores, `cost`) are written by the shared runners' `--write-yaml`, not by hand. Put free-form context under `notes`, which takes only the keys `description`, `training`, `evaluation`, `reproducibility` and `limitations`; the schema rejects unknown keys.

   Every submission must answer `test_set_informed`, with `test_set_informed: []` if nothing below applies. Set entries when test materials or results of any task (`discovery`, `geo_opt`, `phonons`, `diatomics`, `md`) influenced the submitted model, directly or through earlier checkpoints. This includes test materials in the training or validation data, architecture or hyperparameter choices made from test-set ablations (even on a subsample), design changes prompted by test-set errors, checkpoint selection by benchmark score, and fine-tuning judged on the test task. Standard training sets (MPtrj, OMat24, sAlex, ...) and choices validated only on non-test data don't count. Add one entry per piece of evidence: the `tasks` it covers, its `source` (`authors` if self-reported, `paper` or `code`), a one-sentence `reason`, a `url` where readers can check it and a short verbatim `quote` where possible. Papers need a `location` (section, table, figure or equation); author statements and code need a URL fixed in time (a PR comment, or a link pinned to a commit), since PR descriptions and branches change. Training on a dataset whose `test_overlap` in `datasets.yml` lists a task requires flagging that task. The model gets a † after its name on the leaderboards and the tooltips of its scores on the listed tasks say so, but it stays ranked; the model page lists the evidence. Models that never answered (submitted before the question was required) get a ? instead, and `[]` leaves the name unmarked.

   ```yaml
   test_set_informed:
     - tasks: [phonons]
       source: paper
       reason: The loss weighting was chosen by κ_SRME on the κ-103 materials.
       url: https://arxiv.org/abs/<id>
       location: Section 4.2, Table 3
       quote: We select the weighting with the lowest κ_SRME.
   ```

See the subdirectories of [`matbench_discovery/models/`](https://github.com/janosh/matbench-discovery/tree/main/matbench_discovery/models) for example submissions. Step-by-step instructions follow.

### Step 1: Create a branch

In the clone from the installation step above (`--depth 1` skips the history of large data files):

```sh
cd matbench-discovery
git checkout -b <model_key>
```

### Step 2: Commit model metadata and task-specific code to the repo

Create the model family folder (it ships inside the Python package so `pip install matbench-discovery` sees every model; prediction artifacts go to the cache dir, not the repo)

```sh
mkdir -p matbench_discovery/models/<family>
```

and place the above files there:

```txt
matbench-discovery-root
└── matbench_discovery
    └── models
        └── <family>
            ├── <model_key>.yml
            ├── readme.md  # optional
            ├── test_<model_key>_<task>.py  # only without a shared runner
            └── train_<family>.py  # optional

$MBD_CACHE_DIR  # default ~/.cache/matbench-discovery, not committed
└── models
    └── <family>
        └── <model_key>/  # prediction artifacts
```

You may include other supporting files such as metadata and model features (below 10MB total to keep `git clone` fast) if they are needed to run the model or reproduce your results. Upload larger files to [Figshare](https://figshare.com) or similar and link them in your PR description.

Calculator-backed models (item 2) then need only the shared runners: `--dry-run` smoke-tests the isolated environment before a full run. Model-specific phonon batching or relaxation belongs in a typed adapter under `matbench_discovery/phonons/adapters`, not a forked executable.

```sh
uv run scripts/run_<task>.py --model <model_key> --dry-run  # task: discovery, phonons, md or diatomics
uv run scripts/run_<task>.py --model <model_key>  # md and diatomics: add --write-yaml
uv run scripts/run_<task>.py --model <model_key> --merge-shards --write-yaml  # discovery and phonons, once all shards finish
```

Each runner relaunches itself in the model's isolated `uv` environment built from the YAML `environment`; `--print-cmd` prints that command instead, e.g. for Slurm job scripts.

Sharded discovery, phonons and diatomics runs take explicit zero-based shard flags, e.g. `--n-shards 10 --shard-index $SLURM_ARRAY_TASK_ID` in an `sbatch --array=0-9` job; rerun failed shards with the same `--n-shards` and their original indices. Phonons shards are balanced deterministically by atom count and resume from atomic per-material records. Only a strict, complete `--merge-shards --write-yaml` step updates model metadata, and official YAML writes reject protocol overrides and noncanonical dataset content.

For diatomics, keep the full distance grid except for any initial samples below 0.8 times the covalent radius. Adjacent grid points must be at most 0.21 Å apart. Use `--out-dir` for experiments. Only a successful `--write-yaml` run can replace an existing final artifact.

The MD runner's `--write-yaml` records model-level metrics under `metrics.md` and writes the per-system predictions to `<yyyy-mm-dd>-md-metrics.csv.gz`. Public runs compute only observable metrics; energy/force RMSEs are maintainer-computed private-label diagnostics, not required from external submissions.

For parallel MD runs, aggregate one selected run directory with `uv run scripts/evals/md.py --models <model_key> --md-run-dir <run_directory>`. Missing, duplicate, or unexpected systems abort the update. Each system must record a 20 ps rollout and the expected scoring interval. To update older CSVs from stored rollouts, run `uv run scripts/run_md.py --model <model_key> --out-dir <run_directory> --rescore` on CPU. Without `--md-run-dir`, the evaluator only recomputes the YAML's declared prediction and preserves its download URL and checksums.

#### Inference cost provenance

Each task section (`metrics.discovery`, `metrics.diatomics`, `metrics.md`, `metrics.phonons.kappa_103` and its `harmonic` rerun) may hold one `cost` mapping for the run that produced its artifact. The shared runners write it on `--write-yaml`; don't edit it by hand, since recomputes re-derive it from the artifact.

```yaml
cost: {source: runner, hardware: NVIDIA H200, device: cuda, dtype: float64, acceleration: [cuequivariance], n_shards: 8, n_processes: 9, run_time_sec: 540.47, load_time_sec: 96.0, max_rss_gb: 4.632, max_gpu_mem_gb: 2.729}
```

`source` is `runner` (recorded in the artifact), `salvaged` (our earlier cluster runs), `author_reported` (your own hardware; must match the artifact if it records a cost) or `estimated` (modeled from a timed run that deviated from the protocol, e.g. on a shared GPU; a YAML comment gives the measured time and deviation). `hardware` uses `torch.cuda.get_device_name` spelling or `CPU (<arch>)`. `run_time_sec` is steady-state compute summed over units and `load_time_sec` model load/compile summed over processes; memory fields are peaks.

The `Model` enum is built at import from every model YAML's `model_key`, so a new YAML is all a submission needs. Submit with `lifecycle: pending`: CI validates the model without requiring site payloads, and ingestion sets it `active` when it adds them. Models with `lifecycle: aborted` are omitted; `Model.active()` selects those with `lifecycle: active`.

> **Warning:** don't include a `filter_bad_preds.py` script or equivalent. That filtering stage was a historical flaw in the evaluation; OOM outlier predictions are now handled internally and consistently.

### Step 3: Upload results files to Figshare (or similar)

Upload the canonical prediction artifacts for each submitted task to [Figshare](https://figshare.com) (or any cloud storage with stable direct-download links) and record their URLs in the corresponding `pred_file.url`, `analysis_file.url`, `force_file.url`, `phonon_file.url`, or `run_info_file.url` keys. Automated ingestion downloads these URLs, so they must resolve without authentication. During ingestion we archive copies to the project's Figshare articles and update those URLs (optionally adding `size`/`md5`).

### Step 4: Validate your submission

Before opening your PR, validate your submission with the ingestion script's write-free check mode (via [`uv`](https://docs.astral.sh/uv); `scripts/ingest_model.py --help` lists all flags). Off Linux it also needs Docker (e.g. [colima](https://github.com/abiosoft/colima)): the shared-runner dry runs run in a Linux container, since most model stacks ship Linux wheels only. Gated HuggingFace checkpoints use `$HF_TOKEN` or your `hf auth login`.

```sh
uv run --with-editable . scripts/ingest_model.py <model_key> --check
# e.g. mace-mpa-0 or mace_mpa_0 (dashes and underscores both work)
```

It will:

1. **Check PR requirements**: model metadata, predictions for every task (see item 1 above), prediction URLs, a `test_set_informed` answer, shared-runner registration and dry runs, and run provenance: the package versions your run-info files recorded must satisfy your YAML `environment.dependencies` pins (except packages `matbench-discovery` itself installs), agree across tasks and include no dirty builds (versions ending in `.dYYYYMMDD`, `+dYYYYMMDD` or `.dirty`, built from uncommitted changes). If anything fails, it stops here and lists every failed item.
2. **Score your predictions in memory**: discovery, phonons, MD and diatomics metrics as the leaderboard computes them, and the geo-opt symmetry analysis on 1,000 relaxed structures.

`--check` writes nothing to the repo: no metrics, `lifecycle` change, parity assets or site payloads. Keep `lifecycle: pending`; those come from the maintainer's ingestion run below.

### Step 5: Open a PR to the [Matbench Discovery repo][repo]

Commit and push your files on a branch called `<model_key>`:

```sh
git add matbench_discovery/models/<family> matbench_discovery/calculators.py  # prediction artifacts live in $MBD_CACHE_DIR, outside the repo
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

Done! Once CI passes, a maintainer reviews and ingests your model (see below), and after merge it appears on the leaderboard and in all site figures! 🎉

## 🤖 &thinsp; Ingestion (what happens after your PR is opened)

After review, a maintainer runs `scripts/ingest_model.py <model_key> --archive` (it needs maintainer Figshare and release access) and pushes the result onto your PR as one commit: evals rerun, your prediction files are archived to the project's Figshare articles (rewriting your YAML's URLs), parity assets and site payloads are regenerated and the model is set `active`. Merging the PR puts your model on the leaderboard. Maintainer details: `scripts/ingest_model.py --help`.

## 😵‍💫 &thinsp; Troubleshooting

Having problems? [Open an issue on GitHub](https://github.com/janosh/matbench-discovery/issues). We're happy to help! 😊

[repo]: https://github.com/janosh/matbench-discovery
