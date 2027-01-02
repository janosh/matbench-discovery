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
print(metrics[TestSubset.full_test_set])  # {'F1': 0.663, 'DAF': 3.434, ...}
```

- `enums` holds the `Model` and `DataFiles` registries and column names; `wbm` loads the WBM summary and model predictions into dataframes, `model_yaml` reads and updates model YAMLs, and `datasets` reads the training-set files.
- `metrics.{discovery,geo_opt,phonons,md,diatomics}` compute each task's leaderboard numbers.
- `discovery`, `phonons`, `md` and `diatomics` run the tasks, `calculators` builds each model's ASE calculator.

Set `MBD_CACHE_DIR` to move the cache of downloads and runner outputs. Submitting a model only needs a registered calculator; the shared runners call these modules for you.

## ✨ &thinsp; How to submit a new model

To add a model to the leaderboard, open a model-submission pull request to the [`main` branch][repo] as described in [Step 5](#step-5-open-a-pr-to-the-matbench-discovery-repo). The PR must include 3 items:

1. Your model's predictions, shared through cloud storage (we recommend [Figshare](https://figshare.com)) with stable direct-download links in your model YAML. Each artifact follows the canonical filename grammar:

   - **Geometry optimization** uses `<yyyy-mm-dd>-geo-opt.jsonl.gz`. Each [JSON Lines](https://jsonlines.org) record needs a unique WBM `material_id` and a pymatgen `structure` dictionary, the finite `energy` in eV per cell before corrections, `converged` and `n_steps`, which the shared runner always writes. Set `converged` to `null` for custom relaxations without an optimizer threshold and `n_steps` to `null` if unavailable. Rows from older releases lack some of these fields; values that are present are validated, and a `computed_structure_entry` requires a matching `energy`. The shared runner writes indexed files automatically. [Geometry and reference formats](#geometry-and-reference-formats) explains the index and paired symmetry analysis.
   - discovery: `<yyyy-mm-dd>-discovery.csv.gz`: compressed CSV with `material_id` and final `e_form_per_atom` columns. Run provenance goes in `<yyyy-mm-dd>-discovery-run-info.json` (YAML key `run_info_file`).
   - phonons: `<yyyy-mm-dd>-phonons-kappa-103.json.gz`: predictions for exactly the 103 PhononDB material IDs, using canonical fields `material_id`, `init_spg_num`, `final_spg_num`, `has_imag_ph_modes`, and `ph_freqs` (q-points by modes, in THz). Materials that failed before phonons were computed have neither of the last two. Scoring rejects files with only one of them. Conductivities go in `kappa_tot_rta` (3x3 or Voigt tensor in W/mK at 300 K only, null if the calculation failed). Each one also needs `mode_weights` and `mode_kappa_tot_rta` (or its directional average `mode_kappa_tot_avg`) on the reference's irreducible q-points. Their sum over modes divided by the sum of `mode_weights` must equal the total. Scoring raises otherwise. Legacy spellings such as `mp_id`, `spg_num`, and `frequencies` are rejected on load, not converted. The shared runner also writes `-phonons.json.gz` (YAML key `phonon_file`, schema v4, required for every phonon submission): unrounded compact FC2 (primitive-atom rows, which phonopy expands losslessly) with cell bases and masses, weighted mesh spectra, seekpath bands with eigenvectors at segment endpoints, tetrahedron DOS, thermal properties, and the unit of every numeric field in `units`. Restore its records with `matbench_discovery.phonons.harmonic.phonopy_from_harmonic_data(record)` to evaluate new metrics without MLIP force calls. Each harmonic analysis reports its own `errors`, which also appear as `phonon_errors` in predictions and never invalidate successful conductivity. Resume skips recorded failures unless `--retry-failures` is passed. The site displays modes for successful band paths. The runner also writes the raw FC2/FC3 finite-displacement force sets to `-forces.h5` (YAML key `force_file`, ~50 MB for a full run, ~2-3 MB for a harmonic-only FC2 run): per material the relaxed unit cell, supercell and primitive matrices, phono3py displacement datasets and float32 forces. Refit force constants from them without MLIP calls via `ph3 = matbench_discovery.phonons.force_sets.load_phono3py(path, material_id)`, then `ph3.produce_fc2()` / `ph3.produce_fc3()`. Run provenance goes in `-run-info.json`.
   - molecular dynamics: `<yyyy-mm-dd>-md-metrics.csv.gz` plus the trajectories it was computed from, `<yyyy-mm-dd>-md-rollouts.tar` (YAML key `rollout_file`, about 50 MB). To get it, pack the run with `uv run scripts/md_pack_rollouts.py pack <run_directory> <out_directory>`, move the resulting `<model_name>.tar` next to the metrics file under the name above and add `rollout_file` to `metrics.md` in your YAML.
   - diatomics: `<yyyy-mm-dd>-diatomics.json.gz`.

   Submit all five tasks. A task your model can't run needs an explicit `metrics.<task>: {status: not_available, reason: <why>}` (`not_applicable` for tasks that don't apply; energy-only models get this for the force tasks automatically). Predictions must come with the raw files above (`force_file`, `phonon_file` and `rollout_file`), so that a changed metric can be rescored without rerunning your model. Ingestion and CI enforce both rules, also after your model is merged.

   `matbench_discovery.model_yaml.parse_artifact_filename` validates paths. Record each artifact as a nested object:

   ```yaml
   pred_file:
     name: models/<family>/<model_key>/<yyyy-mm-dd>-discovery.csv.gz
     url: https://figshare.com/files/<id>
     size: 1234567  # optional
     md5: <32-char hex>  # optional; required together with size
   ```

   The same shape is used for `index_file`, `analysis_file`, `force_file`, `phonon_file`, `rollout_file`, and `run_info_file`.

   Artifact `name`s resolve relative to the cache dir `$MBD_CACHE_DIR` (default `~/.cache/matbench-discovery`), where the shared runners write them. Harmonic-only phonon reruns go in a `harmonic/` subdirectory of the model's folder, and the MD runner keeps its rollouts and per-system metrics in `models/<family>/<yyyy-mm-dd>-md-nvt/<model_name>/`. The runners live in the repo's `scripts/`, so run them from a clone. `--out-dir` overrides the output folder, but `--write-yaml` requires outputs inside `$MBD_CACHE_DIR/models/`. Until you upload them (Step 3), these files are the only copy of your predictions, so don't point `MBD_CACHE_DIR` at purgeable scratch storage or clear the cache before uploading. Clones from before model files moved into the package keep old artifacts in a repo-root `models/` folder: move them once with `rsync -a --remove-source-files models/ "${MBD_CACHE_DIR:-$HOME/.cache/matbench-discovery}/models/"`.

   Optionally, also share full relaxation trajectories (per-step energies, forces and stresses): they help diagnose relaxations that failed or went haywire.

2. Reproducible inference code. If your model exposes an ASE calculator, register its constructor in [`matbench_discovery/calculators.py`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/calculators.py) and declare its isolated `uv` dependencies in YAML `environment`. The shared runners run on Python 3.14 with `matbench-discovery`'s own `ase`, `numpy`, `pymatgen`, `phonopy`, etc., so they install only your model-specific packages from `environment.dependencies` (e.g. your package, `torch`, PyG wheels) and treat `python_version` and pins of packages `matbench-discovery` already depends on as submission provenance. Your calculator stack must therefore resolve on Python 3.14 alongside those versions (`scripts/ingest_model.py` checks this). The shared runners [`scripts/run_discovery.py`](https://github.com/janosh/matbench-discovery/blob/main/scripts/run_discovery.py), [`scripts/run_phonons.py`](https://github.com/janosh/matbench-discovery/blob/main/scripts/run_phonons.py), [`scripts/run_md.py`](https://github.com/janosh/matbench-discovery/blob/main/scripts/run_md.py), and [`scripts/run_diatomics.py`](https://github.com/janosh/matbench-discovery/blob/main/scripts/run_diatomics.py) are the only entry points for calculator-backed models: don't add per-model forks or join scripts. Calculator integration belongs in the same model PR, where CI tests it.

   Models that relax structures with their own procedure instead of an ASE optimizer set `struct_optimizer: custom` (see item 3) and give their ASE calculator a `relax(atoms)` method. It updates positions and cell in place and returns the number of steps, or `(n_steps, converged)` if it has its own stopping criterion; the shared discovery runner then takes the energy from the same calculator. Discuss models without an ASE calculator before opening the PR. If the model was trained specifically for this benchmark, include `train_<model_key>.py` or a family-level `train_<family>.py`.

   Custom `test_<model_key>_<task>.py` scripts must declare their dependencies as [PEP 723 inline metadata](https://docs.astral.sh/uv/guides/scripts/#declaring-script-dependencies) so `uv run test_<model_key>_<task>.py` reproduces them, and should download and cache their checkpoint on first run (e.g. under `~/.cache/<model_key>/`).

   Analyze symmetry with [`moyopy`](https://github.com/spglib/moyo), e.g. through `matbench_discovery.symmetry`, not with `spglib` or pymatgen's `SpacegroupAnalyzer`, which wraps it. Lint rejects both. `spglib` still gets installed, because pymatgen and phonopy depend on it.

3. `matbench_discovery/models/<family>/<model_key>.yml`: records the model's identity, release, provenance, environment, training data and artifacts, validated by [`tests/model-schema.yml`](https://github.com/janosh/matbench-discovery/blob/main/tests/model-schema.yml). Copy a recent model YAML (e.g. [`orb-v3.yml`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/models/orb/orb-v3.yml)) and adapt it. Fields that often go wrong:

   - `lifecycle: pending`: CI then validates the model without requiring site payloads. Ingestion adds them and sets it `active`. Until then the `models-ingested` check fails, which is expected. All others must pass.
   - `model_key`: lowercase kebab-case, also the URL slug; the parent folder `<family>/` is lowercase snake_case.
   - `license`: code and weights must be public under licenses that allow research use. Submissions without them aren't accepted. Earlier models without them are `deprecated`, as are outdated ones without a successor: they keep their page and scores but leave the leaderboard.
   - `checkpoint_url`: a direct download link, while `license.checkpoint_url` points to the checkpoint's license. Add the file's `checkpoint_sha256` so that the shared runners reject any other weights.
   - `environment.dependencies`: your model-specific packages (see item 2).
   - `training_sets`: keys from [`datasets.yml`](https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery/datasets.yml) in registry order. The site derives openness from these and `license`: source code and weights count as open unless `license.code`/`license.checkpoint` is `unreleased` (gated downloads anyone can request count as open), training data only when every training set has `access: public`.
   - `mp2020_corrected_targets: true`: only if your training energies already include MP2020 anion and +U corrections (as CHGNet's do). The discovery runner then scores your predicted energies as-is instead of correcting them again. Training on MPtrj alone doesn't decide this: most MPtrj models learn uncorrected energies. Corrections always use the structure your model relaxed, never the DFT one: its O–O distances decide whether a compound gets the oxide, peroxide or superoxide correction. `run_discovery.py` does this for you, so it only matters if you make the prediction file yourself.
   - `hyperparams.evaluation.geo_opt`: how your model relaxed the WBM structures, required for `test_task: IS2RE-SR`. Give the `struct_optimizer`, `max_force`, `max_steps` and `cell_filter` of your ASE relaxation, or only `struct_optimizer: custom` if the model has its own procedure, and describe it in `notes.evaluation`. `scripts/run_discovery.py` reads these settings from the YAML. Please use those all models on the leaderboard were rerun with: `PreconLBFGS` with `FrechetCellFilter`, `max_force: 0.02` eV/Å on atoms, `max_stress: 0.1` GPa and `max_steps: 500`. The runner's `PreconLBFGS` keeps the preconditioner that ASE's own turns off below 100 atoms.
   - `hyperparams.evaluation.phonons`: the phonon protocol your κ run used.
   - `hyperparams.architecture` and `hyperparams.training`: settings shared by many models, under the keys listed in the schema. Values are compact: `radial_basis: 16 Bessel`, `channels: 128x0e+64x1o`, `optimizer: AdamW(weight_decay=0.001)`, `learning_rate_schedule: CosineWarmupLR(warmup_epochs=0.1, min_lr=1e-6)`, `loss: MAE energy, L2MAE force, MAE stress`, `gradient_clip: 10 norm`. `batch_size` is the global batch size, summed over devices. If your optimizer, schedule, loss, basis or envelope isn't in the schema's pattern yet, add its name there. Put settings without a shared key in `upstream_config` under the names your code uses.
   - Metrics (scores, `cost`) are written by the shared runners' `--write-yaml`, not by hand. Put free-form context under `notes`, which takes only the keys `description`, `training`, `evaluation`, `reproducibility` and `limitations`; the schema rejects unknown keys.

   Every submission must answer `test_set_informed`, with `test_set_informed: []` if nothing below applies. Set entries when test materials or results of any task (`discovery`, `geo_opt`, `phonons`, `diatomics`, `md`) influenced the submitted model, directly or through earlier checkpoints. This includes test materials in the training or validation data, architecture or hyperparameter choices made from test-set ablations (even on a subsample), design changes prompted by test-set errors, checkpoint selection by benchmark score, and fine-tuning judged on the test task. Standard training sets (MPtrj, OMat24, sAlex, ...) and choices validated only on non-test data don't count. Add one entry per piece of evidence: the `tasks` it covers, its `source` (`authors` if self-reported, `paper` or `code`), a one-sentence `reason`, a `url` where readers can check it and a short verbatim `quote` where possible. Papers need a `location` (section, table, figure or equation); author statements and code need a URL fixed in time (a PR comment, a link pinned to a commit, or a Figshare file), since PR descriptions and branches change. Training on a dataset whose `test_overlap` in `datasets.yml` lists a task requires flagging that task. The model gets a † after its name on the leaderboards and the tooltips of its scores on the listed tasks say so, but it stays ranked; the model page lists the evidence. Models that never answered (submitted before the question was required) get a ? instead, and `[]` leaves the name unmarked.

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

Create the model family folder (it ships inside the Python package so `pip install matbench-discovery` sees every model)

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

Calculator-backed models (item 2) then need only the shared runners: `--dry-run` smoke-tests the isolated environment before a full run. After changing how models load or run, dry-run one model per affected environment on a GPU (`--device cuda`) and list in the PR which ones ran: the unit tests replace real models with stubs, so they pass even if a checkpoint no longer loads. Model-specific phonon batching or relaxation belongs in a typed adapter in `matbench_discovery/phonons/adapters.py`.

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

#### Geometry and reference formats

The discovery runner writes `metrics.geo_opt.format_version: 2`, `pred_file` and `index_file` with `--write-yaml`. The prediction stream is ordinary gzipped JSON Lines. Each group of 256 rows starts a gzip member, so a client can also request one block using the byte offsets in `<yyyy-mm-dd>-geo-opt-index.json.gz`. The index contains SHA-256 checksums for the complete file and each compressed block. For a remote file, pass the prediction URL and decoded companion index to `read_geo_opt_record(url, material_id, index)`. The server must return raw compressed bytes with status 206. The half-open range from `geo_opt_byte_range` becomes `Range: bytes={start}-{stop - 1}`.

```python
import gzip
import json

from pymatgen.core import Structure
from matbench_discovery.relaxed_structures import read_geo_opt_record

with gzip.open(path) as stream:
    first = json.loads(next(stream))
structure = Structure.from_dict(first["structure"])
one = read_geo_opt_record(path, first["material_id"])  # indexed files
```

For custom submissions, call `matbench_discovery.relaxed_structures.write_geo_opt_file(path, records)` or submit the original JSON Lines file. Both store rows in material-ID order (`wbm-1-9` before `wbm-1-10`) whatever the submitted order, which keeps the index small and the paired symmetry rows aligned. Ingestion (`scripts/ingest_model.py`) validates every row, then reopens the encoded stream to verify the retained values. It keeps lattice matrices, fractional coordinates, extra columns, site properties, labels and all energy adjustments. It checks submitted Cartesian coordinates and cell parameters against the matrix and fractional coordinates before omitting them. The absolute limits are 1.05e-8 Å for positions and lengths, 1.05e-8 degrees for angles and 1.05e-8 Å³ for volume, with an additional relative tolerance of 1e-10 for volume. Recompute them with `structure = Structure.from_dict(record["structure"])`, `structure.cart_coords`, `structure.lattice.abc`, `structure.lattice.angles` and `structure.volume`. Migrated indexes record the original URL and SHA-256 for anyone who needs the exact historical values. A nested structure identical to the top-level structure uses `{"$ref":"#/structure"}`. Keep the index beside the predictions and iterate `read_geo_opt_records(path)` to expand these references.

The scoring script writes `<yyyy-mm-dd>-geo-opt-moyo=<version>.parquet` once for both `analysis_file` references. Scoring always evaluates both precisions together. Read one table with `matbench_discovery.symmetry_files.read_symmetry_file(path, symprec=1e-2)`. Standard Parquet readers see shared columns plus columns ending in `@symprec=1e-2` and `@symprec=1e-5`. Fresh evaluations store native lists. Pending models always get fresh scores. For active and superseded models, the scorer reuses a registered analysis only when `analysis_input_md5` matches the prediction and both precisions point to the same verified file.

Scoring compares against the registered WBM reference `DataFiles.wbm_symmetry` (space groups of the starting and DFT-relaxed structures), which `matbench_discovery.wbm_symmetry.load_reference()` downloads on first use and projects to the scoring columns. Build a new one with `write_reference(path, workers)` whenever the registered source checksums or MoyoPy version change. The file records the source checksums, MoyoPy version, spglib setting and effective tolerances. It keeps both starting and final space groups for the five requested tolerances from 10⁻⁵ to 10⁻¹ Å. The two leaderboard tolerances also include Hall numbers, Wyckoff letters, symmetry operation counts and orbit counts.

On valid predictions, preservation and recovery report space-group agreement separately where DFT kept or changed the initial group. The corresponding denominators are `n_structures - n_symmetry_changes` and `n_symmetry_changes`. Empty subsets have a null rate. The site refresh compares transitions across the active models’ shared IDs and runs a separate tolerance diagnostic on a fixed sample of 20,000 WBM IDs. A targeted refresh only scans the selected models’ geometries.

For the public DynaMat reference, `matbench_discovery.md.read_reference_trajectory` reads each system. With h5py, schema 1 stores `positions` directly. Schema 2 stores exact integer-valued float32 coordinates with a divisor and units. Decode a slice with `group["positions_scaled"][frames].astype("float64") / group["positions_scaled"].attrs["divisor"]`. The writer only selects this encoding when it reproduces the original float64 bytes.

For WBM atom ZIPs, use `matbench_discovery.datasets.ase_atoms_from_zip(path, limit=2048)` to read the first 2,048 structures, or `iter_wbm_extxyz(path)` for pairs of material IDs and raw frame bytes. A ZIP member can contain up to 512 frames. Use the material ID in each frame to identify the structure.

#### Inference cost provenance

Each task section (`metrics.discovery`, `metrics.diatomics`, `metrics.md`, `metrics.phonons.kappa_103` and its `harmonic` rerun) may hold one `cost` mapping for the run that produced its artifact. The shared runners write it on `--write-yaml` and recomputes re-derive it from the artifact, so don't edit it by hand.

```yaml
cost: {source: runner, hardware: NVIDIA H200, device: cuda, dtype: float64, acceleration: [cuequivariance], n_shards: 8, n_processes: 9, run_time_sec: 540.47, load_time_sec: 96.0, max_rss_gb: 4.632, max_gpu_mem_gb: 2.729}
```

`source` is `runner` (recorded in the artifact), `salvaged` (our earlier cluster runs), `author_reported` (your own hardware; must match the artifact if it records a cost), `retimed` (a separate full run on a dedicated GPU, because the artifact's run shared its GPU or used an uncommon one) or `estimated` (extrapolated from part of such a run; a YAML comment names the timed part). `hardware` uses `torch.cuda.get_device_name` spelling or `CPU (<arch>)`. `run_time_sec` is steady-state compute summed over units and `load_time_sec` model load/compile summed over processes; memory fields are peaks.

So that times can be reproduced and recomputed for another protocol, the shared runners also record in each artifact's run metadata the benchmark's commit and source digest, the CPU, the GPU driver, all installed packages (except from local folders or over SSH), environment variables that tune kernels, threads and allocators (without paths) and, for torch models, all memory in use on the GPU (`gpu_mem_in_use_gb`). Single times are kept per relaxed structure (in the geometry file), per material with phonons (in the run info) and per MD system.

`retimed` and `estimated` costs describe other runs than the artifact's. `metrics.discovery.timing_file` records those for all tasks of a model: a gzipped JSON file with one entry in `runs` per cost, also for `replaced_costs`. Each holds the `cost`, the code (a commit of this repository and a patch), settings, versions, processes, and in `units` the time, step and atom count of every structure or MD system. Its `about` explains the fields.

The `Model` enum is built at import from every model YAML's `model_key`, so a new YAML is all a submission needs. Models with `lifecycle: aborted` are omitted; `Model.active()` selects those with `lifecycle: active`.

> **Warning:** don't include a `filter_bad_preds.py` script or equivalent. That filtering stage was a historical flaw in the evaluation; scoring now handles outliers the same way for all models: each energy error counts at most 5 eV/atom and a missing prediction exactly 5.

### Step 3: Upload results files to Figshare (or similar)

Upload the canonical prediction artifacts for each submitted task to [Figshare](https://figshare.com) (or any cloud storage with stable direct-download links) and record each one's URL in the `url` key of its YAML entry (item 1 above). Automated ingestion downloads these URLs, so they must resolve without authentication. During ingestion we archive copies to the project's Figshare articles and update those URLs (optionally adding `size`/`md5`).

### Step 4: Validate your submission

Before opening your PR, validate your submission with the ingestion script's write-free check mode (via [`uv`](https://docs.astral.sh/uv); `scripts/ingest_model.py --help` lists all flags). Off Linux it also needs Docker (e.g. [colima](https://github.com/abiosoft/colima)): the shared-runner dry runs run in a Linux container, since most model stacks ship Linux wheels only. Gated HuggingFace checkpoints use `$HF_TOKEN` or your `hf auth login`.

```sh
uv run --with-editable . scripts/ingest_model.py <model_key> --check
# e.g. mace-mpa-0 or mace_mpa_0 (dashes and underscores both work)
```

It will:

1. **Check PR requirements**: model metadata, predictions for every task (see item 1 above), complete raw files to rescore them from, prediction URLs, a `test_set_informed` answer, shared-runner registration and dry runs, and run provenance: the package versions your run-info files recorded must satisfy your YAML `environment.dependencies` pins (except packages `matbench-discovery` itself installs), agree across tasks and include no dirty builds (versions ending in `.dYYYYMMDD`, `+dYYYYMMDD` or `.dirty`, built from uncommitted changes). Run-info files must not contain local paths, as they get published. If anything fails, it stops here and lists every failed item.
2. **Score your predictions in memory**: discovery, phonons, MD and diatomics metrics as the leaderboard computes them, and the geo-opt symmetry analysis on up to 1,000 relaxed structures from the verified file. The file integrity check covers every row.

`--check` writes nothing to the repo: metrics, parity assets, site payloads and the `lifecycle` change come from the maintainer's ingestion run below. If your YAML already declares scores, CI recomputes them from your files (relaxed structures on a random sample) and fails if one is wrong.

### Step 5: Open a PR to the [Matbench Discovery repo][repo]

Commit and push your files on a branch called `<model_key>`:

```sh
git add matbench_discovery/models/<family> matbench_discovery/calculators.py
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
  --head YOUR_GITHUB_USER:MODEL_KEY --draft --title 'Add MODEL_NAME' \
  --body-file .github/PULL_REQUEST_TEMPLATE/new_model.md
```

Done! Once CI passes (except `models-ingested`, see `lifecycle` above), a maintainer reviews and ingests your model (see below), and after merge it appears on the leaderboard and in all site figures! 🎉

## 🤖 &thinsp; Ingestion (what happens after your PR is opened)

After review, a maintainer runs `scripts/ingest_model.py <model_key> --archive` (it needs maintainer Figshare and release access) and pushes the result onto your PR as one commit: evals rerun, your prediction files are archived to the project's Figshare articles (rewriting your YAML's URLs), parity assets and site payloads are regenerated and the model is set `active`. Merging the PR puts your model on the leaderboard. Maintainer details: `scripts/ingest_model.py --help`.

## 😵‍💫 &thinsp; Troubleshooting

Having problems? [Open an issue on GitHub](https://github.com/janosh/matbench-discovery/issues). We're happy to help! 😊

[repo]: https://github.com/janosh/matbench-discovery
