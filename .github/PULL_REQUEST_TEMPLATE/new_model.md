## Description

<!-- Please provide a brief description of your model -->

## Checklist

Open PRs as `draft` and mark them `ready to review` only after checking off these items:

- [ ] I created a new folder and YAML metadata file `matbench_discovery/models/<family>/<model_key>.yml`, where `family` is the lowercase model-family folder and the YAML includes author details, training set names, important hyperparameters, etc.
- [ ] The model's code and weights are public under a license that allows research use.
- [ ] I submitted predictions for every task, or declared each task my model can't run as `metrics.<task>: {status: not_available, reason: ...}`.
- [ ] I uploaded all prediction files and their sidecars to Figshare or another cloud storage service, downloadable without authentication:
  - [ ] WBM discovery predictions (`<yyyy-mm-dd>-discovery.csv.gz`) and run info (`<yyyy-mm-dd>-discovery-run-info.json`, YAML key `run_info_file`).
  - [ ] Model-relaxed structures in [JSON Lines format](https://jsonlines.org) (`<yyyy-mm-dd>-geo-opt.jsonl.gz`) and the index the shared runner writes with them (`<yyyy-mm-dd>-geo-opt-index.json.gz`, YAML key `index_file`).
  - [ ] Normalized 103-material phonon predictions (`<yyyy-mm-dd>-phonons-kappa-103.json.gz`) with their sidecars: harmonic phonons (`-phonons-kappa-103-phonons.json.gz`, YAML key `phonon_file`, required), force sets (`-phonons-kappa-103-forces.h5`, `force_file`, required) and run info (`-phonons-kappa-103-run-info.json`, `run_info_file`).
  - [ ] Molecular-dynamics predictions (`<yyyy-mm-dd>-md-metrics.csv.gz`) and trajectories packed by `scripts/md_pack_rollouts.py` (`<yyyy-mm-dd>-md-rollouts.tar`, YAML key `rollout_file`, required).
  - [ ] Diatomic predictions (`<yyyy-mm-dd>-diatomics.json.gz`).
- [ ] I recorded each file's direct-download URL in the matching `url` key of `matbench_discovery/models/<family>/<model_key>.yml`.
- [ ] I answered `test_set_informed` in the YAML: evidence entries if test-set materials or results informed the model, else `test_set_informed: []` (see the [contributing guide](https://github.com/janosh/matbench-discovery/blob/main/contributing.md)).
- [ ] I followed the [shared-runner requirements](https://github.com/janosh/matbench-discovery/blob/main/contributing.md) for calculator registration, phonon settings, and smoke tests.
- [ ] `uv run --with-editable . scripts/ingest_model.py <model_key> --check` passes (see the [contributing guide](https://github.com/janosh/matbench-discovery/blob/main/contributing.md)). It writes nothing: keep `lifecycle: pending`, a maintainer ingests the model after review.
- [ ] I have installed/run the pre-commit hooks (`prek install` or `uvx prek`) and all checks pass.

Marking your PR `ready to review` triggers an automated code review; please address the issues it raises. Minimizing the final human review lets maintainers merge your submission much faster!

## Additional Information (Optional)

- [ ] I included a training script (`train_<model_key>.py` or `train_<family>.py`) if I trained a model specifically for this benchmark.
- [ ] I included a `readme.md` with additional details about my model.
