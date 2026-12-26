# Agent instructions

- After changing how models load or run (`matbench_discovery/calculators.py`, `matbench_discovery/phonons`, `matbench_discovery/md.py`, `scripts/run_*.py`), test one model per affected environment on a GPU: `uv run scripts/run_<task>.py --model <model_key> --device cuda --dry-run`. The unit tests replace real models with stubs, so they pass even if a checkpoint no longer loads.
- Maintainers' agents with access to NERSC Perlmutter may start such test jobs there without asking. Use a separate copy of the code and never touch running jobs. In the PR, list which models ran and which didn't.
- Figshare uploads (`scripts/ingest_model.py --archive`, `scripts/upload_*_to_figshare.py`) read the token from `$FIGSHARE_TOKEN` only. Never print the token or write it to a file.
