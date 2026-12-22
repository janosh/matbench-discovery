# Agent instructions

- After changing code that runs on GPUs (`matbench_discovery/calculators.py`, `matbench_discovery/phonons`, `matbench_discovery/md.py`, model loaders or `scripts/run_*.py`), run `uv run scripts/run_<task>.py --model <model_key> --device cuda --dry-run` for one model per affected environment. The tests replace these loaders and their checkpoints with stubs, so they pass even if a real model fails to load.
- Maintainers' agents with access to NERSC Perlmutter may start such test jobs there without asking. Use a separate copy of the code and never touch running jobs. In the PR, list which models ran and which didn't.
