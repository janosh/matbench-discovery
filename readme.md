<h1 align="center">
  <img src="https://github.com/janosh/matbench-discovery/raw/main/site/static/favicon.svg" alt="Logo" width="60px"><br>
  Matbench Discovery
</h1>

<h4 align="center" class="toc-exclude" style="display: none;">

[![arXiv](https://img.shields.io/badge/arXiv-2308.14920-blue?logo=arxiv&logoColor=white)](https://arxiv.org/abs/2308.14920)
[![Tests](https://github.com/janosh/matbench-discovery/actions/workflows/test.yml/badge.svg)](https://github.com/janosh/matbench-discovery/actions/workflows/test.yml)
[![GitHub Pages](https://github.com/janosh/matbench-discovery/actions/workflows/gh-pages.yml/badge.svg)](https://github.com/janosh/matbench-discovery/actions/workflows/gh-pages.yml)
[![Requires Python 3.14+](https://img.shields.io/badge/Python-3.14+-blue.svg?logo=python&logoColor=white)](https://python.org/downloads)
[![PyPI](https://img.shields.io/pypi/v/matbench-discovery?logo=pypi&logoColor=white)](https://pypi.org/project/matbench-discovery?logo=pypi&logoColor=white)

</h4>

Matbench Discovery is an [interactive leaderboard](https://matbench-discovery.materialsproject.org) that ranks ML interatomic potentials across crystal stability prediction, geometry optimization, phonons and thermal conductivity, molecular dynamics, and diatomic potential-energy curves. It covers methodologies including graph neural network (GNN) interatomic potentials, GNN one-shot predictors, iterative Bayesian optimizers and random forests with shallow-learning structure fingerprints.

The benchmark exposes accuracy, robustness, and computational-cost trade-offs across these tasks to help users choose models for static and finite-temperature materials simulations.

> 📖 **Important:** The convex hull used to evaluate stability is constructed from DFT reference energies, not model predictions. This differs from some other benchmarks and has important implications for interpreting metrics. See [`/benchmarks/discovery`](https://matbench-discovery.materialsproject.org/benchmarks/discovery#convex-hull-construction-in-matbench-discovery) for details.

To cite Matbench Discovery, use:

> Riebesell, J., Goodall, R.E.A., Benner, P. et al. A framework to evaluate machine learning crystal stability predictions. Nat Mach Intell 7, 836–847 (2025). [doi:10.1038/s42256-025-01055-1](https://doi.org/10.1038/s42256-025-01055-1)

Submitting a new model? Follow the [contributing guide](https://matbench-discovery.materialsproject.org/contribute), including its branch-specific PR instructions for loading the model checklist. For other changes, open a regular PR with a blank description via GitHub's [branch selector](https://github.com/janosh/matbench-discovery/compare). Ask support questions via [GitHub discussion](https://github.com/janosh/matbench-discovery/discussions).

> Disclaimer: We evaluate how accurately ML models predict material properties like thermodynamic stability, thermal conductivity, and atomic positions against task-specific reference data. These properties matter for high-throughput materials discovery, but the ranking cannot give a complete picture of a model's ability to drive materials research. A high ranking does not constitute endorsement by the Materials Project.
