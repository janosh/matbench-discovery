# HyFF Mat-Pro-V1.5 and Mat-Flash-V1.5

Two inorganic-materials force fields of HyFF V1.5, distributed in the `hyff` Python package
(`AI4Science/hyff` in [Tencent-Hunyuan/Hyra-results](https://github.com/Tencent-Hunyuan/Hyra-results)) and
described in the [HyFF technical report](https://github.com/Tencent-Hunyuan/Hyra-results/blob/main/AI4Science/hyff/paper/HyFF_Technical_Report.pdf).

| Model | Package name | Parameters | MD time, 2,048-atom Si (one H20) |
| --- | --- | ---: | ---: |
| HyFF Mat-Pro-V1.5 | `hyff.load("mat-pro")` | 24.4 M | 42.0 ms/step |
| HyFF Mat-Flash-V1.5 | `hyff.load("mat-flash")` | 2.97 M | 0.398 ms/step |

- **Mat-Pro-V1.5**: six-layer spherical-harmonic network (orders up to 5, `|m| <= 2` edge messages, 6 Å cutoff,
  spherical-grid feed-forward network) with pair, ZBL and charge-equilibration Ewald terms.
- **Mat-Flash-V1.5**: four-block Cartesian network with per-block cutoffs of 3.5–6.0 Å, tabulated radial
  filters and element-specific atom updates, built for sub-millisecond MD steps.

## Results submitted here

| Task | Mat-Pro-V1.5 | Mat-Flash-V1.5 |
| --- | --- | --- |
| WBM discovery, unique prototypes | F1 0.940, MAE 16 meV/atom | F1 0.843, MAE 28 meV/atom |
| WBM geometry optimization | RMSD AUC 0.833 | RMSD AUC 0.731 |
| PhononDB κ (103 materials) | SRME 0.0800, no failures, schema-v4 harmonic sidecar | SRME 0.5135, 1 imaginary-mode material, schema-v4 harmonic sidecar |
| Homonuclear diatomics (92 pairs, shared runner) | capped PBE energy MAE 0.307 eV, force MAE 0.575 eV/Å, tortuosity 1.007 | capped PBE energy MAE 0.306 eV, force MAE 0.559 eV/Å, tortuosity 1.003 |
| DynaMat v1.0 NVT MD (8 scored systems × 20 ps, maintainer rerun with the shared runner) | vDOS error 4.15%, ADF error 0.83%, pressure MAE 0.382 GPa | vDOS error 5.80%, ADF error 1.19%, pressure MAE 0.665 GPa |

Conductivity and diatomics run with eager PyTorch in strict FP32 (TF32 disabled): 0.03 Å displacements at 300 K for the conductivity; and the shared `scripts/run_diatomics.py` runner on NVIDIA H20 GPUs for the homonuclear diatomic curves. WBM relaxations and conductivities were rerun by the maintainers in December 2026 with the shared `scripts/run_discovery.py` and `scripts/run_phonons.py` runners. MD was rerun, too, with the shared `scripts/run_md.py` runner and the registered calculator (`hyff`'s compiled engine, FP32) on NVIDIA A100 GPUs. `hyff` builds at most two compiled engines per process, so run MD one system per process (`--systems <name>`, then aggregate with `scripts/evals/md.py --md-run-dir <dir>`).

## Disclosure

Training data are MPtrj, OMat24, sAlex and a filtered 7,431-material subset (FC2 targets for all 7,431 and diagonal third-order force-difference targets for 5,469 of them: differences of two diagonal Φ3 slices from MDR's 0.01 Å `±`-displacement DFT forces, kept at a DFT-only SNR ≥ 50) of MDR Phonon PBE that excludes every material sharing a reduced formula with κ-103, a 5% held-out validation split (489), materials with >192 atoms in the unit cell (49), 13 exact WBM unique-prototype matches and 1,796 unstable/Γ-imaginary structures. Kept `mp-id` lists are published under [`AI4Science/hyff/docs/pft_splits/`](https://github.com/Tencent-Hunyuan/Hyra-results/tree/0cbd49d2a1969b242c3ad647ab42394f1849c0f4/AI4Science/hyff/docs/pft_splits). WBM discovery and geometry results and PhononDB conductivity results informed the selection of the released checkpoints (`test_set_informed` in both cards).
