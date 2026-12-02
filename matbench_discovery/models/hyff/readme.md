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
| WBM discovery, unique prototypes | F1 0.941, MAE 16 meV/atom | F1 0.843, MAE 28 meV/atom |
| WBM geometry optimization | RMSD AUC 0.833 | RMSD AUC 0.731 |
| PhononDB κ (103 materials) | SRME 0.0800, no failures, schema-v3 harmonic sidecar | SRME 0.5135, 1 imaginary-mode material, schema-v3 harmonic sidecar |
| Homonuclear diatomics (92 pairs, shared runner) | PBE energy MAE 0.649 eV, force MAE 0.842 eV/Å, tortuosity 1.007 | PBE energy MAE 0.558 eV, force MAE 0.743 eV/Å, tortuosity 1.003 |
| DynaMat v1.0 NVT MD (17 systems × 20 ps, shared runner) | vDOS error 21.7%, ADF error 1.32%, pressure MAE 0.794 GPa | vDOS error 24.3%, ADF error 1.56%, pressure MAE 1.041 GPa |

Discovery, geometry optimization, conductivity and diatomics run with eager PyTorch in strict FP32 (TF32 disabled): FIRE with `FrechetCellFilter`, force threshold 0.02 eV/Å and at most 500 steps for WBM; 0.03 Å displacements at 300 K for the conductivity; and the shared `scripts/run_diatomics.py` runner on NVIDIA H20 GPUs for the homonuclear diatomic curves. The shared `scripts/run_md.py` MD runs use `hyff`'s compiled fixed-cell engine with `precision="fp32"` (TF32 disabled) for both Mat-Pro and Mat-Flash.

## Disclosure

Training data are MPtrj, OMat24, sAlex and a filtered 7,431-material subset (7,431 FC2 and 5,469 FC3 anharmonic force-difference targets derived from the same dataset's `±`-displacement DFT forces) of MDR Phonon PBE that excludes every material sharing a reduced formula with κ-103, a 5% held-out validation split (489), supercells with >192 atoms (49), 13 exact WBM unique-prototype matches and 1,796 unstable/Γ-imaginary structures. Kept `mp-id` lists are published under [`AI4Science/hyff/docs/pft_splits/`](https://github.com/Tencent-Hunyuan/Hyra-results/tree/main/AI4Science/hyff/docs/pft_splits). WBM discovery and geometry results and PhononDB conductivity results informed the selection of the released checkpoints (`test_set_informed` in both cards).
