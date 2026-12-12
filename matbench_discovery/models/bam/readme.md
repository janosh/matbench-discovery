# BAM-MP-core and BAM-MP-DeNS

BAM-MP-core is an equivariant message-passing interatomic potential built with the
RACE architecture in [BAM-torch](https://github.com/myung-group/BAM-torch). It was
trained from scratch on the MPtrj dataset for Matbench Discovery and predicts energy,
forces, and stress (`free_energy` is set equal to `energy` for ASE compatibility).

BAM-MP-DeNS is an equivariant message-passing interatomic potential built with the
RACE architecture in [BAM-torch](https://github.com/myung-group/BAM-torch) (branch
`BAM_DeNS`). It was trained on the MPtrj dataset with denoising non-equilibrium
structures (DeNS) as an auxiliary task and predicts energy, forces, and stress (forces
and stress from autograd of the energy).

## Architecture

BAM-MP-core:

- RACE equivariant GNN, 5 message-passing layers, `max_ell=3`
- Hidden features `128x0e + 64x1o + 32x2e + 32x3o`, 8 radial basis functions
- Cutoff 6.0 Å, `avg_num_neighbors=60`, 89 species, periodic boundary conditions
- 17,023,365 trainable parameters — a single model, not an ensemble or multi-head

BAM-MP-DeNS:

- RACE equivariant GNN, 5 message-passing layers, `max_ell=3`
- Hidden features `128x0e + 128x1o + 128x2e + 128x3o`, 12 radial basis functions,
  radial polynomial envelope `p=6`
- Cutoff 7.0 Å, `avg_num_neighbors=92`, 89 species, periodic boundary conditions
- 6,468,994 trainable parameters — a single model, not an ensemble or multi-head

## Training data and splits

BAM-MP-core:

- Trained **only** on MPtrj (Materials Project relaxation trajectories).
- MPtrj was split into separate training and validation sets; no other data source was used.
- The per-element reference energies (`enr_avg_per_element`) and the energy
  scale/shift terms (`train_scale_shift`, `valid_scale_shift`) were fitted
  **exclusively on the MPtrj train/validation splits**.

BAM-MP-DeNS:

- Trained **only** on MPtrj (Materials Project relaxation trajectories).
- MPtrj was split into separate training and validation sets (1,580,395 frames in
  total); no other data source was used.

## Training configuration

BAM-MP-core:

- Training was configured for up to 100 epochs with `restart: true`, but the job
  reached its wall-time limit after 48 completed epochs. The submitted checkpoint
  is both the final checkpoint from that run and the best-validation checkpoint.
  Training used NVIDIA H100 GPUs.
- Loss: Huber (`delta=0.01`) with weights energy 10, force 1, stress 10

BAM-MP-DeNS:

- Training ran for 118 epochs in restarted segments (`restart: true`) on 4 NVIDIA
  A100 40GB GPUs, with DeNS enabled throughout (probability 0.4, noise sigma uniform in
  [0.01, 0.1]). The submitted checkpoint is the best-validation checkpoint at epoch 118.
- Loss: Huber (energy `delta=0.05`, force `delta=0.25`, stress `delta=0.05`) with
  weights energy 1, force 1, stress 1
- Optimizer Adam (learning rate 1e-3) with ReduceLROnPlateau, EMA decay 0.999

## Checkpoints

`BAM-MP-core-model.pkl` (409 MB, md5 `0d7182820d24ab51a452d475c9e5001d`) is a full
training checkpoint. Its size reflects bundled training state, not additional
parameters:

| component | size |
| --- | --- |
| model weights + buffers (fp32) | ~69 MB |
| Adam optimizer state | ~204 MB |
| EMA shadow + collected params | ~136 MB |

Inference uses the single 17M-parameter model with its EMA weights, so
`model_params` in the YAML reports 17,023,365.

`BAM-MP-DeNS-model.pkl` (156 MB, md5 `06f303110248a263f9ea2f4d2775af93`) is a full
training checkpoint (model weights, Adam optimizer state, scheduler, and EMA state).
Inference uses the single 6.5M-parameter model with its EMA weights, so
`model_params` in the YAML reports 6,468,994.

Loading this checkpoint requires `bam-torch` at or after commit `8cbadc8` on main (first
made on the BAM_DeNS branch as `24ed0f0`), which passes the DeNS-era architecture
options from the checkpoint config to the model.

The benchmark predictions were computed with Python 3.13. The YAML sets
`python_version: '3.14'` because the shared runners require Python >= 3.14; all four
runners were smoke-tested with it.

## No-leakage statements

BAM-MP-core and all of its fitted normalization terms (per-element reference
energies and energy scale/shift) were derived **solely from the MPtrj
train/validation splits**. No WBM, convex-hull, or Matbench Discovery test data was
used at any stage of training, normalization, or hyperparameter selection.

BAM-MP-DeNS was trained and selected **solely on the MPtrj train/validation splits**
(every training frame carries a Materials Project material ID). No WBM, convex-hull,
or Matbench Discovery test data was used at any stage of training, normalization, or
hyperparameter selection.

## Relaxations

BAM-MP-core geometry optimizations used ASE `FIRE` with `FrechetCellFilter`, `max_force=0.05` eV/Å or 500 steps.

BAM-MP-DeNS geometry optimizations used ASE `FIRE` with `FrechetCellFilter`, `max_force=0.05`
eV/Å or 500 steps.
