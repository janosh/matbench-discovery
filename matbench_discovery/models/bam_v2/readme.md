# BAM-V2-Athena-OAM

BAM-V2-Athena-OAM (`race-v2.2-12m-oam`, internal name RACE-V2.2-12M-OAM) is an equivariant interatomic potential of the RACE v2.2 architecture in [BAM_V2](https://github.com/myung-group/BAM_V2/tree/c1873e0fe14cacb69775fdb54ccb281269fc82d8) (commit `c1873e0`). It predicts energy, forces and stress; forces and stress are derivatives of the energy. It supersedes `race-v2.1-9m-oam-replay` (RACE v2.1, 9.0M parameters), which had the same display name.

## Architecture

- Layer-wise equivariant cluster expansion: 5 layers, spherical harmonics up to l = 6 on the edges, node features up to l = 4 with 128 channels, cutoff 6.0 Å, 89 species, 11.8M parameters (one model, no ensemble)
- Bilinear layer update, 64-channel bottleneck of the edge tensor product, C4 cutoff envelope, UFF pair repulsion

## Training

Three stages with the SOAP optimizer. Schedules are counted in optimizer steps; the passes over the data (real
epochs) are given for each stage: (1) OMat24 pretraining from scratch, 350,000 steps (about 5 epochs of OMat24), Huber
loss; (2) fine-tuning on MPtrj ×8 + sAlex ×1 + a replay of 5.6M OMat24 structures (forces and stress only), 40,000
steps (about 1 epoch of this mix, i.e. 8 epochs of MPtrj and 1 of sAlex and of the replay), MAE loss (energy per
atom, norm of the force error per atom, stress per component; weights 20, 20, 5); (3) 30,000 steps of the same mix
and loss (about 0.8 epoch of the mix, i.e. 6 epochs of MPtrj) plus 15,000 steps with an MAE loss (weight 150) on
supercell force constants of the MDR phonon database (Alexandria PBE recalculation), one such step after every
second normal step. hyperparams.training describes stage 3; its epochs entry counts units of 5,000 normal steps,
about one epoch of MPtrj each. Each stage starts from the EMA weights of the previous one; the final weights of
each stage are used.

Phonon data and test sets: of the 9,958 structures of the MDR database, the 78 κ-103 materials (same mp-ids) were
removed and 1,000 were held out (not trained on). Of the other 8,880, the 88 structures with the reduced formula of
a κ-103 material were also removed; 8,792 structures were trained on, all of them Materials Project structures.
Only force constants were trained on in this stage, not energies.

## Inference and benchmark runs

- float64 and core exclusion on in every task. Core exclusion (no parameters): below the shortest distance of an element pair in the training data (capped at half the sum of the covalent radii) the learned edges are switched off and replaced by ZBL.

The authors originally ran all five tasks with the public BAM_V2 release named in environment (commit c1873e0, fused cuEquivariance
kernel) in float64 on NVIDIA GH200 120GB. Their thermal conductivity and diatomics results are the published ones, those of the other tasks were replaced by the maintainers' reruns below. The core exclusion was on in every task. Diatomics ran as one process; the other
tasks used one process per GPU on 4 GPUs.

Discovery and geometry optimization (2026-12-28): maintainers' rerun with scripts/run_discovery.py and the
registered calculator on NVIDIA A100-SXM4-40GB.

Thermal conductivity (2026-12-24): scripts/run_phonons.py with the registered calculator, 4 shards, merged with
--merge-shards --write-yaml.

Diatomics (2026-12-24) and molecular dynamics (2026-12-24): scripts/run_diatomics.py (one process) and
scripts/run_md.py (4 processes) with the registered calculator and RACE_V2_PAD=tight (edge arrays padded to the structure size + 6 %, cost
label tight_padding).

The published molecular dynamics results (2026-12-26) are the maintainers' rerun with the same settings on an NVIDIA A100-SXM4-40GB.

## Test-set disclosure

- We chose the submitted checkpoint, its training recipe and the relaxation settings among several variants after scoring them on the five benchmark tasks.
- κ-103 results also informed the architecture and the settings of the phonon fine-tuning stage.
- The fine-tuning keeps the OMat24 replay design of RACE-V2.1-Replay, which we had preferred to RACE-V2.1 because of its scores on the full benchmark (#421).
- The core exclusion dates from the diatomic curves of our earlier RACE v2.0, which diverged at short range (#421).

## BAM-V2-Hermes-OAM

BAM-V2-Hermes-OAM (`race-v2.2-3m-oam`, internal name RACE-V2.2-3M-OAM) is the small model of the same architecture, code (commit `c1873e0`) and training data: 2 layers, spherical harmonics up to l = 3 on the edges, node features up to l = 3 with 128 channels, cutoff 6.0 Å, 2.6M parameters (one model, no ensemble). It does not replace an entry.

### Training

Three stages with the SOAP optimizer. Schedules are counted in optimizer steps; the passes over the data (real
epochs) are given for each stage: (1) OMat24 pretraining from scratch, 280,000 steps (about 4 epochs of OMat24), Huber
loss; (2) fine-tuning on MPtrj ×8 + sAlex ×1 + a replay of 5.6M OMat24 structures (forces and stress only), 40,000
steps (about 1 epoch of this mix, i.e. 8 epochs of MPtrj and 1 of sAlex and of the replay), MAE loss (energy per
atom, norm of the force error per atom, stress per component; weights 20, 20, 5); (3) 60,000 steps of the same mix
and loss (about 1.5 epochs of the mix, i.e. 12 epochs of MPtrj) plus 30,000 steps with an MAE loss (weight 150) on
supercell force constants of the MDR phonon database (Alexandria PBE recalculation), one such step after every
second normal step. hyperparams.training describes stage 3; its epochs entry counts units of 5,000 normal steps,
about one epoch of MPtrj each. Each stage starts from the EMA weights of the previous one; the final weights of
each stage are used.

Phonon data and test sets: of the 9,958 structures of the MDR database, the 78 κ-103 materials (same mp-ids) were
removed and 1,000 were held out (not trained on). Of the other 8,880, the 88 structures with the reduced formula of
a κ-103 material were also removed; 8,792 structures were trained on, all of them Materials Project structures.
Only force constants were trained on in this stage, not energies.

### Inference and benchmark runs

- float64 and core exclusion on in every task, as described above.

All five tasks were run with the public BAM_V2 release named in environment (commit c1873e0, fused cuEquivariance
kernel) in float64 on NVIDIA GH200 120GB. The core exclusion was on in every task. Diatomics ran as one process; the other
tasks used one process per GPU on 4 GPUs.

Discovery and geometry optimization (2026-12-28): the package's batched FIRE + FrechetCellFilter
(race_v2.inference.relax_wbm), fmax 0.02 eV/Å, at most 500 steps; artifacts written with
matbench_discovery.discovery.write_discovery_artifacts (cost author_reported).

Thermal conductivity (2026-12-28): scripts/run_phonons.py with the registered calculator, 4 shards, merged with
--merge-shards --write-yaml.

Diatomics (2026-12-28) and molecular dynamics (2026-12-28): scripts/run_diatomics.py (one process) and
scripts/run_md.py (4 processes) with the registered calculator and RACE_V2_PAD=tight (edge arrays padded to the structure size + 6 %, cost
label tight_padding).

### Test-set disclosure

- We chose the submitted checkpoint, its training recipe and the relaxation settings among several variants after scoring them on the benchmark.
- κ-103 results also informed the architecture and the settings of the phonon fine-tuning stage.
- The fine-tuning keeps the OMat24 replay design of RACE-V2.1-Replay, which we had preferred to RACE-V2.1 because of its scores on the full benchmark (#421).
- The core exclusion dates from the diatomic curves of our earlier RACE v2.0, which diverged at short range (#421).

## BAM-V2-Zeus-OAM

BAM-V2-Zeus-OAM (`race-v2.2-19m-oam`, internal name RACE-V2.2-19M-OAM) is the large model of the same architecture and code (commit `c1873e0`), trained on the same datasets: 5 layers, spherical harmonics up to l = 8 on the edges, node features up to l = 6 with 128 channels, cutoff 6.0 Å, 19.4M parameters (one model, no ensemble). It does not replace an entry.

### Training

Four stages with the SOAP optimizer. Schedules are counted in optimizer steps; the passes over the data (real
epochs) are given for each stage: (1) OMat24 pretraining from scratch, 350,000 steps (about 5 epochs of OMat24), Huber
loss; (2) fine-tuning on MPtrj ×8 + sAlex ×1 + a replay of 5.6M OMat24 structures (forces and stress only), 80,000
steps in two runs of 40,000 steps, the second started from the EMA weights of the first (together about 4 epochs of
this mix, i.e. 33 epochs of MPtrj and 4 of sAlex and of the replay), MAE loss (energy per atom, norm of the force
error per atom, stress per component; weights 20, 20, 5); (3) 30,000 steps of the same mix and loss (about 1.5
epochs of the mix, i.e. 12 epochs of MPtrj) plus 15,000 steps with an MAE loss (weight 150) on supercell force
constants of the MDR phonon database (Alexandria PBE recalculation), one such step after every second normal step;
(4) a continuation of stage 3 with the energy weight raised from 20 to 40: 20,000 steps of the mix (about 1 epoch
of the mix, i.e. 8 epochs of MPtrj) plus 10,000 force-constant steps. hyperparams.training describes stage 4; its
epochs entry counts units of 5,000 normal steps, about two epochs of MPtrj each. Each stage starts from the EMA
weights of the previous one; the final weights of each stage are used.

Phonon data and test sets: of the 9,958 structures of the MDR database, the 78 κ-103 materials (same mp-ids) were
removed and 1,000 were held out (not trained on). Of the other 8,880, the 88 structures with the reduced formula of
a κ-103 material were also removed, and the 25 supercells with more than 16,384 edges were left out to fit GPU
memory; 8,767 structures were trained on, all of them Materials Project structures. Only force constants were
trained on in this stage, not energies.

### Inference and benchmark runs

- float64 and core exclusion on in every task, as described above.

All five tasks were run with the public BAM_V2 release named in environment (commit c1873e0, fused cuEquivariance
kernel) in float64 on NVIDIA GH200 120GB. The core exclusion was on in every task. Diatomics ran as one process; the other
tasks used one process per GPU on 4 GPUs.

Discovery and geometry optimization (2026-12-29): the package's batched FIRE + FrechetCellFilter
(race_v2.inference.relax_wbm), fmax 0.02 eV/Å, at most 500 steps; artifacts written with
matbench_discovery.discovery.write_discovery_artifacts (cost author_reported).

Thermal conductivity (2026-12-28): scripts/run_phonons.py with the registered calculator, 4 shards, merged with
--merge-shards --write-yaml.

Diatomics (2026-12-28) and molecular dynamics (2026-12-28): scripts/run_diatomics.py (one process) and
scripts/run_md.py (4 processes) with the registered calculator and RACE_V2_PAD=tight (edge arrays padded to the structure size + 6 %, cost
label tight_padding).

### Test-set disclosure

- We chose the submitted checkpoint, its training recipe and the relaxation settings among several variants after scoring them on the benchmark.
- κ-103 results also informed the architecture and the settings of the phonon fine-tuning stage.
- The fine-tuning keeps the OMat24 replay design of RACE-V2.1-Replay, which we had preferred to RACE-V2.1 because of its scores on the full benchmark (#421).
- The core exclusion dates from the diatomic curves of our earlier RACE v2.0, which diverged at short range (#421).

---

## Superseded entry `race-v2.1-9m-oam-replay` (text of the readme before this submission)

BAM-V2-Athena-OAM (internal name RACE-V2.1-9M-OAM-Replay) is an equivariant interatomic potential of the RACE v2.1 architecture in [BAM_V2](https://github.com/myung-group/BAM_V2/tree/c1873e0fe14cacb69775fdb54ccb281269fc82d8) (commit `c1873e0`, the pinned release). It predicts energy, forces and stress; forces and stress are derivatives of the energy.

### Architecture

- Layer-wise equivariant cluster expansion with per-layer energy strata: 5 layers, `max_ell=3`, 128 channels, cutoff 7.0 Å, 89 species, 9.0M parameters (a single model, not an ensemble)
- Changes with respect to RACE v2.0: bilinear layer update, 64-channel bottleneck of the edge tensor product, low-rank linear maps, C4 cutoff envelope `(1 − (r/r_c)^4)^5`
- Physical priors: UFF repulsion and element shell-radius channels

### Training data and schedule

- OMat24 pretraining from scratch (2 data epochs)
- Fine-tuning on MPtrj ×8 + sAlex ×1 (6.2 data epochs)
- Replay stage: about 1 data epoch on the fine-tuning stream plus 5.6M OMat24 structures (20 % of the mix, forces and stress only)
- The submitted checkpoint is the last epoch of this schedule (no epoch was selected on a benchmark score). RACE-V2.1-Replay was submitted instead of RACE-V2.1 because it scored better, after both had been evaluated on the full benchmark, so every task is flagged as test-set informed. Configs: `configs/race_v2.1_oam/` in the repository.

### Inference

- The model was trained with the JAX code (`race_v2`), and every benchmark run uses that JAX model: the registered calculator wraps `race_v2.inference.relax_batched.RaceEvaluator`, the evaluator of the authors' relaxations, MD and diatomic curves (float64 inputs). A PyTorch port (`race_v2_torch`) is in the same repository but was not used here.
- float64 for every task (the thermal conductivity needs it).
- Core exclusion (no parameters, fixed before the evaluation): below the shortest distance of an element pair in the training data (capped at half the sum of the covalent radii) the learned edges are switched off with a C4 switch of width 0.1 Å and replaced by ZBL. No atom pair of the WBM initial structures, the relaxed WBM structures or the PhononDB structures is inside this range (smallest d − r_in: 0.36 Å initial, 0.41 Å model-relaxed, 0.40 Å DFT-relaxed, 0.96 Å PhononDB), so it changes nothing at those geometries and acts on the diatomic curves. On for κ, MD and diatomics; off for discovery and geometry optimization.
- On GPUs with compute capability ≥ 8.0 the edge tensor products and the symmetric contraction use the fused cuEquivariance CUDA kernel; older GPUs (V100) run the same polynomials in pure JAX (`RACE_V2_TP_METHOD=naive`). The two agree to rounding, but the pure-JAX path needs more than 32 GB of GPU memory for the κ supercells of dense cells, so κ was computed on A100.

### Benchmark runs

| Task | How it was run |
| --- | --- |
| Molecular dynamics | rerun by the maintainers in December 2026 with the shared runner `scripts/run_md.py` and the registered JAX calculator (float64, fused cuEquivariance kernel), NVIDIA A100-SXM4-40GB |
| Diatomic curves | the benchmark's own code (`predict_curves` / `write_results` of `models/run_diatomics.py`, commit `6d587c1`) called on 2026-11-22 from the authors' script `scripts/eval/mbd/md_diatomics.py` with an ASE calculator around the JAX model (float64, cost label `tight_padding`), NVIDIA GH200; not through the registered calculator |
| Discovery, geometry optimization | relaxed on 2026-11-22 with the JAX model and a batched FIRE + FrechetCellFilter of the authors (fmax 0.05 eV/Å, at most 500 steps, float64: the settings of the shared runner), converted to the canonical files with `matbench_discovery.discovery.write_discovery_artifacts` |
| Thermal conductivity | shared runner `models/run_kappa.py` (matbench-discovery `6d587c1`, Python 3.14.10, jax 0.12.0.1, cuequivariance-jax 0.13.0) with the registered JAX calculator (float64, fused cuEquivariance kernel), NVIDIA A100-SXM4-80GB, 8 shards, 2026-11-26/27 |
