# AtomicFlow-F (V5.3c)

[AtomicFlow-F](https://github.com/SuthPhy2Ai/AtomicFlow-F/tree/07defe29c09b2836a1b8d11f15966b8a07bf36f5) is the EFS_G release announced as AtomicFlow-EFG. The model key remains `atomicflow` for PR #434.

## WBM protocol

Two macro and three micro force-free flow updates initialize the atomic positions and cell. The same checkpoint then supplies conservative forces and stress to ASE FIRE with a FrechetCellFilter and `maxstep=0.20`. Refinement stops when the largest generalized force norm is at most 0.02 eV/Å or after 100 iterations. The step count includes the five flow updates. Of 256,963 structures, 253,668 met the threshold and 3,295 reached the limit. No teacher was called.

### Full evaluation

The [FIRE release](https://github.com/SuthPhy2Ai/AtomicFlow-F/releases/tag/matbench-v5.3c-fire-1) preserves the December 17 predictions. Comparing the full WBM results informed the choice of FIRE. The [five-step baseline](https://github.com/SuthPhy2Ai/AtomicFlow-F/releases/tag/matbench-v5.3c-1) remains available with null convergence.

The four original GPU workers used an internal implementation. Their exact package builds were not recorded. The discovery run record distinguishes this relaxation from the subsequent export and validation environment. The [public evaluator](https://github.com/SuthPhy2Ai/AtomicFlow-F/blob/07defe29c09b2836a1b8d11f15966b8a07bf36f5/scripts/optional_discussion/run_flow_warmstart_self_fire.py) applies MP2020 to a fresh entry for each predicted structure and energy using WBM metadata. Repeating that procedure reproduced every six-decimal prediction. Single-point checks with the published checkpoint on the first 512 frozen structures differed from the archived raw energies by at most 4.63 × 10⁻⁶ eV/atom. The shared runner uses one crystal at a time.

## Other tasks

The shared phonon and diatomic runners use the unified checkpoint. The PhononDB-103 evaluation uses 0.03 Å displacements and batches of up to 1,024 atoms. Two CUDA workers processed one shared manifest in opposite directions. Per-material locks prevented duplicate calculations. The GPU 1 worker coordinated the single merge. Run time in the merged record sums the per-material times across both workers. The full MD metrics come from the [v1.0.0 release](https://github.com/SuthPhy2Ai/AtomicFlow-F/releases/tag/v1.0.0). The [benchmark release](https://github.com/SuthPhy2Ai/AtomicFlow-F/releases/tag/matbench-v5.3c-1) includes the baseline WBM, phonon and diatomic artifacts and SHA-256 checksums.

## Training provenance

The [dataset report](https://github.com/SuthPhy2Ai/AtomicFlow-F/blob/07defe29c09b2836a1b8d11f15966b8a07bf36f5/docs/DATASETS.md) describes teacher-generated trajectories, substitutions and benchmark feedback. The [release](https://github.com/SuthPhy2Ai/AtomicFlow-F/releases/tag/v1.0.0) contains the training records, parent IDs and transmuted structures.

The audit found no WBM formula matches in the 771,907 non-MPtrj and synthetic records. Its separate MPtrj check recorded 2,067 prototype matches among 62,244 formula-matching frames. These counts refer to frames and can include multiple frames from one material. Twelve PhononDB parent IDs also occur through row aliases. Parent identity alone does not establish use of phonon labels.

## Reproduction

Run the shared commands from the Matbench Discovery repository root.

```sh
uv run scripts/run_discovery.py --model atomicflow --dry-run
uv run scripts/run_phonons.py --model atomicflow --dry-run
uv run scripts/run_md.py --model atomicflow --dry-run
uv run scripts/run_diatomics.py --model atomicflow --dry-run
```
