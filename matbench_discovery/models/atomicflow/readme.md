# AtomicFlow-F (V5.3c)

[AtomicFlow-F](https://github.com/SuthPhy2Ai/AtomicFlow-F/tree/07defe29c09b2836a1b8d11f15966b8a07bf36f5) is the EFS_G release announced as AtomicFlow-EFG. The model key remains `atomicflow` for PR #434.

## WBM protocol

Two macro updates and three micro updates change the lattice and atomic positions. All five updates are force-free. The final energy readout uses the predicted geometry. The shared discovery runner calls `relax(atoms)`, which returns five steps and caches that energy. Without a force threshold the convergence flag is null. The optional self-FIRE experiment is excluded.

### Full evaluation

The full WBM evaluation uses [the batched evaluator](https://github.com/SuthPhy2Ai/AtomicFlow-F/blob/07defe29c09b2836a1b8d11f15966b8a07bf36f5/scripts/eval_wbm_autonomous.py) on all 256,963 starting structures with 48 crystals and at most 2,048 atoms per batch. The evaluator checks that the teacher remains inactive. The shared Matbench writer applies MP2020 corrections in the original WBM entry order, substitutes the predicted structure and raw energy, and rounds formation energies to six decimals. Both symmetry tolerances use the same geometry stream and structure-matching distances.

## Other tasks

The shared phonon and diatomic runners use the unified checkpoint. The PhononDB-103 evaluation uses 0.03 Å displacements and batches of up to 1,024 atoms. Two CUDA workers processed one shared manifest in opposite directions. Per-material locks prevented duplicate calculations. The GPU 1 worker coordinated the single merge. Run time in the merged record sums the per-material times across both workers. The full MD metrics come from the [v1.0.0 release](https://github.com/SuthPhy2Ai/AtomicFlow-F/releases/tag/v1.0.0). The [benchmark release](https://github.com/SuthPhy2Ai/AtomicFlow-F/releases/tag/matbench-v5.3c-1) includes the WBM, phonon and diatomic artifacts and SHA-256 checksums.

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
