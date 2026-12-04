# ILMlip

[ILMlip](https://github.com/jhaens/ilmlip) ([paper](https://arxiv.org/abs/2611.33538),
[Zenodo](https://doi.org/10.5281/zenodo.24515567)) is a multi-ACE message-passing interatomic potential
made for fast simulations. We submit the S, XL and XXL OAM-MPA models from the
[ilmlip-models v1.0 release](https://github.com/jhaens/ilmlip-models/releases/tag/v1.0). They were pre-trained
on OMat24 + sAlex + MPtrj and then fine-tuned on MPtrj + sAlex.

| model | parameters | epochs (pre-training + fine-tuning) | cut-off |
| --- | --- | --- | --- |
| ILMlip-S-OAM-mpa | 300,612 | 8 + 10 | 4 to 6 Å per element |
| ILMlip-XL-OAM-mpa | 6,953,980 | 8 + 10 | 6 Å |
| ILMlip-XXL-OAM-mpa | 27,822,308 | 8 + 10 | 6 Å |

## How the results were produced

All numbers come from the unmodified runners at `58b3bd5`. The only code this PR adds is the ILMlip calculator,
its test and the PolyForm entry in the license enum. We used `ilmlip==1.0.0` from PyPI, `torch==2.14.1` (CPU
build), `vesin==0.6.2` and the release checkpoints given in the YAML files.

The result files of each model, together with a copy of its checkpoint, are also on Figshare:
[S](https://doi.org/10.6084/m9.figshare.35129278), [XL](https://doi.org/10.6084/m9.figshare.35146450) and
[XXL](https://doi.org/10.6084/m9.figshare.35146453).

Every task ran in float32, and this is the setting we checked. Please pass `--dtype float32` when rerunning:
the runners default to float64, which we did not test.

Discovery, phonons and diatomics ran on CPUs with ILMlip's C++ engine. It is compiled on first use with
`g++ -O3 -march=native -fopenmp`, so the machine needs g++ 8 or newer with OpenMP. We used 64 discovery shards
with one thread each, 32 phonons shards with two threads each and a single process for diatomics:

```sh
OMP_NUM_THREADS=1 uv run scripts/run_discovery.py --model ilmlip-s-oam-mpa --device cpu --dtype float32 --n-shards 64 --shard-index 0
OMP_NUM_THREADS=2 uv run scripts/run_phonons.py --model ilmlip-s-oam-mpa --device cpu --dtype float32 --n-shards 32 --shard-index 0
uv run scripts/run_diatomics.py --model ilmlip-s-oam-mpa --device cpu --dtype float32
```

MD ran on GPUs with ILMlip's JAX engine and the cuEquivariance kernels (`jax[cuda12]==0.11.2`,
`cuequivariance-jax==0.12.0`, `cuequivariance-ops-jax-cu12==0.12.0`), plain float32 without TF32. Each system was
its own process, and all systems of a model shared one GPU: an A100 80GB for S and XXL and an A100 40GB for XL.
Three XXL systems ran out of GPU memory with all 17 running at once and were rerun on the same GPU type, so the
XXL MD run time mixes the two levels of GPU sharing. The rollouts were merged with `scripts/evals/md.py`:

```sh
uv run scripts/run_md.py --model ilmlip-xl-oam-mpa --device cuda --dtype float32 --systems <system> --out-dir <dir>
uv run scripts/evals/md.py --models ilmlip-xl-oam-mpa --md-run-dir <dir>
```

The calculator raises an error when a periodic cell shrinks below 2 Å³ per atom. This way a relaxation that
runs away fails instead of building ever larger neighbor lists. It never triggered in these runs.
