# AtomicFlow on WBM

[AtomicFlow](https://github.com/SuthPhy2Ai/AtomicFlow/tree/b933cf55faea806a4fe592e3de23026d4dbe99e6) predicts the relaxed structure directly through two macro and three micro flow updates. **All five updates are force-free.** The learned flow updates atomic positions and the cell without force or stress feedback, autograd or a geometry optimizer. The [direct protocol](https://github.com/janosh/matbench-discovery/discussions/433#discussioncomment-20413241) bypasses the shared FIRE runner.

After the fifth update, the [final forward pass](https://github.com/SuthPhy2Ai/AtomicFlow/blob/b933cf55faea806a4fe592e3de23026d4dbe99e6/prophet_flow/models/v51_energy_trunk_asvd.py#L1624-L1652) supplies the total energy for the MP2020 correction. It also produces auxiliary force and stress predictions, which the WBM script discards. Both WBM tasks use the same final structure.

## Reproduce the calculation

Run these commands from the Matbench Discovery repository root with uv and Python 3.14. The script verifies the source and checkpoint SHA-256 digests and uses the upstream vendored Prophet implementation. The source revision identifies the reproduction code. The original two-GPU run is documented in [Figshare v1](https://doi.org/10.6084/m9.figshare.35321887.v1).

```sh
# Four initial WBM structures on CPU
uv run scripts/test_atomicflow_discovery.py --dry-run --device cpu --out-dir smoke

# All 256,963 WBM structures on one CUDA device
uv run scripts/test_atomicflow_discovery.py --device cuda --out-dir full

# Check the submitted artifacts independently of the new inference run
uv run --python 3.14 --with-editable . scripts/ingest_model.py atomicflow --check
```

Use a fresh output directory for each run. Samples go in a `dry-run` subdirectory. The full calculation holds the input structures and output records in memory. Hardware, runtime, precision, versions, source revision and checkpoint identity are recorded alongside the predictions.

## Interpretation of the published files

The [December 14 CSV](https://ndownloader.figshare.com/files/72590185) contains formation energies rounded to four decimals. The Matbench writer uses its current precision. Small differences in regenerated formation energies can change classifications near the hull. The model card reports scores from the archived CSV.

The [v1 geometry file](https://ndownloader.figshare.com/files/72590191) used `converged: true` for completion of the fixed sequence. No force criterion was evaluated. The [corrected v2 geometry file](https://ndownloader.figshare.com/files/72597775) and new exports use `n_steps: 5` and `converged: null`. Every energy, structure and material ID is unchanged. The original [run record](https://ndownloader.figshare.com/files/72590188) is preserved.

## Training and scope

The current AtomicFlow checkpoint is undertrained, so these results are preliminary. We will upload an updated report after further training.

The model card flags discovery and phonon benchmark feedback in earlier development. The [V3.6 macro design](https://github.com/SuthPhy2Ai/AtomicFlow/blob/e47a28e992349503a4cd8e9583901b2560be0662/prophet_flow/models/v36_duallora_cascade.py#L10) addresses WBM false negatives. The [V5.3 loss](https://github.com/SuthPhy2Ai/AtomicFlow/blob/3aeaf76e86a7559a3b2e17f7f254e41602607a07/prophet_flow/losses/v53_anharmonic_5pt_loss.py#L3-L17) addresses earlier errors on compounds in the phonon benchmark. These disclosures describe design feedback. The authors report that benchmark scores did not determine selection of the submitted checkpoint. This submission covers discovery and geometry optimization only.
