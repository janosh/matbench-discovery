# Changelog

All notable changes to this project will be documented in this file. Dates are displayed in UTC.

## [Unreleased](https://github.com/janosh/matbench-discovery/compare/v1.4.0...main)

### Scoring fixes

Discovery scores were recomputed for 82 models, diatomic scores for 59 and phonon scores for 71. Maintainers reran MD for 57 models on 8 of DynaMat’s 17 systems. Published scores and rankings change.

- Discovery threshold ties: predicted hull distances are computed exactly on the 1 µeV/atom grid the WBM references are stored on (`metrics.discovery.ENERGY_DECIMALS`). Before, with all inputs rounded to 3 decimals, rows exactly on the stability threshold came out ±1e-16 off it and were classified by float operation order (e.g. 176 of CHGNet-0.3.0's 1,303 exact ties were called unstable). New discovery runs use the WBM elemental reference energies and save formation energies to six decimals. The parity viewer uses the same grid, and ROC curves count threshold ties as stable.
- Discovery truth labels: hull distances are no longer rounded to 3 decimals, which called 1,269 WBM materials with 0 < E_hull <= 0.5 meV/atom stable (437 of them unique prototypes). Each subset's DAF now divides by that subset's own stable prevalence: the unique-prototype DAF used to divide rounded-label precision by an unrounded prevalence. Full-set prevalence drops from 0.171 to 0.166. On fixed prediction files, the tie and truth-label fixes together raise full-set DAF by 0.10 on average (0.011-0.157), move unique-prototype DAF by -0.021 to +0.005 and move F1 by at most 0.007 (full set) and 0.003 (unique prototypes). E.g. CHGNet-0.3.0 full set: F1 0.612 → 0.610, DAF 3.051 → 3.104.
  - 13 superseded models (AlphaNet-v1-MPtrj, BAM-MP-core, DPA-3.1-MPtrj, DPA-4.0-Pro-MPtrj, DPA3-v1/v2 MPtrj and OpenLAM, MatRIS v0.5.0 MPtrj, SevenNet-0, SevenNet-MF-ompa, TACE-OAM-RRA-Preview, TACE-v1-OAM-M) were never rescored after the MP2020 resync in [janosh/matbench-discovery#418](https://github.com/janosh/matbench-discovery/pull/418), which flipped 605 stability labels, since the discovery eval skipped non-active models. Their rescore picks up the resync on top of the fixes above: DAF +0.017 to +0.045 and F1 +0.002 to +0.006 in either subset (e.g. TACE-OAM-RRA-Preview full-set DAF 5.295 → 5.479, +0.039 of it from the resync).
  - The prediction files of 3 superseded models (ALIGNN, MatRIS v0.5.0 MPtrj, SevenNet-0) still carried the anion corrections from before [janosh/matbench-discovery#418](https://github.com/janosh/matbench-discovery/pull/418), which shifted the files of 15 active models. They get the same shift: each of the 3,044 WBM entries whose MP2020 correction changed moves by that change, and every other line stays byte-identical. F1 rises by 0.002-0.003 in either subset and full-set DAF by 0.020-0.030 (MatRIS v0.5.0 MPtrj 4.542 → 4.572, ALIGNN 2.968 → 2.987, SevenNet-0 3.884 → 3.905).
- Diatomic energy, force, bond length and well depth errors now start at the first separation where PBE is at most 5 eV above its energy at 6 A. The comparison ends at the largest separation both curves reach. This replaces the radius-based cutoff and keeps the steepest part of the repulsive wall out of these errors. The wall metric follows each curve inward from its well and penalizes missed thresholds, including a collapse in energy before the threshold.
- `pbe_force_mae` adds the absolute error along the bond and the magnitudes of both perpendicular force components, then averages over atoms and separations. The old six-component average diluted the error by a factor of three for forces along the bond. The new `force_energy_mismatch` reports how closely a model’s forces agree with its own energy curve. It is the median across elements and does not affect CDS.
- CDS baselines now reflect a guess that ignores the elements. Energy and force go from 4 to 0.8 eV and 5 to 2 eV/A. The wall distance, bond length and well depth baselines go from 0.5 to 0.25 A, 0.8 to 0.7 A and 3.5 to 1.5 eV.
- Diatomic metrics that enter CDS cap each element's error at the baseline where it earns no credit, then average. One exploding curve used to decide a model's score: neon alone gave EquFlash-29M-OAM a mean energy error of 1.7e11 eV (median 0.18 eV). A broken curve now costs as much as a missing one, so excluding it gains nothing. The exclusions of He (AlphaNet-v1-OAM, SevenNet-l3i5) and Bi (SevenNet-Omni-i12) as "exploding errors" are gone, and scoring rejects exclusions of curves it can evaluate. `force_total_variation`, `force_jump` and `pbe_vib_freq_error` are medians, with failed frequency fits counted as infinite errors. The published values aren't ordinary means: most are lower, while `force_flips` can be higher since a count below 1 is raised to 1. At the default weights 50 of 55 active models change rank, by up to 12 places down (MatRIS-10M-OAM) and 29 up (EquFlash-29M-OAM). The top three stay in order. The scales live in `metrics/diatomics/score-scales.json`, which the site reads too.
- κ_SRE and κ_SRD give materials with imaginary modes or broken symmetry the maximum error even if the prediction file stores a conductivity for them, as κ_SRME already did. Allegro-MP-L-0.1, Allegro-OAM-L-0.1 and NequIP-MP-L-0.1 change. CPS does not.
- Phonon `spectrum_w1` covers all 103 materials. It used to leave out those whose conductivity run failed before giving phonons, which rewarded crashing on hard materials such as BN and BeO. Their spectra now come from the model's registered harmonic rerun (`kappa_103.harmonic`). A material that failed there too counts as if the model predicted zero for every frequency, so its W1 is the mean DFT |frequency|. No current model needs this penalty. In THz, BAM-MP-core goes 0.8002 → 0.8563, NequIP-MP-L-0.1 0.2202 → 0.2540, DPA-3.1-MPtrj 0.5432 → 0.5507, MACE-MP-0 0.8709 → 0.8624 and eSEN-30M-OAM 0.1392 → 0.1386. The other models and CPS don't change. Scoring rejects files that leave out the frequencies of computed phonons.
- Phonon `spectrum_w1` counts every q-point once. The files of 38 models repeat points on the Brillouin zone boundary, up to 5% extra, which weighted those frequencies too heavily. 33 scores move, by at most 0.0052 THz, e.g. MACE-MP-0 0.8624 → 0.8676.
- Diatomic scoring requires a curve or an explicit exclusion for each of the 87 eligible elements. Removing an extra Np curve changes six reference-free metrics for AlphaNet-v1-MPtrj. The three ORB models have new predictions and timings. Reproducibility checks count lost curves as drift. Of 37 archived comparisons, six move from `reproduced` to `drifted` solely because the new force–energy diagnostic differs by more than 0.1%.
- Use the full PBE reference to decide which pairs count toward bond length and well depth. Interpolate at both ends of the scoring window so a minimum outside it cannot set the bond length, well depth or wall height. This correction changes 7 of 59 models’ metrics, with no change in rank. Reject missing samples inside curves and grid gaps over 0.21 Å.
- CMDS now scores pressure using Wasserstein distance. One extreme frame could widen the histogram bins enough to hide a systematic pressure bias. The histogram error remains available as a diagnostic. At the default weights 50 of 54 active models change rank, by up to 15 places. See the [rank comparison](https://github.com/janosh/matbench-discovery/blob/314955d1955aca3036cd08513cfe274ca1b3c1db/site/src/routes/benchmarks/md/md-metrics-design.md#combined-score-cmds).
- CMDS scores pressure per system and then averages (`metrics.md.pressure_score`), so each of the eight systems counts. Scoring the mean Wasserstein distance let Ag, Au and Cu decide it with 83% of the summed error, two of them mostly through a bias that nearly all models share. At the default weights 44 of 54 active models change rank, by up to 13 places. The top two stay in order. The histogram error ΔP is now hidden by default. The [design notes](https://github.com/janosh/matbench-discovery/blob/main/site/src/routes/benchmarks/md/md-metrics-design.md#combined-score-cmds) cover the choice of scale and the limits.
- MD now scores the same 8 of 17 DynaMat systems for every model. See [reference selection](https://github.com/janosh/matbench-discovery/blob/76b46543afdf494c7b56a558b7d8d9784ed4b189/site/src/routes/benchmarks/md/md-metrics-design.md#reference-selection) for the criteria and measurements behind each exclusion. The runner and reference converter check that trajectories are continuous before use.
- Each scored system runs for 20 ps with its reference’s 1 fs step (20,000 steps, previously 80,000). Seven systems use a single Nose-Hoover thermostat with a 40 fs oscillation period (`tdamp = 40 fs / (π√2)`). MoS2 uses velocity rescaling every step. The previous protocol used a three-link chain with `tdamp = 25 fs`. Holding the center of mass at rest leaves 3N − 3 degrees of freedom. Counting 3N ran small cells up to 3% hot. Rollouts now record every step so reference and prediction frames align over their shared interval.
- MD `vdos_error` compares the reference and prediction on their common frame grid. It used to finite-difference each at its own saved spacing, and a central difference damps a mode's power by sinc²(ωh). The 2.5 fs predictions lost about half the reference's C-H and N-H stretch power, so even a perfect model scored 12-26% `vdos_error` on MAPbBr3, anthracene, tetracene and picene (a reference against its own every-5th frame), and 7% on Pt3Co. A perfect model now scores 0 at any saved spacing.
- MD scoring drops the same initial equilibration interval from the reference and the rollout before computing RDF, ADF, vDOS and the pressure metrics, so both are scored on the same closed interval `[t_crop, t_match]` with `t_crop = min(1 ps, 25% of the matched span)` on their common frame grid (`metrics.md.EQUILIBRATION_FS`, `metrics.md.scored_frame_windows`); energy/force RMSE are unchanged. Both start from the same, mostly ideal-lattice frame and share a start-up transient; the 25% cap keeps ≥ 75% of the two scored references shorter than 4 ps (bulkLiMgAlZnSn drops 545 steps at 900 K and 753 at 600 K). The main effect is on the pressure metrics of those two, where most of the uncropped pressure variance is the shared transient: reference pressure SD over the whole window vs after the crop is 0.189 vs 0.102 and 0.308 vs 0.129 GPa for bulkLiMgAlZnSn at 600 and 900 K. The crop does not remove the single Nose-Hoover thermostat's ringing, which the initial velocity draw sets and which persists, nor seed-to-seed spread. Per-system CSVs record `scoring_protocol` (`metrics.md.MD_SCORING_PROTOCOL`, now 2), `equilibration_fs` and `scored_span_fs`; `scripts/evals/md.py` and the reproducibility scorer reject rows scored under another protocol (`metrics.md.check_scoring_protocol`), and `scripts/run_md.py --rescore --out-dir <run-dir>` rescores a run directory's CSVs on CPU from its stored rollouts (`md.rescore_md_run`). `scripts/evals/md.py --md-run-dir` now also reads a full run's `<date>-<model>-md-metrics.csv.gz`, not only `--systems` shards (`md.find_md_metric_csvs`).
- Maintainers reran 57 models with `scripts/run_md.py` on one GPU per model in December 2026. Of these, 34 ran on A100-SXM4-40GB, 2 on A100-SXM4-80GB, 12 on AMD MI300A and 9 on shared A100-PCIE-40GB GPUs. CMDS scores speed on a log scale from 800 s to 55,000 s (previously 9,000 s to 300,000 s). Hardware differs across models. GXTNet-S-OAM remains `not_available` until its weights are released.
- MD timings use 46 direct measurements and 11 estimates. Nine use short A100-PCIE timing windows that exclude warm-up. Of 72 windows, 54 ran idle and 18 use a 1.75× adjustment for GPU sharing. [Per-system rates](https://github.com/janosh/matbench-discovery/blob/76b46543afdf494c7b56a558b7d8d9784ed4b189/scripts/data/md_cost_estimates.csv) and [calculation](https://github.com/janosh/matbench-discovery/blob/76b46543afdf494c7b56a558b7d8d9784ed4b189/scripts/data/md_cost_estimates.py) reproduce the nine totals. Two adjust HyFF timings for an extra evaluation per frame. Requesting stress alongside forces and energy removes this second evaluation. Per-system timing comparisons reduce the HyFF Mat-Flash estimate by 18% and Mat-Pro by 46%. The YAML comments retain measured times.
- New MD snapshots store calculator forces before the center-of-mass constraint projects them. Cached rollouts and checkpoints must match the initial structure. Rescoring validates the reference time step and checks for splices. `scripts/md_pack_rollouts.py` packs rollouts into [public archives](https://figshare.com/articles/dataset/35342122) 140x smaller than their text, which web pages can stream from. It rounds positions by up to 3e-6 A, momenta and forces by up to 3e-4 sqrt(amu eV) and 3e-4 eV/A.
- Clicking a row in the MD test-set table opens the post-equilibration reference trajectory sampled every 20 fs. The viewer marks frames beyond the 20 ps scoring limit in the three longer clips. `scripts/site_payloads/data_page.py` writes the extXYZ clips and `scripts/upload_data_files_to_figshare.py --md-clips` checks their hashes and sizes before uploading replacements to the Data Files article.
- Phonon `imaginary_mode_rate` counts only materials with computed harmonic phonons. Materials that failed before the harmonic step are excluded (they stay in `κ_failure_rate`); before, all 103 were in the denominator and a missing flag counted as stable. BAM-MP-core goes 6.80% → 7.22%, NequIP-MP-L-0.1 1.94% → 2.06%, DPA-3.1-MPtrj 2.91% → 2.94%, eSEN-30M-MP 0.97% → 0.98%. Missing flags on computed spectra now fail scoring. At Γ the acoustic tolerance applies to the three modes closest to zero, so a soft unstable optical mode can no longer displace an acoustic mode in the test.
- Prediction files that can't be scored raise instead of getting the worst score: a material with a conductivity but no usable `mode_weights` or mode conductivities (silently κ_SRME 2 before), geometry files whose IDs match no reference material (silently RMSD AUC 0 before), and formation energies that aren't numbers (silently missing predictions before). Mode conductivities must also add up to the total, since wrong `mode_weights` could lower κ_SRME. A symmetry check that never ran is stored as unknown, not as passed. No published score changes ([#435](https://github.com/janosh/matbench-discovery/pull/435))
- SevenNet-0 has no geometry optimization scores or CPS until it is relaxed again. Its registered structures were a copy of SevenNet-l3i5's: of 103 sampled, 95% are relaxed to 0.05 eV/Å with SevenNet-l3i5 but only 33% with SevenNet-0. A test now rejects files registered for two models.

### Model submissions

- Mark NequIP-GNoME as deprecated. Its unreleased weights prevent an independent rerun. The [model page](https://janosh.github.io/matbench-discovery/models/gnome) still shows its discovery scores without a leaderboard rank.
- Contributors validate with `scripts/ingest_model.py <model_key> --check`, which scores predictions in memory and writes nothing (no metrics, `lifecycle` flip, parity assets or site payloads). It stops after a failed checklist and lists every failed item, and reports any exception a submission's YAML content or prediction files raise during the checklist or scoring as a failed check with its type and message instead of crashing (a YAML that doesn't parse or lacks a valid `model_key` still fails when the model registry loads, naming the file). Phonons, MD and diatomics are scored by the eval scripts' own `score` functions. The full ingest run is the maintainer step, and now re-scores MD too.
- Ingestion and CI share one every-task rule: a submission predicts all five tasks or declares each one it can't run as `metrics.<task>: {status: not_available, reason: ...}`. Ingest previously skipped MD and treated diatomics as optional.
- If site figures fail to refresh during activation, restore the previous figure data, pending status and benchmark date. Ingest rejects duplicate dependency names and checks thermal mode counts against the phonon mesh, along with FC2 dimensions, band data and eigenvectors.
- Pending discovery and phonon predictions require run-info files. Ingest checks model-specific package pins, rejects dirty builds and compares versions across tasks. Worker models are checked against the worker’s versions. Python versions are recorded for provenance. A failed evaluation, figure build or requested archive leaves the submission pending.
- Pending submissions must answer `test_set_informed` (`[]` if nothing applies, now valid for every lifecycle), and their prediction URLs must download without authentication (403 fails). A `pr_url: null` no longer crashes the URL check.
- Harmonic phonon sidecars move to schema v4; all published ones get their `thermal_properties` recomputed from their stored FC2, and are slimmed by 57% (1.61 to 0.70 GB for all 65, 22-30 to 10-13 MB each) without touching FC2, mesh or band frequencies: `band_path.endpoint_eigenvectors` holds eigenvectors only at the segment endpoints listed in `band_path.endpoint_indices` (the q-points the site animates; recompute others from FC2), `band_path.group_velocities` and the duplicate `dos.mesh` are dropped, and a `units` mapping (keyed by dotted field path, `phonons.harmonic.HARMONIC_UNITS`) replaces `frequency_unit`. Merged sidecars are written at gzip level 9 with no file name or mtime in the header, so rewriting the same content gives the same md5. Their thermal curves drop exactly the 3 Gamma acoustic modes (phonopy `cutoff_frequency` 1e-4 THz, phono3py's default, recorded as `thermal_properties.cutoff_frequency`): phonopy's default 0 let positive-noise Gamma acoustic modes into entropy, free energy and heat capacity (S(300 K) up to +0.89%, S(10 K) +16% median). `phonons.harmonic.harmonic_thermal_data` raises if a Gamma acoustic mode lies above the cutoff or a positive non-acoustic mode at or below it. `thermal_properties.n_modes` and `n_modes_excluded` replace `n_mesh_modes` and `n_imaginary_modes_excluded`: phonopy's mode counts weighted by q-point multiplicity, so their ratio is the share of the Brillouin zone the curves miss (the unweighted count overstated it up to 30x for unstable kappa-103 materials and missed near-zero imaginary modes). The mesh is Gamma-centered like phono3py's kappa grid. Ingest requires v4 sidecars with thermal curves and `HARMONIC_UNITS` in every record.
- GRACE models run in M3GNet's TensorFlow worker (`models/tf_worker.py`) on their YAML's `python_version` and pins, since every tensorpotential release needs `tensorflow<2.22`, which has no Python 3.14 wheels. GRACE-1L-OAM, GRACE-2L-OAM, GRACE-2L-OAM-L and GRACE-3L-OAM-L pin `tensorpotential==0.6.2.2` and `tensorflow==2.21.0` on Python 3.13, GRACE-2L-MPtrj `tensorpotential==0.5.7.2` (its checkpoint left the registry in 0.5.8) and `tensorflow==2.19.1` on Python 3.12, and M3GNet `tensorflow==2.22.0` and `tf-keras==2.22.0` on Python 3.14. Worker runs record the worker's Python and package versions as `run_metadata.worker_versions`, which resume checks, strict cost merges and ingest's pin check compare, and add the worker's peak RSS to `max_rss_gb`. On GPUs the worker turns off TensorFlow's reduced-precision float32 matmuls, which shifted M3GNet's forces by up to 0.015 eV/Å. No published GRACE or M3GNet artifact uses these pins yet. The worker-made ones (M3GNet's 2026-11-29/30 reruns, the 2026-12-06 GRACE sidecars) predate `worker_versions`, so their run-info describes the runner only and their YAML's `notes.evaluation` states the pins they ran with; GRACE-2L-OAM-L's and GRACE-3L-OAM-L's 2026-09-05 sidecars ran without the worker and their run-info records `tensorpotential` 0.6.1 and `tensorflow` 2.20.0. `resolve_device` puts TensorFlow workers on CPU by default. With `--device cuda` they install TensorFlow's `and-cuda` extra, run on the first visible GPU (or fail to start without one) and record its name and the worker's peak VRAM. GRACE-3L-OAM-L then takes 0.35 s instead of 9.2 s per step for 500 atoms on an A100 shared with other jobs, with forces within 4e-7 eV/Å of the CPU's. Ingest resolves a worker model's YAML stack on the worker's Python.
- ORB models load at `precision="float32-highest"`: orb-models' default `float32-high` turns on TF32 matmuls on Ampere and newer GPUs, which round lattice vectors (`integer_offsets @ cell`) and orb-models 0.4.3's float32 pair distances to 11 significant bits. That gives systematic force errors, not noise. It affected all three 2026-09-05 ORB harmonic sidecars (H200, orb-models 0.5.4) and made the first A100 rerun of the ORB v2 ones unusable. `load_calculator` now rejects any torch model that enabled TF32 matmuls, on CPU too.
- Harmonic sidecars of 15 models are rerun (2026-12-06) under their kappa predictions' protocol: 0.03 Å displacements instead of 0.01 Å for CHGNet, MACE-MP-0, MACE-MPA-0, SevenNet-0, SevenNet-l3i5, GRACE-1L-OAM, GRACE-2L-MPtrj, GRACE-2L-OAM, MatterSim v1 5M, DPA3-v1-MPtrj, DPA3-v1-OpenLAM, eqV2 S DeNS, ORB v2 MPA and ORB v2 MPtrj, and no TF32 for ORB v3 (its old sidecar ran at orb-models' default `float32-high`). Mesh frequencies match the kappa predictions' (sign-weighted mean f² within 2%) for 100-103 of 103 materials in 12 models, up from 14 for CHGNet, 45 for ORB v3, 81 and 89 for DPA3-v1-MPtrj and -OpenLAM, 98 of 100 for MACE-MP-0 and 99 for SevenNet-0 (the other six already matched all). eqV2 S DeNS now matches on 90 (was 0) and the ORB v2 models on 59-63 (was 1-3; median ratio 0.99-1.01, but ORB v2 MPA's highest RbH and KH modes sit 23% and 33% below its kappa predictions'). A CPU recompute of the same relaxed cells agrees with the GPU rerun within 4% (RbH, KH, RbF, CsF), so the remaining ORB v2 spread isn't GPU precision. eqV2 M keeps its old 0.01 Å sidecar until a GPU with more than 52 GB free can rerun it, and so do DPA3-v2-MPtrj, DPA3-v2-OpenLAM, DPA-3.1-MPtrj and DPA-3.1-3M-FT until their 0.03 Å reruns are merged.
- κ displacement pins: the κ predictions of DPA3-v2-MPtrj, DPA3-v2-OpenLAM, DPA-3.1-MPtrj and DPA-3.1-3M-FT ran at 0.03 Å, not the 0.01 Å their scripts set, and eqV2 S DeNS's ran at 0.03 Å too (missed in [janosh/matbench-discovery#418](https://github.com/janosh/matbench-discovery/pull/418)). Their YAMLs now pin 0.03 Å. 0.03 Å reruns reproduce the stored Γ frequencies to a median 5e-6 to 8e-6 relative error (DPA, κ trace 4e-4) and 8.5e-5 (eqV2 S DeNS), against 1e-3 to 6e-3 and 41% for 0.01 Å. HIENet and ALIGNN-FF MPtrj stay at 0.01 Å (0.03 Å is off by 3.5e-3 and 3.8e-3). κ metrics don't change.
- Pending phonon submissions must record the YAML’s `displacement_distance` in the κ run-info. Legacy models without cached run-info or a recorded displacement report a skip. The site’s phonon band manifest now records the source sidecar MD5 so a stale viewer asset fails CI.
- EquiformerV3+DeNS-MP and -OAM run in the shared runners (no longer archived for discovery) from the authors' Hugging Face checkpoints pinned to revision `48620073`, in `models/equiformer_v3/fairchem-env` with their fairchem-core fork. Single points on 11 of each model's published final relaxed WBM structures reproduce their geo-opt energies to max |ΔE| 6.7e-6 (MP) and 9.5e-6 eV/atom (OAM), within the 4-decimal rounding of the published energies. The `requires_checkpoint` calculator flag, unused since, is removed.
- Model YAML `mp2020_corrected_targets: true` marks models trained on MP2020-corrected energies (set for CHGNet-0.3.0): `scripts/run_discovery.py` then uses their predicted energies as-is instead of applying the MP2020 corrections a second time. `discovery.write_discovery_artifacts` takes a required `apply_mp2020`. Published predictions are unchanged.

### Other

- `scripts/evals/geo_opt.py` loads only the DFT structures an analysis needs, inside its workers: a 1,000-structure check drops from 77 s to 20 s, and a fully cached run from 50 s and 9.1 GB to 1.7 s and 0.4 GB.
- New cost source `estimated`: the protocol's run time modeled from a timed run that deviated from it, e.g. on a shared GPU, with the measured time and deviation in a YAML comment. Same-artifact recomputes keep it over the artifact's measured cost.
- The leaderboard’s model count includes models hidden by “show only selected”. Relative speed columns use the fastest model left after selection. The MD and geometry optimization tables exclude status-only entries.
- The offline test suite no longer contacts Figshare.
- `scripts/upload_model_preds_to_figshare.py --models '!x'` excludes from the active models instead of selecting every lifecycle.
- `datasets.yml`: Alex is PBE+U (MP-compatible U values), MDR Phonon PBE is plain PBE, and MDR-MP PBE ω_q records its DFT method.
- Model YAML pins move to newer releases (24 models to `torch==2.15.0`, the ORB models to `orb-models==0.7.0`, GRACE and M3GNet as above). Artifacts made before the bump, including the 2026-12-06 harmonic sidecars, record the versions they ran with in their run-info, except worker models' (see GRACE above).
- Run-info files written before runners detected the dtype from the loaded weights ([janosh/matbench-discovery#404](https://github.com/janosh/matbench-discovery/pull/404)), including all 2026-09-05 harmonic ones, record the requested dtype (float64), not necessarily the one the model ran in: the ORB sidecars among them ran in TF32-rounded float32.
- `metrics.md.calc_vdos` raises on non-finite velocities instead of zeroing NaN components as frozen, and RDF/ADF and minimum-image steps raise on non-finite positions or cells instead of dropping them ([#432](https://github.com/janosh/matbench-discovery/pull/432))

### Migration from 1.4

- New MD submissions must record `rollout_duration_fs` for every system, including references shorter than 20 ps. To regenerate CSVs from finished trajectories, run `uv run scripts/run_md.py --model <model> --out-dir <run-dir> --rescore`. For live reuse, pass the runtime from `load_calculator(..., task="md")`. Model, checkpoint digest (when a file is available), hardware, precision and package versions must match. Use a new output directory to change them.
- Diatomic runners now replace a final prediction file only after successful scoring with `--write-yaml`. Use a separate `--out-dir` for experiments.
- Pass `r_start` to `metrics.diatomics.calc_pbe_wall_dist_mae` after the two distance and energy pairs. This is the first PBE separation within 5 eV of the energy at the largest separation.
- Runner `--dtype` and the `dtype` of `calculators.make_calculator` and `load_calculator` default to `None`, the calculator's own precision, instead of `float64`. Calculators without a dtype option (ORB, CHGNet, GRACE, ...) now reject an explicit `--dtype float64` too, which they used to accept and ignore. `calculators.DEFAULT_DTYPE` → removed.
- Discovery metrics: `metrics.discovery.wbm_uniq_proto_prevalence` and the `uniq_proto_prevalence` argument of `calc_discovery_metrics` → removed. `prepare_model_predictions` and `metrics.element_errors.load_prediction_errors` no longer round to 3 decimals, and `prepare_model_predictions` returns only the cleaned prediction Series (pass the WBM frame itself to `calc_discovery_metrics`)
- CLI: the shared `-n/--dry-run` flag → removed, since the eval and payload scripts ignored it and wrote anyway. `scripts/evals/reproducibility.py` and `scripts/upload_model_preds_to_figshare.py` define their own; the upload script no longer accepts payload flags
- MD rollouts: `md.run_nvt_md` and `md.run_nvt_md_resumable` take `params: NvtParams` (temperature, time step, thermostat, time scale, record interval, seed) and a required `n_steps`; `run_md_benchmark` takes `duration_fs` instead of `n_steps`, `time_step_fs` and `record_interval`, and `scripts/run_md.py` drops `--n-steps`, `--time-step-fs` and `--record-interval`. `md.THERMOSTAT_TIME_SCALE_FS` → `md.REFERENCE_THERMOSTATS`. Checkpoints move to schema 6 and are written every 20 frames instead of 1,000, resuming truncates the partial trajectory instead of rewriting it and raises if it lacks checkpointed frames, and a cached rollout is reused only when its run-info sidecar records the same `NvtParams` for a matching initial structure and `ase>=3.30`. MD raises on an older ASE, whose Nose-Hoover thermostat ignores the fixed center of mass and runs a 108-atom cell 0.9% too hot (MACE-SOYO pins 3.29, so it moves to the override env `models/mace_soyo/soyo-env`), and at the first non-finite energy, force, position or momentum
- `matbench_discovery.SITE_DIR` → removed. Requires `pandas>=3.1`, whose default float parser is exact, so `float_precision="round_trip"` is gone
- Module renames: `figs` → `site_payloads`, `data_figs` → `data_page_payloads`, `energy` → `formation_energy`, `structure.symmetry` → `symmetry`, `runner_cli` → `runners`, `remote.fetch` → `remote.download`; `hpc` split into `runs` and `cost`, with the Slurm submission helpers (`slurm_submit`, `SLURM_KEYS`, `SLURM_SUBMIT_KEY`, `effective_shard_args`) removed and `slurm_shard_selection` → `runs.shard_selection` ([#425](https://github.com/janosh/matbench-discovery/pull/425)). `preds` (`load_prediction_errors`, `mean_abs_error_by_element`) → `metrics.element_errors`, and per-element errors are weighted by each element's atomic fraction ([#426](https://github.com/janosh/matbench-discovery/pull/426))
- Model YAML `test_set_informed` is a list of evidence entries (`tasks`, `source`, `reason`, `url`, ...), and `datasets.yml` `test_overlap` lists the tasks a training set overlaps ([#425](https://github.com/janosh/matbench-discovery/pull/425))
- Pass the `md5` and `size` from `get_file_hash_and_size` as keyword arguments to `remote.figshare.upload_file` so Figshare verifies the content selected for publication ([#432](https://github.com/janosh/matbench-discovery/pull/432))
- Figshare uploads batch into one article per task: `remote.figshare.upload_file_if_needed` and `file_exists_with_same_hash` → removed, `publish_if_changed` publishes a draft only when its files changed ([#426](https://github.com/janosh/matbench-discovery/pull/426))
- Figshare client moves to the V3 API (`api.figshare.com/v3`, `account/items` endpoints), which Figshare requires from its Nov–Dec 2026 upgrade: create payloads nest metadata under `fields` and drop V2's `defined_type`, `tags` and `references` keys, and `categories` are `{id}` objects; build them with `remote.figshare.dataset_item_metadata` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Data loaders: `data.df_wbm` → `wbm.load_df_wbm()`, which reads the WBM summary once on first call instead of on every import; `data.load_df_wbm_with_preds` → `wbm.load_wbm_preds`; `data.MAX_E_FORM_ERROR_THRESHOLD` → `wbm.MAX_E_FORM_ERROR`, applied through the new `wbm.mask_e_form_outliers` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- `matbench_discovery.data` is split; what remains (`load_datasets`, `ase_atoms_from_zip`) is renamed `matbench_discovery.datasets` ([#428](https://github.com/janosh/matbench-discovery/pull/428)):
  - model-YAML and file-reference helpers → `matbench_discovery.model_yaml`: `FileRef`, `make_file_ref`, `merge_file_ref`, `file_ref_name`, `file_ref_url`, `iter_file_refs`, `update_yaml_file`, `file_lock`, `round_trip_yaml`, `YAML_LOCK_DIR`, `commented_map_with_units`, `task_coverage`, `FORCE_TASKS`, `kappa_sidecar_section`, `canonical_scientific_notation`, `artifact_filename`, `artifact_date_from_prefix`, `parse_artifact_filename`, `validate_artifact_path`, `ARTIFACT_SUFFIXES`, `ISO_DATE_PATTERN`, `MOYO_VERSION_PATTERN`
  - `wbm.WBM_ELEMENTAL_REF_ENERGIES` → `wbm.wbm_elemental_ref_energies()` (no MP download on import)
  - `query_mp_api`, `MP_API_URL` → `remote.mp_api`; `glob_to_df` → removed
  - `metrics.geo_opt.symprec_key` → `model_yaml.symprec_key`
- `DataFiles.all_mp_tasks` caches as `mp/2023-03-16-all-mp-tasks.zip` (was misnamed `.json.gz`; the file is a zip of task JSONs): rename an existing cached copy or it downloads again
- Downloads: `enums.resolve_verified_file` and `remote.fetch.maybe_auto_download_file` → one `remote.download.resolve_verified_file`. `enums.Files`, `enums.MetaFiles` and the `base_dir` class attributes of `Model`/`DataFiles` → removed; use `MODELS_DIR`/`DEFAULT_CACHE_DIR` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Discovery scoring: `discovery.write_discovery_metrics` → removed: `metrics.discovery.calc_discovery_metrics(df_wbm, preds)` now masks outliers in raw predictions itself (already-prepared input gives identical results) and adds each subset's `missing_preds`, and `write_metrics_to_yaml(model, metrics_by_subset)` only rounds and writes its output. `discovery.DISCOVERY_PRED_COL`/`DISCOVERY_ID_COL`/`DISCOVERY_STRUCT_COL` → `Key.e_form_pred`/`Key.mat_id`/`Key.structure` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Every task's `write_metrics_to_yaml` takes the model first and returns the YAML section it wrote: `metrics.discovery.write_all_metrics_to_yaml` → `write_metrics_to_yaml(model, metrics_by_subset)`; `metrics.geo_opt.write_metrics_to_yaml(df_geo_opt, model, symprec, path)` → `(model, df_geo_opt, path, *, symprec)`; `metrics.md`'s `pred_file_url` argument → removed. `phonons.pipeline.atomic_write_json` → `matbench_discovery.atomic_write_json`, also used for discovery and MD run-info files ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Model YAML `notes` take only `description`, `training`, `evaluation`, `reproducibility` and `limitations`; the 24 other keys in use were merged into these with their text unchanged ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Model YAML `metrics.<task>.status: complete` → removed: omit `status` for tasks with results (coverage is inferred). `status` now only marks tasks without full results (`partial`, `not_available`, `not_applicable`, `pending`) and always needs a non-empty `reason`. Only `partial` may sit beside results, and `reason` needs a `status`
- Training configs in one-file folders moved up to `<family>/<model_key>[-<dataset>]-train-config.yaml` (SevenNet, NequIP, Allegro) and `<family>/<name>.patch` (ALIGNN, ALIGNN-FF) ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Dependencies: `pymatviz[export]==0.18.0` → `pymatviz==0.18.0` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Calculators: `load_calculator` → `make_calculator`, and `load_calculator_with_runtime` → `load_calculator`. Checkpoints cache under `model-checkpoints/` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Runner APIs take `model: Model` (or `"emt"`) instead of a key string; `model_key` always means the hyphenated YAML key (`Model.<x>.key`). `resolve_calculator(ref, task=...)` requires `task`. Discovery shards (`DISCOVERY_SHARD_SCHEMA_VERSION` 3) and phonon run manifests (`PHONON_MANIFEST_SCHEMA_VERSION` 6) store the YAML key and reject older files: merge unfinished runs before updating ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Model YAML `hyperparams.evaluation.{max_force,max_steps,struct_optimizer,cell_filter}` → `hyperparams.evaluation.geo_opt`, now required for every current model that relaxes structures. Unknown keys under `hyperparams.evaluation` fail validation ([#435](https://github.com/janosh/matbench-discovery/pull/435))
- Model YAML `hyperparams.architecture` and `hyperparams.training` take only a fixed set of keys, with compact values checked by pattern: `lmax`/`max_ell`/`sph_harmonics_l_max` → `l_max`, `n_radial_bessel_basis: 8` → `radial_basis: 8 Bessel`, `initial_learning_rate` → `learning_rate`, `weight_decay: 0.001` → `optimizer: AdamW(weight_decay=0.001)`, `clip_grad_norm: 10` → `gradient_clip: 10 norm`. Model-specific settings moved unchanged to `upstream_config`. Corrected against source code, papers or training configs: learning rate schedule of SevenNet-MF-ompa, epochs of SevenNet-Omni-i12 and Nequix-MP-1-PFT, stress weights of NequIP and Allegro, radial basis and parameter count of Orb-v2, node width and loss of Orb-v3, global batch sizes of MACE-SOYO and HIENet, force losses of eqV2 and DPA-4.0.1, pre-training of DPA-3.1-3M-FT, cutoff and training set of MEGNet, and training targets of GRACE and GNoME ([#435](https://github.com/janosh/matbench-discovery/pull/435))
- Models can relax WBM structures with their own procedure in the shared discovery runner: `struct_optimizer: custom` in the YAML and a `relax(atoms)` method on the calculator ([#435](https://github.com/janosh/matbench-discovery/pull/435))
- Leaderboards mark models that never answered `test_set_informed` with ?. No mark now means the authors state that no test set informed the model ([#435](https://github.com/janosh/matbench-discovery/pull/435))
- Relaxation and phonon settings use code-agnostic names and the phonons task name: model YAML `hyperparams.evaluation.kappa` → `evaluation.phonons`, and its keys `force_max`/`ase_filter` → `max_force`/`cell_filter`, matching discovery; `KappaSettings` → `PhononSettings`, `KappaRunManifest` → `PhononRunManifest`, `KAPPA_MANIFEST_*` → `PHONON_MANIFEST_*`, `{build,ensure,read}_kappa_manifest` → `*_phonon_manifest`, `get_kappa_adapter` → `get_phonon_adapter` and `{Standard,EquFlash,Fairchem,Pet}KappaAdapter` → `*PhononAdapter`; the module `ase_relax` → `relaxation`; `struct_optimizer` accepts `FIRE`, `BFGS`, `LBFGS` and `GOQN` (now a schema enum); `ase_optimizer` → `struct_optimizer` in `RelaxationSettings`, `PhononSettings`, model YAML `evaluation` blocks and the `run_discovery.py` flag (`--ase-optimizer` → `--struct-optimizer`). The schema's `cell_filter` enums are the `relaxation.CELL_FILTERS` names (`FrechetCellFilter`, `ExpCellFilter`) or `none`/`null` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Phonon helpers `calculate_*` → `calc_*`: `calc_conductivity`, `calc_fc2_set`, `calc_fc3_set`, `calc_kappa_for_structure`, `calc_kappa_avg`, `should_calc_conductivity`; adapter methods `calc_fc2`/`calc_fc3`; `get_fc2_and_freqs` → `calc_fc2_and_freqs` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Other verb_noun renames:
  - metrics: `evaluate_kappa_predictions` → `calc_kappa_metrics`; `calc_kappa_metrics_from_dfs` → `calc_kappa_metrics_per_material`; `calc_kappa_srme_dataframes` → `calc_kappa_srme_per_material`; `get_trajectory_pressures` → `calc_pressures`; `make_block` → `make_verdict_block`; `preds.derive_element_data` → `metrics.element_errors.load_hull_dist_preds`
  - structures and trajectories: `diatomics.calc_diatomic_curve` → `calc_diatomic_curves`; `get_sym_info_from_structs` → `analyze_symmetry`; `unique_wbm_prototypes` → `is_unique_wbm_prototype`; `Trajectory.write_to_h5_group`/`read_from_h5_group` → `to_h5_group`/`from_h5_group`; `ase_relax.canonical_filter_name` → removed
  - runs and I/O: `cli.is_full_model_run` → `payload_target_models`; `cli.complete_models` → `selected_discovery_models`; `runner_cli.dependency_run_args` → `runners.isolated_run_args`; `remote.figshare.get_existing_files` → `article_files_by_name`; `calculators.resolve_calculator_key` → `resolve_calculator`; `data.load_discovery_predictions` → removed
  - data-page payloads: `build_arity_hist_payload` → `build_arity_hist`; `build_mp_trj_hist_payload` → `build_mp_trj_hist`; `build_route_element_counts` → `build_dataset_element_counts`; `build_element_counts_payload` → `build_mp_vs_wbm_element_counts` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Script CLI: the lazily parsed module attribute `cli.cli_args` → removed. Scripts call `cli_args = parse_cli_args()` once (after adding their own argument groups), `selected_discovery_models(cli_args)` takes the parsed args, and `site_payloads.write_site_payload(name, payload, *, target_models)` takes the models to update (`None` for the full roster, as returned by `cli.payload_target_models(cli_args)`) ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Eval scripts: with no `--models`, `scripts/evals/{discovery,phonons,md,diatomics,geo_opt}.py` score every non-pending model via `cli.eval_models`, superseded ones included, so their published metrics stay current; named models are scored whatever their lifecycle (the discovery eval used to exit 1 for non-active ones), and `--full-roster` is rejected
- Scripts: `scripts/run_kappa.py` → `scripts/run_phonons.py`; `scripts/evals/kappa.py` → `evals/phonons.py`; `scripts/evals/diatomic_metrics.py` → `evals/diatomics.py`; `scripts/analyze_geo_opt.py` → `evals/geo_opt.py` (the old `evals/geo_opt.py` payload writer → `site_payloads/geo_opt_symmetry_rmsd.py`); `scripts/model_figs/` → `scripts/site_payloads/`, with `export_data_fig_payloads.py` → `site_payloads/data_page.py` ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Model uv envs: `deepmd/dpa41-env` → `deepmd/deepmd-env` (project `matbench-discovery-deepmd`) and `equflash/kappa-env` → `equflash/equflash-env` (project `matbench-discovery-equflash`) ([#428](https://github.com/janosh/matbench-discovery/pull/428))
- Dev tooling: typos replaces codespell and rumdl replaces markdownlint; paper figures the manuscript doesn't include are no longer generated ([#428](https://github.com/janosh/matbench-discovery/pull/428))

## [v1.4.0](https://github.com/janosh/matbench-discovery/compare/v1.3.1...v1.4.0)

> 30 November 2026

Since v1.3.1 the benchmark has grown from crystal-stability classification into five tasks: discovery, geometry optimization, phonon κ_SRME, finite-temperature MD and diatomics, combined into the CPS, CMDS and CDS scores. The leaderboard has 51 new models, and the package needs Python 3.14.

### Migration to 1.4

- Python `>=3.11` → `>=3.14` ([#385](https://github.com/janosh/matbench-discovery/pull/385))
- Model files: everything in `models/<family>/` (YAMLs, readmes, envs, training scripts) moved into the package at `matbench_discovery/models/<family>/`, so `pip install matbench-discovery` ships the full `Model` registry. Prediction artifacts moved from the repo to the cache dir, `$MBD_CACHE_DIR/models/<family>/<model_key>/` (YAML artifact names are unchanged), resolved with `artifact_path(name)` / `artifact_name(path)`. Shared runners moved to `scripts/run_<task>.py`. Existing clones move old artifacts once with `rsync -a --remove-source-files models/ "${MBD_CACHE_DIR:-$HOME/.cache/matbench-discovery}/models/"` ([#423](https://github.com/janosh/matbench-discovery/pull/423))
- WBM reference energies were recomputed with current pymatgen `MaterialsProject2020Compatibility()` defaults (anion corrections now need oxidation state ≤ −1). `DataFiles.wbm_summary` → `2026-11-19-wbm-summary.csv.gz`: 3,044 corrections differ and 605 stability labels flipped, moving each model's F1 by ≤ 0.006. The old file is `DataFiles.wbm_summary_2023`, and `DataFiles.mp_patched_phase_diagram` is removed. Submitters must apply the current MP2020 corrections ([#418](https://github.com/janosh/matbench-discovery/pull/418))
- Geo-opt headline metric: mean RMSD → `metrics.geo_opt.rmsd_auc`, the mean over all 256,963 WBM structures of `max(1 - rmsd/0.05, 0)`, where missing or unmatched structures score 0. The per-symprec `rmsd` YAML keys are removed, and the CPS RMSD term uses `rmsd_auc` (rankings: Kendall τ 0.995) ([#418](https://github.com/janosh/matbench-discovery/pull/418))
- Discovery subsets: `TestSubset.ten_k_most_stable` and the YAML `most_stable_10k` block → removed; `TestSubset.full` → `full_test_set`; `"uniq_protos"` → `"unique_prototypes"` ([#152](https://github.com/janosh/matbench-discovery/pull/152), [#160](https://github.com/janosh/matbench-discovery/pull/160), [#384](https://github.com/janosh/matbench-discovery/pull/384))
- `stable_metrics()` keys `TPR`/`FPR`/`TNR`/`FNR` → removed (use `Recall` or derive them from `TP`/`FP`/`TN`/`FN`); the `fillna` keyword of `stable_metrics`/`classify_stable` → removed, and missing predictions always count as unstable ([#384](https://github.com/janosh/matbench-discovery/pull/384), [#423](https://github.com/janosh/matbench-discovery/pull/423))
- `from matbench_discovery.preds import Model` → `from matbench_discovery.enums import Model`. Members are built from model YAMLs and named after `model_key` (`Model.mace` → `Model.mace_mp_0`, `Model.chgnet` → `Model.chgnet_0_3_0`); resolve names with `Model.from_ref("mace-mp-0")`. `Model.<x>.path` → `Model.<x>.discovery_path`; `Model.label_map` → removed ([#152](https://github.com/janosh/matbench-discovery/pull/152), [#203](https://github.com/janosh/matbench-discovery/pull/203), [#409](https://github.com/janosh/matbench-discovery/pull/409))
- `preds.load_df_wbm_with_preds` → `data.load_df_wbm_with_preds`. Prediction columns are keyed by `model_key`; `models=None` means active models, and an empty sequence loads none ([#152](https://github.com/janosh/matbench-discovery/pull/152), [#378](https://github.com/janosh/matbench-discovery/pull/378), [#390](https://github.com/janosh/matbench-discovery/pull/390))
- Import-time frames in `matbench_discovery.preds` (`df_preds`, `df_metrics`, `df_metrics_10k`, `df_metrics_uniq_protos`, `df_each_pred`, `df_each_err`) → removed. Use `data.load_df_wbm_with_preds()`, `preds.load_prediction_errors(models)` and `Model.<x>.metrics` ([#203](https://github.com/janosh/matbench-discovery/pull/203), [#374](https://github.com/janosh/matbench-discovery/pull/374), [#380](https://github.com/janosh/matbench-discovery/pull/380))
- Module moves: `metrics` → `metrics.discovery` ([#157](https://github.com/janosh/matbench-discovery/pull/157)); `slurm` → `hpc` ([#194](https://github.com/janosh/matbench-discovery/pull/194)); `Files`/`DataFiles` → `enums` ([#203](https://github.com/janosh/matbench-discovery/pull/203)); `data.download_file` → `remote.fetch.download_file` ([`a23461fe`](https://github.com/janosh/matbench-discovery/commit/a23461fe)); `matbench_discovery.models` (`MODEL_METADATA`, `MODEL_DIRS`) → removed, use `Model.<x>.metadata` ([#373](https://github.com/janosh/matbench-discovery/pull/373)); `structure.perturb_structure` → moved into `models/cgcnn/train_cgcnn.py` ([`8c8744e8`](https://github.com/janosh/matbench-discovery/commit/8c8744e8))
- `matbench_discovery.plots` → removed with no replacement in the package; `plotly` and `wandb` are no longer dependencies ([#374](https://github.com/janosh/matbench-discovery/pull/374), [#377](https://github.com/janosh/matbench-discovery/pull/377))
- `MbdKey` plus `pymatviz.enums.Key` → one `matbench_discovery.enums.Key`; `MbdKey.openness`, `each_mean_models`, `each_err_models` and `model_std_each` → removed ([#420](https://github.com/janosh/matbench-discovery/pull/420), [#423](https://github.com/janosh/matbench-discovery/pull/423))
- WBM summary columns `wyckoff_spglib[_initial_structure]` → `protostructure_spglib[_initial_structure]`; `MbdKey.init_wyckoff` → `Key.init_protostructure_spglib` ([#326](https://github.com/janosh/matbench-discovery/pull/326))
- `get_e_form_per_atom(entry)` → `calc_energy_from_e_refs(entry, ref_energies=...)`, and `ref_energies` is required ([#374](https://github.com/janosh/matbench-discovery/pull/374))
- Data cache: the repo-local `data/` dir and `DATA_DIR` → `~/.cache/matbench-discovery`. To move an existing clone's files: `mv data/{mp,wbm,md,md-checkpoints,phonons} ~/.cache/matbench-discovery/` ([#412](https://github.com/janosh/matbench-discovery/pull/412)). The env var `MATBENCH_DISCOVERY_CACHE_DIR` → `MBD_CACHE_DIR` ([#201](https://github.com/janosh/matbench-discovery/pull/201)); `str(DataFiles.x)` returns the member name, so use `DataFiles.x.path` ([#204](https://github.com/janosh/matbench-discovery/pull/204))
- `DataFiles`: `mp_trj` → `mp_trj_original`; `wbm_cses_plus_init_structs`, `alignn_checkpoint` and `mp_patched_phase_diagram` → removed ([#203](https://github.com/janosh/matbench-discovery/pull/203), [#231](https://github.com/janosh/matbench-discovery/pull/231), [#238](https://github.com/janosh/matbench-discovery/pull/238), [#383](https://github.com/janosh/matbench-discovery/pull/383), [#418](https://github.com/janosh/matbench-discovery/pull/418))
- Install extras `running-models`, `3d-structures`, `make-wbm-umap` and `fetch-wbm-data` → removed. phonopy, phono3py, seekpath and `moyopy==0.22.0` are now core dependencies ([#325](https://github.com/janosh/matbench-discovery/pull/325), [#359](https://github.com/janosh/matbench-discovery/pull/359), [#418](https://github.com/janosh/matbench-discovery/pull/418))
- Per-model `models/<arch>/test_<model>.py` scripts → `uv run scripts/run_discovery.py --model <model_key>` and `scripts/run_kappa.py`; the runner flags `--pred-file`, `--geo-opt-file`, `--dataset` and `--dry-run-size` → removed ([#194](https://github.com/janosh/matbench-discovery/pull/194), [#375](https://github.com/janosh/matbench-discovery/pull/375), [#376](https://github.com/janosh/matbench-discovery/pull/376), [#423](https://github.com/janosh/matbench-discovery/pull/423))
- Model YAML schema ([#378](https://github.com/janosh/matbench-discovery/pull/378), [#409](https://github.com/janosh/matbench-discovery/pull/409)):
  - `date_added`/`date_published` → `dates: {benchmark_added, paper_published}`
  - `requirements` → `environment: {dependencies, python_version}`
  - `training_set` → `training_sets: [<datasets.yml key>]`
  - `model_type` → `architecture_types`
  - `status` → `lifecycle` (new submissions start as `pending`)
  - pred-file strings → FileRef `{name, url, size, md5}`
  - `pred_col` → removed (prediction CSVs need an `e_form_per_atom` column)
  - flat `hyperparams` → nested `evaluation`/`architecture`/`training`
  - `trained_for_benchmark` → removed
- New required model YAML fields:
  - kebab-case `model_key` ([#332](https://github.com/janosh/matbench-discovery/pull/332))
  - `license` and `checkpoint_url` ([#242](https://github.com/janosh/matbench-discovery/pull/242))
  - a first-author `email` ([#423](https://github.com/janosh/matbench-discovery/pull/423))
  - `targets` → `EF_G`/`EF_D`/`EFS_G`/`EFS_D`/`EFS_GM`/`EFS_DM`, i.e. gradient-based vs direct forces ([#149](https://github.com/janosh/matbench-discovery/pull/149), [#154](https://github.com/janosh/matbench-discovery/pull/154))
- κ protocol: the default `displacement_distance` changes from 0.01 Å to 0.03 Å to match PhononDB-PBE, and model YAMLs must set it explicitly. `save_forces` defaults to `True`. Force sets move from `{stem}-forces.json.gz` to HDF5 `{stem}-forces.h5`, loaded with `phonons.force_sets.load_phono3py` ([#412](https://github.com/janosh/matbench-discovery/pull/412), [#418](https://github.com/janosh/matbench-discovery/pull/418))
- `data/training-sets.yml` → `matbench_discovery/datasets.yml` (shipped in the wheel, read with `data.load_datasets()`) ([#241](https://github.com/janosh/matbench-discovery/pull/241), [#412](https://github.com/janosh/matbench-discovery/pull/412))

### 🚀 New Features

- **Thermal conductivity task**: κ_SRME on 103 PhononDB materials ([#150](https://github.com/janosh/matbench-discovery/pull/150), [#196](https://github.com/janosh/matbench-discovery/pull/196), [#199](https://github.com/janosh/matbench-discovery/pull/199)), plus signed κ bias, failure rate, imaginary-mode rate and phonon-spectrum W₁ diagnostics ([#380](https://github.com/janosh/matbench-discovery/pull/380))
- **Geometry optimization task**: RMSD and symmetry retention of ML-relaxed WBM structures vs DFT ([#152](https://github.com/janosh/matbench-discovery/pull/152), [#157](https://github.com/janosh/matbench-discovery/pull/157), [#167](https://github.com/janosh/matbench-discovery/pull/167)), with symmetry from `moyopy` instead of `spglib` ([#173](https://github.com/janosh/matbench-discovery/pull/173)), per-model analysis files ([#197](https://github.com/janosh/matbench-discovery/pull/197)), JSON Lines relaxed structures for partial loading ([#231](https://github.com/janosh/matbench-discovery/pull/231)) and leaderboard column groups and units ([#317](https://github.com/janosh/matbench-discovery/pull/317))
- **Diatomics task**: energy and force metrics for diatomic curves ([#207](https://github.com/janosh/matbench-discovery/pull/207)), a task page with interactive curves ([#211](https://github.com/janosh/matbench-discovery/pull/211)), a resumable runner with PBE-referenced metrics ([#352](https://github.com/janosh/matbench-discovery/pull/352)), exclusion markers ([#361](https://github.com/janosh/matbench-discovery/pull/361)) and a TMI page for DFT magnetic moments ([#372](https://github.com/janosh/matbench-discovery/pull/372))
- **Finite-temperature MD task**: 20 ps NVT trajectories scored against ab-initio MD on RDF, ADF, vDOS and pressure errors, with `scripts/run_md.py` ([#344](https://github.com/janosh/matbench-discovery/pull/344)), label-free DynaMat v1.0 references ([#363](https://github.com/janosh/matbench-discovery/pull/363)) and an arXiv link ([#370](https://github.com/janosh/matbench-discovery/pull/370))
- **Combined scores**: CPS (F1, κ_SRME and RMSD, with weights set by dragging a radar chart) is the default leaderboard sort ([#223](https://github.com/janosh/matbench-discovery/pull/223), [#247](https://github.com/janosh/matbench-discovery/pull/247)); CMDS for MD ([#344](https://github.com/janosh/matbench-discovery/pull/344), [#363](https://github.com/janosh/matbench-discovery/pull/363)) and a runtime-aware CDS for diatomics ([#369](https://github.com/janosh/matbench-discovery/pull/369))
- **Task pages**: discovery and phonon pages with metrics-over-time plots ([#200](https://github.com/janosh/matbench-discovery/pull/200), [#205](https://github.com/janosh/matbench-discovery/pull/205)), task-specific cohorts, metrics and sorts ([#373](https://github.com/janosh/matbench-discovery/pull/373)), runtime-vs-score Pareto plots ([#370](https://github.com/janosh/matbench-discovery/pull/370)) and runtime and memory provenance ([#369](https://github.com/janosh/matbench-discovery/pull/369))
- **Model comparison**: side-by-side dialog with rank badges and a cost-vs-accuracy plot, opened from table rows, a selection tray or model pages and shareable via `compare=` URLs ([#392](https://github.com/janosh/matbench-discovery/pull/392))
- **Leaderboard table**: a dynamic Svelte table replaces the pandas-generated HTML ([#156](https://github.com/janosh/matbench-discovery/pull/156)), with column tooltips ([#143](https://github.com/janosh/matbench-discovery/pull/143)), direct vs conservative force markers ([#149](https://github.com/janosh/matbench-discovery/pull/149)), non-compliant models shown by default ([#233](https://github.com/janosh/matbench-discovery/pull/233)), drag-to-reorder columns ([#289](https://github.com/janosh/matbench-discovery/pull/289)), geo-opt protocol columns ([#290](https://github.com/janosh/matbench-discovery/pull/290)) and a hull construction note ([#296](https://github.com/janosh/matbench-discovery/pull/296)); the landing table shows its top 25 rows behind an animated expand toggle ([#423](https://github.com/janosh/matbench-discovery/pull/423))
- **Shareable URL state**: table sort and filters ([#300](https://github.com/janosh/matbench-discovery/pull/300)), task-page controls ([#354](https://github.com/janosh/matbench-discovery/pull/354), [#373](https://github.com/janosh/matbench-discovery/pull/373)) and saved filter presets ([#372](https://github.com/janosh/matbench-discovery/pull/372))
- **Table exports**: client-side SVG and PNG ([#229](https://github.com/janosh/matbench-discovery/pull/229)), CSV and Excel ([#262](https://github.com/janosh/matbench-discovery/pull/262))
- **Interactive parity plots**: about 120 static SVGs replaced by energy and κ parity plots with click-to-inspect structures and phonon DOS ([#329](https://github.com/janosh/matbench-discovery/pull/329), [#330](https://github.com/janosh/matbench-discovery/pull/330), [#340](https://github.com/janosh/matbench-discovery/pull/340))
- **Client-rendered figures**: Plotly figures replaced by JSON payloads rendered with MatterViz ([#333](https://github.com/janosh/matbench-discovery/pull/333)), stored as JSONL so model submissions merge cleanly ([#346](https://github.com/janosh/matbench-discovery/pull/346))
- **Landing-page plots**: metrics over time ([#239](https://github.com/janosh/matbench-discovery/pull/239)), metrics vs model size ([#241](https://github.com/janosh/matbench-discovery/pull/241)), a dynamic scatter with selectable axes ([#249](https://github.com/janosh/matbench-discovery/pull/249)) and GitHub activity of MLIP repos ([#290](https://github.com/janosh/matbench-discovery/pull/290), [#316](https://github.com/janosh/matbench-discovery/pull/316))
- **Site theme, feed and search**: light mode and theme toggle ([#278](https://github.com/janosh/matbench-discovery/pull/278)), RSS feed ([#246](https://github.com/janosh/matbench-discovery/pull/246)), Pagefind full-text search ([#422](https://github.com/janosh/matbench-discovery/pull/422))
- **Model metadata**: checkpoint URLs and training cost ([#238](https://github.com/janosh/matbench-discovery/pull/238)), code and checkpoint licenses ([#242](https://github.com/janosh/matbench-discovery/pull/242)), cell filter in hyperparameters ([#219](https://github.com/janosh/matbench-discovery/pull/219)), training-set download URLs and openness checks ([#195](https://github.com/janosh/matbench-discovery/pull/195))
- **Figshare archive**: relaxed structures and predictions for every model on Figshare, linked from the table ([#190](https://github.com/janosh/matbench-discovery/pull/190), [#197](https://github.com/janosh/matbench-discovery/pull/197), [#228](https://github.com/janosh/matbench-discovery/pull/228), [#201](https://github.com/janosh/matbench-discovery/pull/201)), all in the project's own articles ([#422](https://github.com/janosh/matbench-discovery/pull/422))
- **Prototype labeling**: `moyopy`-based AFLOW-style protostructure labels replace `aviary`'s ([#198](https://github.com/janosh/matbench-discovery/pull/198), [#326](https://github.com/janosh/matbench-discovery/pull/326))
- **Datasets**: WBM in the dataset catalog ([#277](https://github.com/janosh/matbench-discovery/pull/277)); 46 datasets in a searchable `/data/sets` explorer ([#396](https://github.com/janosh/matbench-discovery/pull/396))
- **Checksum verification**: downloads are hashed while streaming, and files whose MD5 mismatches are discarded ([#359](https://github.com/janosh/matbench-discovery/pull/359))
- **Shared task runners**: one resumable runner per task replaces the per-model scripts: discovery ([#375](https://github.com/janosh/matbench-discovery/pull/375)), κ ([#376](https://github.com/janosh/matbench-discovery/pull/376)), diatomics ([#352](https://github.com/janosh/matbench-discovery/pull/352)) and MD ([#344](https://github.com/janosh/matbench-discovery/pull/344)), with shared flags ([#388](https://github.com/janosh/matbench-discovery/pull/388))
- **Model ingestion**: the `scripts/ingest_model.py` pipeline ([#311](https://github.com/janosh/matbench-discovery/pull/311), [#335](https://github.com/janosh/matbench-discovery/pull/335)), single-model payload merges ([#345](https://github.com/janosh/matbench-discovery/pull/345)), and a `Model` enum built from YAMLs with `lifecycle: pending` for new submissions ([#328](https://github.com/janosh/matbench-discovery/pull/328), [#409](https://github.com/janosh/matbench-discovery/pull/409))
- **Python package and tooling**: `cli.py` ([#203](https://github.com/janosh/matbench-discovery/pull/203)), `calc_energy_from_e_refs` ([#151](https://github.com/janosh/matbench-discovery/pull/151)), `slurm_submit(submit_as_temp_file=True)` ([#140](https://github.com/janosh/matbench-discovery/pull/140)) and an API docs page covering 40 modules ([#388](https://github.com/janosh/matbench-discovery/pull/388))

### 🐛 Bug Fixes

- **Geo-opt RMSD**: `StructureMatcher(stol=1.0, scale=False)`, and unmatched structures count as RMSD 1.0 instead of being dropped ([#231](https://github.com/janosh/matbench-discovery/pull/231)); recomputed for all models (e.g. 0.0227 → 0.1067) ([#245](https://github.com/janosh/matbench-discovery/pull/245))
- **CPS RMSD baseline**: was 0.3 Å instead of 0.03 Å ([#225](https://github.com/janosh/matbench-discovery/pull/225)); now uses the displayed `symprec=1e-2` ([#334](https://github.com/janosh/matbench-discovery/pull/334))
- **Symmetry analysis**: Niggli edge cases crashed `moyopy` ([#183](https://github.com/janosh/matbench-discovery/pull/183)); symmetry fractions now count only valid results ([#235](https://github.com/janosh/matbench-discovery/pull/235)); Sankey diagrams no longer mix `symprec` values ([#253](https://github.com/janosh/matbench-discovery/pull/253))
- **Training scripts**: `target_col` was `form_energy` instead of `formation_energy_per_atom` ([#265](https://github.com/janosh/matbench-discovery/pull/265)); `compile_wbm_test_set.py` crashed with `UndefinedVariableError` ([#181](https://github.com/janosh/matbench-discovery/pull/181))
- **κ loading**: a missing `conductivity_skipped` read as NaN, discarded every material and gave κ_SRME 2.0 instead of 0.766; no published model was affected ([#401](https://github.com/janosh/matbench-discovery/pull/401))
- **M3GNet**: κ, diatomics and MD rerun with the original TensorFlow model, because matgl's DGL port had wrong three-body bond indices; 425 discovery relaxations rerun ([#422](https://github.com/janosh/matbench-discovery/pull/422))
- **Cached downloads**: interrupted downloads no longer corrupt the cache, thanks to atomic moves ([#327](https://github.com/janosh/matbench-discovery/pull/327)); Figshare retries 5xx errors and dropped connections ([#401](https://github.com/janosh/matbench-discovery/pull/401))
- **Data file checksums**: 3 stale and 2 empty MD5s in `data-files.yml` ([#359](https://github.com/janosh/matbench-discovery/pull/359)); an unpublished Figshare article returned "Insufficient permissions" ([#237](https://github.com/janosh/matbench-discovery/pull/237))
- **Discovery plots**: cumulative curves now include their final point ([#153](https://github.com/janosh/matbench-discovery/pull/153)); rolling-accuracy binning, PR-curve positive class and rolling-MAE counts fixed ([#334](https://github.com/janosh/matbench-discovery/pull/334)); wrong EquFlash parity metrics from a `pymatviz` 0.17.1 bug ([#295](https://github.com/janosh/matbench-discovery/pull/295))
- **Diatomics metrics**: `calc_conservation_deviation` returned `mean(|dE/dr|)` for any input ([#334](https://github.com/janosh/matbench-discovery/pull/334)); PBE metrics are now gated on reference quality ([#361](https://github.com/janosh/matbench-discovery/pull/361)); corrected reference data ([#369](https://github.com/janosh/matbench-discovery/pull/369))
- **Site**: sorting by model name ([#244](https://github.com/janosh/matbench-discovery/pull/244)); model notes converted to HTML twice ([#159](https://github.com/janosh/matbench-discovery/pull/159)); `0`/`false` shown as `n/a` ([#319](https://github.com/janosh/matbench-discovery/pull/319)); RSS filter, model-page and column-order crashes ([#334](https://github.com/janosh/matbench-discovery/pull/334)); `/data/wbm` crash on `null` histogram bins ([#415](https://github.com/janosh/matbench-discovery/pull/415))
- **Table exports**: "Table element not found" ([#262](https://github.com/janosh/matbench-discovery/pull/262)); wrong cells dropped with several filters ([#319](https://github.com/janosh/matbench-discovery/pull/319))
- **Evaluation scripts**: `geo_opt.py` crashed in Kaleido ([#345](https://github.com/janosh/matbench-discovery/pull/345)); `discovery.py` swallowed errors and always exited 0 ([#388](https://github.com/janosh/matbench-discovery/pull/388)); the open-data check never fired ([#415](https://github.com/janosh/matbench-discovery/pull/415))

### 🧪 New Models

51 new models (renames of existing ones excluded; 13 more were added and later superseded):

- AlchemBERT; ALIGNN-FF MPtrj; Allegro-MP-L and Allegro-OAM-L; AlphaNet-v1-OAM; BAM-MP-DeNS; BAM-V2-Athena-OAM
- DPA-4.0.1-Pro-MPtrj, DPA-4.1-Air-OAM, DPA-4.1C-Air-OAM, DPA-4.1-Max-OAM and DPA-4.1-Max-OAM-PFT
- EMA-GNN; Eqnorm MPtrj; EquFlash and EquFlashV2; EquiformerV3+DeNS-MP and -OAM; eqV2 M and eqV2 S DeNS; eSEN-30M-MP and -OAM; ESNet
- GRACE-1L-OAM, GRACE-2L-MPtrj, GRACE-2L-OAM, GRACE-2L-OAM-L and GRACE-3L-OAM-L; HIENet; ILMlip-S/XL/XXL-OAM-mpa
- MACE-MPA-0, MACE-SOYO-MPtrj and MACE-SOYO-OAM; MatRIS-10M-MP and -OAM; Mena-LAM-6; Möbius OAM
- Nequip-MP-L, Nequip-OAM-L and Nequip-OAM-XL; Nequix MP and Nequix MP PFT; ORB v3; PET-OAM-XL; Prophet-OAME-MBD
- SevenNet-l3i5 and SevenNet-Omni-i12; TACE-OAM-L; TECE-OAM-RRA-1.0
- Renamed: MACE → MACE-MP-0, SevenNet → SevenNet-0, ORB → ORB v2, ORB MPtrj → ORB v2 MPtrj, MatterSim → MatterSim v1 5M, GNoME → NequIP-GNoME

## [v1.3.1](https://github.com/janosh/matbench-discovery/compare/v1.3.0...v1.3.1)

> 11 September 2024

- Fix model detail pages for models with array of training sets and non-string notes in YAML metadata [`#138`](https://github.com/janosh/matbench-discovery/pull/138)
- Move element-projected convex hull distance errors to model detail pages [`#137`](https://github.com/janosh/matbench-discovery/pull/137)
- Show single-model energy parity plots on model detail pages [`#136`](https://github.com/janosh/matbench-discovery/pull/136)
- fix pkg unnecessarily pinning numpy&gt;2 [`8eb916b`](https://github.com/janosh/matbench-discovery/commit/8eb916b73e36417b23dbf925452a696b9c32c1c0)
- fix errors in eda_wbm.py [`c1f34da`](https://github.com/janosh/matbench-discovery/commit/c1f34dac228ef7f0da7598e99fe9be6db36198f5)
- fix /data page MP/WBM element count ptable heatmaps [`1ebad52`](https://github.com/janosh/matbench-discovery/commit/1ebad52cff8e80febf7beadb1fe210b7741802b5)

## [v1.3.0](https://github.com/janosh/matbench-discovery/compare/v1.2.0...v1.3.0)

> 6 September 2024

- Add metrics table download buttons [`#135`](https://github.com/janosh/matbench-discovery/pull/135)
- Restore MPtrj EDA to working order [`#130`](https://github.com/janosh/matbench-discovery/pull/130)
- Refactor model preds loading to use new required `pred_col` key in YAML metadata files [`#134`](https://github.com/janosh/matbench-discovery/pull/134)
- Orb models [`#133`](https://github.com/janosh/matbench-discovery/pull/133)
- Allow multiple training sets per model in YAML metadata [`#132`](https://github.com/janosh/matbench-discovery/pull/132)
- Correct batch_size of SevenNet-0 [`#129`](https://github.com/janosh/matbench-discovery/pull/129)
- Test more plotting scripts in CI [`#127`](https://github.com/janosh/matbench-discovery/pull/127)
- Add individual model detail pages [`#126`](https://github.com/janosh/matbench-discovery/pull/126)
- Working save trajectory code with energies also being saved for test mace. [`#123`](https://github.com/janosh/matbench-discovery/pull/123)
- Type hint optimizer and filter in `test_mace` and `test_7net` correctly, fix pickled `PatchedPhaseDiagram` and `compile_wbm_test_set.py` [`#122`](https://github.com/janosh/matbench-discovery/pull/122)
- `data.py` add `ase_atoms_(to|from)_zip` [`#120`](https://github.com/janosh/matbench-discovery/pull/120)
- Test `mace_mp_0b` [`#119`](https://github.com/janosh/matbench-discovery/pull/119)
- Update the function names for wren utils given breaking changes in Aviary [`#117`](https://github.com/janosh/matbench-discovery/pull/117)
- Update table caption for landing page [`#116`](https://github.com/janosh/matbench-discovery/pull/116)
- Add `n_estimators` to `model_metadata.yml` [`#115`](https://github.com/janosh/matbench-discovery/pull/115)
- Refactor `Files`, `DataFiles` and `PredFiles` to be `StrEnums` [`#114`](https://github.com/janosh/matbench-discovery/pull/114)
- Type hint optimizer and filter in `test_mace` and `test_7net` correctly, fix pickled `PatchedPhaseDiagram` and `compile_wbm_test_set.py` (#122) [`#121`](https://github.com/janosh/matbench-discovery/issues/121)
- fix site build error [`4d3d33f`](https://github.com/janosh/matbench-discovery/commit/4d3d33f63a963f0d54f5538af04dd74866456c8f)
- fix metrics table proprietary models toggle [`69f25b4`](https://github.com/janosh/matbench-discovery/commit/69f25b43e194f04d34b1f6dd854856fa6859d2b0)
- access pymatviz.io.save_fig from namespace [`db20338`](https://github.com/janosh/matbench-discovery/commit/db20338d3cdbaa72e81170c5060be5384131a23d)
- add data-sort-value attr to metrics table cells in "model params" and [`c989f48`](https://github.com/janosh/matbench-discovery/commit/c989f488a2fcf637b63aa4077372958596a3c5e4)
- fix typos, bump min pymatviz==0.10.1, bump ruff and fix errors [`442abf9`](https://github.com/janosh/matbench-discovery/commit/442abf91b05b318c9fd2b46e6a837e3cace7f87d)
- fix ModelCard not handling multiple training sets correctly [`a2e4c94`](https://github.com/janosh/matbench-discovery/commit/a2e4c946e0715f91c2328b794c829b0934b08eb8)

## [v1.2.0](https://github.com/janosh/matbench-discovery/compare/v1.1.2...v1.2.0)

> 15 July 2024

- add SevenNet to Matbench Discovery leaderboard [`#112`](https://github.com/janosh/matbench-discovery/pull/112)
- Update mace description [`#113`](https://github.com/janosh/matbench-discovery/pull/113)
- Add new `/models/mace` page with formation energy and raw energy parity plots [`#111`](https://github.com/janosh/matbench-discovery/pull/111)
- Migrate `Key` enum to use `pymatviz.enums.Key` [`#110`](https://github.com/janosh/matbench-discovery/pull/110)
- Add MatterSim predictions [`#104`](https://github.com/janosh/matbench-discovery/pull/104)
- fix: CHGNet MPtrj training set now published and widely used. [`#107`](https://github.com/janosh/matbench-discovery/pull/107)
- Fix `figs/e-form-parity-models` showing convex hull distance instead of formation energy R² in subplot titles [`#106`](https://github.com/janosh/matbench-discovery/pull/106)
- fix: changes to wrenformer test script [`#105`](https://github.com/janosh/matbench-discovery/pull/105)
- refactor eda_mp_trj.py using pymatviz.plot_histogram [`b10e608`](https://github.com/janosh/matbench-discovery/commit/b10e608f5c0d3bec6f77097dcd84e5e2f11b4a58)
- make slurm_submit() time and account optional [`604cb04`](https://github.com/janosh/matbench-discovery/commit/604cb049d96548631e3493d357ecff93bdad79a3)
- fix dead links [`02b2657`](https://github.com/janosh/matbench-discovery/commit/02b2657cbb9feb810e8fce621c0eb5597816dd34)

## [v1.1.2](https://github.com/janosh/matbench-discovery/compare/v1.1.1...v1.1.2)

> 30 May 2024

- Add `pyright` pre-commit hook and fix possibly unbound variables [`#93`](https://github.com/janosh/matbench-discovery/pull/93)
- Fix landing page vs model page metrics mismatch [`#92`](https://github.com/janosh/matbench-discovery/pull/92)
- Fill 3% missing MACE preds [`#90`](https://github.com/janosh/matbench-discovery/pull/90)
- doc: add prototype description [`#89`](https://github.com/janosh/matbench-discovery/pull/89)
- Rough solution to recreating plots for unique proto set [`#88`](https://github.com/janosh/matbench-discovery/pull/88)
- Pass preds rather than err to v-plots [`#87`](https://github.com/janosh/matbench-discovery/pull/87)
- Extend model metadata schema [`#86`](https://github.com/janosh/matbench-discovery/pull/86)
- Model metadata schema validation [`#85`](https://github.com/janosh/matbench-discovery/pull/85)
- Add GNoME model [`#84`](https://github.com/janosh/matbench-discovery/pull/84)
- Fix test scripts raising `wandb.Table` `AssertionError`: columns argument expects list of strings or ints [`#82`](https://github.com/janosh/matbench-discovery/pull/82)
- Fix landing page vs model page metrics mismatch (#92) [`#91`](https://github.com/janosh/matbench-discovery/issues/91)
- fix CaptionedMetricsTable proprietary models toggle [`64e97af`](https://github.com/janosh/matbench-discovery/commit/64e97af41f6e08e4c51cef394fb9c914b0af3830)
- hide test_set_std_key from &lt;Select /&gt; in Per-Element Model Error Heatmaps on /models page [`07555b5`](https://github.com/janosh/matbench-discovery/commit/07555b54733164090c033bb8c186c7ef1443d605)
- fix pymatviz bin_df_cols util imports + ruff fixes + bump site deps [`a3b4362`](https://github.com/janosh/matbench-discovery/commit/a3b43624b5bba0562bdbf5b0fb9fc15cefb8ffbe)
- bump ruff target-version = "py311" [`e8a4444`](https://github.com/janosh/matbench-discovery/commit/e8a4444741da9996fcc2fa83f73b035ad219fab8)
- add module doc string with installation instructions to train_mace.py [`29eecf2`](https://github.com/janosh/matbench-discovery/commit/29eecf28f756289e4b8a286d00e7c20d219e496a)
- plot script fixes [`202a305`](https://github.com/janosh/matbench-discovery/commit/202a3058d428dc7867ba6b0105d087cf29c7e130)
- change TL;DR to MP non-endorsement disclaimer [`016e71f`](https://github.com/janosh/matbench-discovery/commit/016e71fac0040edaad2b73df8aeea61e5097d453)
- fix and unignore ruff DTZ005 FBT001 FBT002 [`0249327`](https://github.com/janosh/matbench-discovery/commit/0249327b6b5a1eb7578b99ea95613d50d2465392)
- fix email and MP DB version used for convex hull construction in list of WBM processing steps [`1cc9fe6`](https://github.com/janosh/matbench-discovery/commit/1cc9fe614f431fd9fdae96512dc7bbde5137c81c)
- fix model stats JSON export in compile_model_stats.py and use model-stats-uniq-protos.json on landing page to match metrics table [`4d40cd6`](https://github.com/janosh/matbench-discovery/commit/4d40cd61eb529d0242756ccb5a0cd87f732e4b59)
- bump ruff pre-commit to 0.3.0 + auto-fixes [`71a5edc`](https://github.com/janosh/matbench-discovery/commit/71a5edc666a50bcab757bd5211886610677ab24e)
- fix metrics-table horizontal scrolling [`a5a7bda`](https://github.com/janosh/matbench-discovery/commit/a5a7bdaefc781a14453aa604689e5131425ee67a)
- fix copy-paste error of trained_by section in gnome.yml [`0ade5d6`](https://github.com/janosh/matbench-discovery/commit/0ade5d65a3544502649b00f756c984125463fe38)

## [v1.1.1](https://github.com/janosh/matbench-discovery/compare/v1.1.0...v1.1.1)

> 28 January 2024

- Fix failing `pkg_is_editable` check in PyPI release [`#78`](https://github.com/janosh/matbench-discovery/pull/78)

## [v1.1.0](https://github.com/janosh/matbench-discovery/compare/v1.0.0...v1.1.0)

> 25 January 2024

- Add metrics analysis excluding WBM materials with duplicate/MP-matching structure prototype [`#75`](https://github.com/janosh/matbench-discovery/pull/75)
- Define `StrEnums` `Key` and `Task` for consistent + easily updatable dataframe columns [`#74`](https://github.com/janosh/matbench-discovery/pull/74)
- Rerun M3GNet with new ASE `FrechetCellFilter` (prev `ExpCellFilter`) [`#72`](https://github.com/janosh/matbench-discovery/pull/72)
- Rerun `CHGNet` with new ASE `FrechetCellFilter` (prev `ExpCellFilter`) [`#71`](https://github.com/janosh/matbench-discovery/pull/71)
- Add flags to CHGNet and MACE test scripts to run in static mode (no relaxation) [`#70`](https://github.com/janosh/matbench-discovery/pull/70)
- UMAP visualization of MP and WBM data [`#65`](https://github.com/janosh/matbench-discovery/pull/65)
- More extensive MP/WBM data analysis for site and SI [`#64`](https://github.com/janosh/matbench-discovery/pull/64)
- add `task_id`, `calc_id`, `ionic_step` metadata to atoms.info [`#63`](https://github.com/janosh/matbench-discovery/pull/63)
- Fix missing stress unit conversion (kBar-&gt;eV/A^3) in `json_to_extxyz.py` [`#61`](https://github.com/janosh/matbench-discovery/pull/61)
- Make distinction between training set `n_structures` and `n_materials` for models trained on DFT trajectories [`#60`](https://github.com/janosh/matbench-discovery/pull/60)
- Update figures to latest MACE checkpoint [`#59`](https://github.com/janosh/matbench-discovery/pull/59)
- Re-test CHGNet v0.3.0 [`#58`](https://github.com/janosh/matbench-discovery/pull/58)
- Add `train_mace.py` for easier reproducibility [`#52`](https://github.com/janosh/matbench-discovery/pull/52)
- Update MACE results [`#54`](https://github.com/janosh/matbench-discovery/pull/54)
- create DATA_DIR and co in PKG_DIR (not /site-packages) if MBD not installed in editable mode (closes #25) [`#25`](https://github.com/janosh/matbench-discovery/issues/25)
- fix outdated pandas checksums in [`#66`](https://github.com/janosh/matbench-discovery/issues/66)
- fix dead pymatgen doc links (closes #55) [`#55`](https://github.com/janosh/matbench-discovery/issues/55)
- clarify element-errors-ptable-heatmap.svelte normalized checkbox purpose [`1f69374`](https://github.com/janosh/matbench-discovery/commit/1f6937483f5880d0ad12a4c7cccdc65044664eab)
- change ModelCard heading color scale from PuOr to Cividis [`2fcf6c2`](https://github.com/janosh/matbench-discovery/commit/2fcf6c2a0b73b78d64361a3797f7f83caaea1c10)
- tweak WBM formation energy and convex hull distance histograms [`1098aa6`](https://github.com/janosh/matbench-discovery/commit/1098aa616ebe3f2e8763bd66a04fc1abdf003962)
- remove df_to_pdf and normalize_and_crop_pdf from matbench_discovery/plots.py [`071174a`](https://github.com/janosh/matbench-discovery/commit/071174a3cd9d267f3d837c61e759466df7133f83)
- add color bar labels to MP/WBM/MPtrj ptable element occurrence heatmaps [`e7d57ee`](https://github.com/janosh/matbench-discovery/commit/e7d57ee004d7a66b424ff6c56926be8949925cc1)
- add site/src/figs/mp-vs-mp-trj-vs-wbm-arity-hist.svelte and site/src/figs/mp-trj-n-sites-hist.svelte to /data page [`46366d1`](https://github.com/janosh/matbench-discovery/commit/46366d1600468ab897ac6c6ae2bc53290b388e58)
- link MPtrj dataset from /contribute page "Direct Download" section [`db999fd`](https://github.com/janosh/matbench-discovery/commit/db999fde0fc939276add8aa039615c6376c8e484)
- add figshare article link to /contribute page [`df4f827`](https://github.com/janosh/matbench-discovery/commit/df4f82781148e541422abdb4e97d319318732bc7)
- change scatter_hull_dist_models colorscale (turbo-&gt;PuOr) to improve outlier visibility on dark bg [`467d777`](https://github.com/janosh/matbench-discovery/commit/467d77746c1f7a445b035a02db97ccc832af7dd1)
- add toggle to switch between formation energy and convex hull distance in scripts/scatter_energy_models.py [`82d07f1`](https://github.com/janosh/matbench-discovery/commit/82d07f1eff5296f66b866039a0f8ef82b7cb4bf5)
- eda_mp_trj.py add code for mp-trj-forces-ptable-hists.pdf showing the distribution of forces for each element in the periodic table [`62a6458`](https://github.com/janosh/matbench-discovery/commit/62a6458c60de26fc6cc9b034b221539bc8cec70a)
- fix trainable params in test_m3gnet.py [`e203f8f`](https://github.com/janosh/matbench-discovery/commit/e203f8f7ab0095b28bf27f773312c4fc99715fdc)
- make landing page best model report dynamic [`2f4c33a`](https://github.com/janosh/matbench-discovery/commit/2f4c33adba77d0009d1f77962617eda01cc1d67f)
- add 2023-03-16-all-mp-tasks.zip figshare url [`9376630`](https://github.com/janosh/matbench-discovery/commit/9376630486911dcb01c4dc58a3bf0bda2dc121d6)
- fix plot function cumulative_metrics() when 'RMSE' in metrics [`71d77f4`](https://github.com/janosh/matbench-discovery/commit/71d77f41242a566484321101f9ae6eb13e33ae66)
- use SymLogNorm for MP+WBM+MPtrj ptable element count heatmaps [`f959ee8`](https://github.com/janosh/matbench-discovery/commit/f959ee8a903148d4d2aa1bf35aa0aaae797ef5e8)
- add per-element MPtrj magmom ptable histogram [`13cbb90`](https://github.com/janosh/matbench-discovery/commit/13cbb90b1e05d2122d4633cb6bf9706b9e83babf)
- update email address, rename (fetch_process_wbm_dataset-&gt;compile_wbm_test_set).py [`d221cee`](https://github.com/janosh/matbench-discovery/commit/d221ceeab7464ab54f7c2664745961785aede43d)
- fix wrong MPtrj training_set URL in chgnet, mace, alignn_ff metadata.yml [`5697156`](https://github.com/janosh/matbench-discovery/commit/56971568665350fd2f240a02eb5163d833c64469)
- preprint restore abstract [`dc81813`](https://github.com/janosh/matbench-discovery/commit/dc81813ec18e90076ae99281894039387d1f8381)
- fix preprint/+page.md missing figure refs and accidentally deleted MetricsTable glossary [`ccd4000`](https://github.com/janosh/matbench-discovery/commit/ccd40003fb92d0c20af1a2af22a6db88a08828ae)
- fix ptable_heatmap_plotly precision keyword renamed to fmt [`4ce353b`](https://github.com/janosh/matbench-discovery/commit/4ce353b6079440b16c8524f2960092012f36c86d)
- mv site/src/routes/(about-the-data-&gt;data) [`6f06b4c`](https://github.com/janosh/matbench-discovery/commit/6f06b4c43e6741ce0666600ef8fd639d3c6be615)
- document both MACE checkpoints tested and update the checkpoint on figshare to the one used for MBD v1 submission [`5d28a57`](https://github.com/janosh/matbench-discovery/commit/5d28a576a5b07d18522b7172ec158c6f7be06c11)

## [v1.0.0](https://github.com/janosh/matbench-discovery/compare/v0.1.5...v1.0.0)

> 13 September 2023

- Update site to match arXiv [`#51`](https://github.com/janosh/matbench-discovery/pull/51)
- Add MEGNet RS2RE to UIP->MEGNet comparison [`#50`](https://github.com/janosh/matbench-discovery/pull/50)
- Add training set URLs in ModelCard and show training set size in metrics tables [`#49`](https://github.com/janosh/matbench-discovery/pull/49)
- Add ALIGNN FF [`#47`](https://github.com/janosh/matbench-discovery/pull/47)
- Add MACE [`#48`](https://github.com/janosh/matbench-discovery/pull/48)
- v0.1.5 [`#44`](https://github.com/janosh/matbench-discovery/pull/44)
- `train_alignn.py` add `wandb` tracking and avoid POSCARs on disk [`#45`](https://github.com/janosh/matbench-discovery/pull/45)
- fix lib/References.svelte mixing authors and titles on page reloads [`3aad858`](https://github.com/janosh/matbench-discovery/commit/3aad8582be68e2b40c8ecea6279e45e10ce69db8)
- use bin counts directly (no KDE) in hull dist density scatter plot [`5df80ef`](https://github.com/janosh/matbench-discovery/commit/5df80efbc23541d38f9f300256cc30d92c61cbce)
- add join_mace_results.py [`eb11ab0`](https://github.com/janosh/matbench-discovery/commit/eb11ab0acdf1f6c25563716af33623d76417610f)
- use different line styles for models in cumulative-precision-recall.svelte plot [`7bd2038`](https://github.com/janosh/matbench-discovery/commit/7bd20386083c119f462dd66b7a3f1732e3ac9e78)
- color hull distance scatter plots by density [`afe6ce9`](https://github.com/janosh/matbench-discovery/commit/afe6ce9aafee8ba4b897ffbf9b2857760a59407f)
- use same colors, line styles and markers for a given model across plots [`d9bb043`](https://github.com/janosh/matbench-discovery/commit/d9bb043f21961f958f0858fa71af86b50a0debcc)
- fix per-model KDE in scatter_e_above_hull_models.py, add color bar since color value is now meaningful [`13b1173`](https://github.com/janosh/matbench-discovery/commit/13b1173cb54876cf56a6267723e7bf6b04ff6a69)
- add marginal hull distribution along rolling_mae_vs_hull_dist_models plot top edge [`e7f9fe8`](https://github.com/janosh/matbench-discovery/commit/e7f9fe8fd4f170ffa3aecfc6e1d112ed21546758)
- delete outdated 'from matbench_discovery import DEBUG' [`a9386fb`](https://github.com/janosh/matbench-discovery/commit/a9386fb3549cef417fe34809280cbe937eefdd95)
- add @pbenner to citation.cff, /models page add color bar for ModelCard bg color [`5f59a90`](https://github.com/janosh/matbench-discovery/commit/5f59a9090febc8870314e1694f328a95af501a2b)
- fix tests/test_models.py::test_model_dirs_have_metadata - AssertionError: Missing metadata file: /home/runner/work/matbench-discovery/matbench-discovery/models/alignn_ff/metadata.yml [`50f5821`](https://github.com/janosh/matbench-discovery/commit/50f5821f2bbea0dbc58c7a6bf16329447cad1e62)
- fix bad column name in join_mace_results.py [`d7f300b`](https://github.com/janosh/matbench-discovery/commit/d7f300b8b73b9c9d7e6e2ff05945139d40420dd9)
- add scripts/model_figs/update_all_model_figs.py [`6696d22`](https://github.com/janosh/matbench-discovery/commit/6696d22d179ad0c85b7babaebf299335501dcb3d)

## [v0.1.5](https://github.com/janosh/matbench-discovery/compare/v0.1.4...v0.1.5)

> 7 July 2023

- v0.1.5 [`#44`](https://github.com/janosh/matbench-discovery/pull/44)
- Update site to show ALIGNN results [`#38`](https://github.com/janosh/matbench-discovery/pull/38)
- ALIGNN test on WBM data [`#37`](https://github.com/janosh/matbench-discovery/pull/37)
- Add PDF versions of all SI figures [`#36`](https://github.com/janosh/matbench-discovery/pull/36)
- Display `largest-error-scatter-select.svelte` in `/si` [`#35`](https://github.com/janosh/matbench-discovery/pull/35)
- Fix KeyError('wyckoff_spglib') in `fetch_process_wbm_dataset.py` [`#34`](https://github.com/janosh/matbench-discovery/pull/34)
- Fix `compute_struct_fingerprints.py`: cannot insert `material_id`, already exists [`#31`](https://github.com/janosh/matbench-discovery/pull/31)
- Fix `fetch_process_wbm_dataset.py` unnecessarily loading WBM initial structures from disk [`#29`](https://github.com/janosh/matbench-discovery/pull/29)
- Fix loading `2023-02-07-ppd-mp.pkl.gz` [`#26`](https://github.com/janosh/matbench-discovery/pull/26)
- Fix downloading compressed Figshare data [`#21`](https://github.com/janosh/matbench-discovery/pull/21)
- Run scripts in CI [`#19`](https://github.com/janosh/matbench-discovery/pull/19)
- Prompt to download missing data files [`#15`](https://github.com/janosh/matbench-discovery/pull/15)
- Add `upload_to_figshare.py` and replace local data-loading with cached Figshare downloads [`#13`](https://github.com/janosh/matbench-discovery/pull/13)
- DRY workflows [`#8`](https://github.com/janosh/matbench-discovery/pull/8)
- Add `Files`, `DataFiles` and `PredFiles` classes in `matbench_discovery/data.py` [`#7`](https://github.com/janosh/matbench-discovery/pull/7)
- fix path issues and using JSON pandas reader for CSV files in train_(cgcnn|wrenformer).py (closes #43) [`#43`](https://github.com/janosh/matbench-discovery/issues/43)
- Fix KeyError('wyckoff_spglib') in `fetch_process_wbm_dataset.py` (#34) [`#32`](https://github.com/janosh/matbench-discovery/issues/32) [`#33`](https://github.com/janosh/matbench-discovery/issues/33)
- Fix `compute_struct_fingerprints.py`: cannot insert `material_id`, already exists (#31) [`#30`](https://github.com/janosh/matbench-discovery/issues/30)
- Fix `fetch_process_wbm_dataset.py` unnecessarily loading WBM initial structures from disk (#29) [`#28`](https://github.com/janosh/matbench-discovery/issues/28)
- fix AttributeError: 'float' object has no attribute 'split' in fetch_process_wbm_dataset.py (closes #27) [`#27`](https://github.com/janosh/matbench-discovery/issues/27)
- Fix loading `2023-02-07-ppd-mp.pkl.gz` (#26) [`#23`](https://github.com/janosh/matbench-discovery/issues/23)
- Fix downloading compressed Figshare data (#21) [`#20`](https://github.com/janosh/matbench-discovery/issues/20) [`#17`](https://github.com/janosh/matbench-discovery/issues/17)
- Run scripts in CI (#19) [`#16`](https://github.com/janosh/matbench-discovery/issues/16)
- Prompt to download missing data files (#15) [`#14`](https://github.com/janosh/matbench-discovery/issues/14) [`#14`](https://github.com/janosh/matbench-discovery/issues/14)
- Add `upload_to_figshare.py` and replace local data-loading with cached Figshare downloads (#13) [`#10`](https://github.com/janosh/matbench-discovery/issues/10) [`#12`](https://github.com/janosh/matbench-discovery/issues/12) [`#11`](https://github.com/janosh/matbench-discovery/issues/11)
- support model_name as array in metadata.yml files to share metadata between multiple types of a model [`c8eaebd`](https://github.com/janosh/matbench-discovery/commit/c8eaebd673973fccf7db74cec0f8a8a6f0883932)
- include legacy MP energy corrections in data/wbm/2022-10-19-wbm-summary.csv, use them to remove old and apply new corrections in test_megnet.py [`8166801`](https://github.com/janosh/matbench-discovery/commit/81668016b610a6567058a4066b739586e54cf43b)
- fix join_chgnet_results.py by removing code to apply MP2020 corrections [`01658ad`](https://github.com/janosh/matbench-discovery/commit/01658ad73e4c6cb6a320d4f906f19fb443d08c9f)
- add columns wyckoff_spglib and spacegroup_symbol to data/mp/2023-01-10-mp-energies.csv [`01e88f0`](https://github.com/janosh/matbench-discovery/commit/01e88f007faec207ecf7a6f59663f62aecbaf394)
- add model metrics table when only validating the 10k most stable predictions for each model [`c4ca186`](https://github.com/janosh/matbench-discovery/commit/c4ca1860b970bfc469278b915b80fdbf4c2d9626)
- run model combos (m3gnet|chgnet)+megnet through test_megnet.py [`fbe847b`](https://github.com/janosh/matbench-discovery/commit/fbe847bbcb4500277f4e291ce965611667df87d2)
- split analyze_model_failure_cases.py into two scripts, new one is analyze_elements.py [`0fad3bd`](https://github.com/janosh/matbench-discovery/commit/0fad3bd478f2290a26b90351d8b11c5b6cc1491a)
- add scatter plot of largest errors averaged over models vs DFT hull distance [`457abf0`](https://github.com/janosh/matbench-discovery/commit/457abf05476f8835a29e29a1be40e6acb085523b)
- add scripts/compute_struct_fingerprints.py to generate matminer SiteStats fingerprints for all MP+WBM structures [`7946b5e`](https://github.com/janosh/matbench-discovery/commit/7946b5e433713ef8f46b839562f09d889331e63b)
- split model run times into train and test contribs [`b8a18d8`](https://github.com/janosh/matbench-discovery/commit/b8a18d8fd357ea4ec77dae837fdb8317fe978b28)
- add models/chgnet/{test_chgnet,join_m3gnet_results}.py [`da39074`](https://github.com/janosh/matbench-discovery/commit/da390741b0d0f03fbcca5bcbac725c2211a80427)
- git surgery purging all large CSV files from repo history [`4a90dee`](https://github.com/janosh/matbench-discovery/commit/4a90dee85965aebbcfcd547353c548eeb19651ce)
- add scripts/compute_projections.py [`eec1cb4`](https://github.com/janosh/matbench-discovery/commit/eec1cb4073c2db65cd238157f656af963582ffc5)
- make horizontal versions of roc-models-2x4.pdf and model-run-times-bar.pdf [`551050e`](https://github.com/janosh/matbench-discovery/commit/551050e17cc98cf786707448fd304bb06177a914)
- add changelog.md [`0621282`](https://github.com/janosh/matbench-discovery/commit/0621282b0ed6ca397b6293e8d6f2bcbaac736468)
- add models/chgnet/ctk_struct_traj.py and models/wrenformer/analyze_wrenformer.py [`c9fed5a`](https://github.com/janosh/matbench-discovery/commit/c9fed5ae7bddc02c3fbb2160a00b4e8822b1a179)
- add data/mp/get_mp_traj.py to save a snapshot of all MP ionic steps on 2023-03-15 to be released as MBD canonical training set [`76647e3`](https://github.com/janosh/matbench-discovery/commit/76647e37b9fdfbbc77fb2317ad2a0cf3369638a9)
- move load_df_wbm_preds+PredFiles from matbench_discovery/{data->preds}.py [`387184c`](https://github.com/janosh/matbench-discovery/commit/387184caa50c27e2574a86a4bef65a1628434378)
- add site/src/figs/(largest-fp-diff-each-error-models|largest-each-errors-fp-diff-models).svelte [`4b6e83a`](https://github.com/janosh/matbench-discovery/commit/4b6e83a13816f9b8dcc911af5cbe1d79f05bf876)
- move /paper/preprint to /paper [`8a0c3bb`](https://github.com/janosh/matbench-discovery/commit/8a0c3bb47609cf784d95e7499394785487383d82)
- add global STABILITY_THRESHOLD to consistently parametrize across the codebase when materials count as thermodynamically stable [`70b2b1d`](https://github.com/janosh/matbench-discovery/commit/70b2b1d81476e5913802d8286f281af9385a8754)
- plot easy vs hard structures (for all models) norm of SiteStats fingerprint difference before/after relaxation [`a6bfa74`](https://github.com/janosh/matbench-discovery/commit/a6bfa749aba0076a20af9e8fa83422744a4d45ea)
- add missing doc strings [`1ae72c0`](https://github.com/janosh/matbench-discovery/commit/1ae72c0c2f395e90d0a2ba6d1a87f3e7332af805)
- fix direct data file download URLs on /contribute page [`83736ad`](https://github.com/janosh/matbench-discovery/commit/83736ad5a94b823f69d7c61314daf9fbaeac331d)
- add git submodule paper to prepare journal submission in separate repo [`3ac72e6`](https://github.com/janosh/matbench-discovery/commit/3ac72e66df1b2e163c08840fabe41e078d7045f6)
- add figs/cumulative-mae-rmse.svelte displayed in /si [`8798786`](https://github.com/janosh/matbench-discovery/commit/879878603af492888448d59c209a41f74f3fe6f5)
- rename ElemCountInset to PtableInset and add props precision, show_percent, unit [`abfc0ac`](https://github.com/janosh/matbench-discovery/commit/abfc0ac1e6bd956975466426f8760ef9a489be99)
- add scripts/ctk_structure_viewer.py [`fa1a439`](https://github.com/janosh/matbench-discovery/commit/fa1a439b0c73222e583c14b9167c143074d57315)
- +layout.svelte add `<svelte:head>` with `<title>` and `<meta description>` [`5d38918`](https://github.com/janosh/matbench-discovery/commit/5d3891858e88c8efce694389c55dcf597b5464ce)
- refactor data loading in model test scripts [`d564ade`](https://github.com/janosh/matbench-discovery/commit/d564ade5359daeca286ac41c59b02716572c5a40)
- add CmdPalette invoked with cmd+k for keyboard-only site navigation [`59010fa`](https://github.com/janosh/matbench-discovery/commit/59010fa272c29c9d598ca89d81ecc7a116114672)
- improve preprint results + discussion wording [`d27f1c4`](https://github.com/janosh/matbench-discovery/commit/d27f1c466a3c6a8677b51b908f13d60b040c8dfa)
- fix outdated numbers in data/wbm/readme.md [`79c8042`](https://github.com/janosh/matbench-discovery/commit/79c804281c5aa49b223fa7944f8dee8633dc7f44)
- change SI plot of largest model errors: Predicted vs. DFT hull distance colored by model disagreement [`a5b3211`](https://github.com/janosh/matbench-discovery/commit/a5b3211f571f49e5c72d948d971bbd3db19066f0)
- show figs/element-prevalence-vs-error.svelte on /si page [`6771462`](https://github.com/janosh/matbench-discovery/commit/6771462f997fc8cf87e19a7327d349670d2ad44d)
- rm frontmatter.yml after consolidating with citation.cff [`228be00`](https://github.com/janosh/matbench-discovery/commit/228be00c7f4408328c28919cd053d84bf616b5e0)
- rename data/wbm/(analysis->eda).py [`0f2410d`](https://github.com/janosh/matbench-discovery/commit/0f2410de1d619c8318d9a06ce3d693d19d76b223)
- make wide tables horizontally scrollable on mobile screens [`fc20ccf`](https://github.com/janosh/matbench-discovery/commit/fc20ccf5f33dc50ebfa429d4b9ceee95715d7e03)
- toggle site tips on cmd+j, update deps, tweak copy (abstract, metrics-table-first-10k, readme) [`137c414`](https://github.com/janosh/matbench-discovery/commit/137c414badc8a4bd69748396077a46292a09c647)
- add date_published field to model metadata [`cddda31`](https://github.com/janosh/matbench-discovery/commit/cddda31d9395574e63ac3f8a39a9e7df7570fa31)
- fix /contribute [`dfa6c24`](https://github.com/janosh/matbench-discovery/commit/dfa6c24b12273816d3fa30442003e884c64d3b58)
- allow toggling MP+WBM element prevalence ptable heat maps between count modes 'occurrence' and 'composition' [`1fe5bcb`](https://github.com/janosh/matbench-discovery/commit/1fe5bcbf0752e6eb0d04b0e3365bc570237fbf60)
- add material_id to figs/mp-elemental-ref-energies.svelte hover tooltip [`c87f0b2`](https://github.com/janosh/matbench-discovery/commit/c87f0b2087b4d0ed7fb43331cf82e57fbca75ef8)
- bump @rollup/plugin-yaml to v4.1 and refactor citation.cff import using new extensions option [`cc08c78`](https://github.com/janosh/matbench-discovery/commit/cc08c78bcc2f1433c6cc52cb97b16b05a41d0014)
- tweak contributing guide [`b3ea8d3`](https://github.com/janosh/matbench-discovery/commit/b3ea8d3980d62032ed33ae75fb0c7539fafcebe3)
- upload @pbenner's ALIGNN checkpoint to Figshare and link from models/alignn/readme.md [`da56377`](https://github.com/janosh/matbench-discovery/commit/da5637725e3f785cdf8bd82ff6a3be95858b2eae)
- start preprint [`fd8355d`](https://github.com/janosh/matbench-discovery/commit/fd8355dca9fe87ef9196980c06907ef377fdcd97)
- rename pages /about-test-test-set to /about-the-data and /how-to-contribute to /contribute [`e41ca32`](https://github.com/janosh/matbench-discovery/commit/e41ca32e768ea06f404b216353521f89e6bee2e2)

## v0.1.4

> 19 June 2023

- Add WBM element heatmap to site and data/wbm/readme.md [`#6`](https://github.com/janosh/matbench-discovery/pull/6)
- doc: remove reference to alignn [`#4`](https://github.com/janosh/matbench-discovery/pull/4)
- Initial PyPI release preparation [`#5`](https://github.com/janosh/matbench-discovery/pull/5)
- Start work on website to host docs and display interactive leaderboard [`#3`](https://github.com/janosh/matbench-discovery/pull/3)
- move m3gnet formation energy corrections to join_m3gnet_results.py [`248a79b`](https://github.com/janosh/matbench-discovery/commit/248a79bd755917c9e2f9a00c0f70c3e927321743)
- generate MEGNet formation energy preds for M3GNet-relaxed structures in join_m3gnet_results.py [`e526e62`](https://github.com/janosh/matbench-discovery/commit/e526e627119b537521e5f38d4b34ff28082245d8)
- merge load_model_preds() into load_df_wbm_with_preds() and pass through **kwargs to pandas reader [`1681c38`](https://github.com/janosh/matbench-discovery/commit/1681c38ed21afd119bd271eb9f14a67f6bf1a17c)
- add SI discussion on 'WBM Batch Robustness as a Measure of Extrapolation Prowess' [`705e0d0`](https://github.com/janosh/matbench-discovery/commit/705e0d0c1dc9ff6a17158bae4723eef9d031329d)
- add descriptions to all model metadata.yml [`4013bb1`](https://github.com/janosh/matbench-discovery/commit/4013bb18fd7bf36dcb4765e65d16f7838ff8144d)
- make metrics-table sortable with svelte-zoo action [`13746f4`](https://github.com/janosh/matbench-discovery/commit/13746f40a37b8d03131d2c942398b1141f0a35e9)
- initial commit for paper [`cd4b90f`](https://github.com/janosh/matbench-discovery/commit/cd4b90f9df529b382e47ab623e95cc92c2ea2ce6)
- add stable_metrics() to matbench_discovery/energy.py (formerly part of hist_classified_stable_vs_hull_dist() which gets a big refactor) [`f0363b4`](https://github.com/janosh/matbench-discovery/commit/f0363b4d2bd2e56cfc2db5aa48632ec1b3372611)
- fix WBM e_above_convex_hull values w.r.t. MP PPD [`5dae951`](https://github.com/janosh/matbench-discovery/commit/5dae951de222ccd6e0e6d0d41b6570e4ac1e0d04)
- add matbench_discovery/metrics.py to centralize computing metrics for plotting scripts [`500e670`](https://github.com/janosh/matbench-discovery/commit/500e67060be6e252d77eecae799a9c4032873152)
- add 2023-01-25-rolling-mae-vs-hull-dist-models.svelte [`9fed210`](https://github.com/janosh/matbench-discovery/commit/9fed210cf441e06f62c10ca1db4ae0a64a26b55b)
- add data/wbm/fetch_process_wbm_dataset.py [`6ac75aa`](https://github.com/janosh/matbench-discovery/commit/6ac75aa1c860eb28e6ad806a54c62d0a778aaac9)
- extract ModelCard component from page /models [`f5c3e37`](https://github.com/janosh/matbench-discovery/commit/f5c3e3775f96ffb3835aafe4f2f0a7de4eba9c04)
- add test_hist_classified_stable_as_func_of_hull_dist() [`c855e51`](https://github.com/janosh/matbench-discovery/commit/c855e512bc27a69ad03ed5de0223ba79fc5a49e7)
- add site/src/figs/2023-02-01-mp-elemental-ref-energies.svelte generated in data/wbm/analysis.py [`9f43711`](https://github.com/janosh/matbench-discovery/commit/9f43711c06fcd3d1c9fa018b6ed2835c8e2df8f3)
- allow multiple models per metadata.yml file, add models M3GNet + MEGNet and CGCNN+P to respective model cards [`24f6868`](https://github.com/janosh/matbench-discovery/commit/24f68688f68b6bb4561b03c8d9869074abd3bae5)
- refactor cumulative_clf_metric()->cumulative_precision_recall() to plot both prec and recall for all models [`4972c01`](https://github.com/janosh/matbench-discovery/commit/4972c010523f4fc309019dcf7ece0e921e6b926f)
- remove svelte config prerender.handleHttpError: warn (site now builds error free) [`f84171b`](https://github.com/janosh/matbench-discovery/commit/f84171bba2e88cee4ba9988839bd3cbfe0e06cec)
- add mdsvex custom img component [`2f6fae3`](https://github.com/janosh/matbench-discovery/commit/2f6fae3d6561c3c6201d6fc528f2d6d8aa4dc93f)
- add site/src/routes/paper/iclr-ml4mat/+page.md [`32ed170`](https://github.com/janosh/matbench-discovery/commit/32ed170d210727abafe3c25a9f8d93c0639adfa5)
- add /models page to site [`f28cc6d`](https://github.com/janosh/matbench-discovery/commit/f28cc6d283e1817660ce586fc0151bbe24e097e4)
- add kwarg metrics=("Precision", "Recall") to cumulative_precision_recall() [`4cf5028`](https://github.com/janosh/matbench-discovery/commit/4cf50282d4cc0e7dffcf08c5a5339eca3f8cac74)
- support plotly backend in rolling_mae_vs_hull_dist() [`fbf6a02`](https://github.com/janosh/matbench-discovery/commit/fbf6a02b723b04669070dd06fb67e6a2c7e78985)
- refactor plot func hist_classified_stable_as_func_of_hull_dist() [`967b482`](https://github.com/janosh/matbench-discovery/commit/967b482a10088ebfa946ea8df9a361ede76786b1)
- initial commit [`a111222`](https://github.com/janosh/matbench-discovery/commit/a111222c141474319482f78935cc6da716d678b3)
- add new module matbench_discovery/data.py with func load_wbm() [`0773112`](https://github.com/janosh/matbench-discovery/commit/077311216c62aecc3005da3719d7a16bbde8f555)
- add models/cgcnn/{slurm_train_cgcnn_ensemble,use_cgcnn_ensemble}.py [`a2e3f46`](https://github.com/janosh/matbench-discovery/commit/a2e3f46c3d8b4f31923b4a47529d5aa212dd507d)
- breaking add e_form_per_atm cutoff of +/- 5 eV/atom to WBM test set in fetch_process_wbm_dataset.py [`827c543`](https://github.com/janosh/matbench-discovery/commit/827c543f21a3e92270cbc59edd5eb257d7dd26aa)
- extract plot func rolling_mae_vs_hull_dist() from rolling MAE plot scripts [`8d65a7a`](https://github.com/janosh/matbench-discovery/commit/8d65a7aad620e2718012c03048b5b835a3c8a8db)
- fix WBM index mismatch between CSEs and summary [`20080b5`](https://github.com/janosh/matbench-discovery/commit/20080b5d9621f05ad558e24b92d923b994bdf3e1)
- refactor rolling_mae_vs_hull_dist() to support plotting multiple lines at once [`1b7f056`](https://github.com/janosh/matbench-discovery/commit/1b7f0560dca12724137208d1707530850c4ce02e)
- upgrade /models page with sorting and reporting model metrics (MAE, R2, Recall, ...) and stats (run time, date added, ...) [`8079ca1`](https://github.com/janosh/matbench-discovery/commit/8079ca1645de3a372b5ea2fa18208cd857178533)
- add backend=plotly | matplotlib to hist_classified_stable_vs_hull_dist() [`0fb7550`](https://github.com/janosh/matbench-discovery/commit/0fb755053e9dc36fe27d86fc2be89c33ec47b8f1)
- add route /about-the-test-set/tmi to display per-batch and per-arity WBM element counts [`5d98946`](https://github.com/janosh/matbench-discovery/commit/5d98946eb30a83be1b061d6abdaad74779240d6e)
- add classify_stable() in matbench_discovery/energy.py [`d593ae2`](https://github.com/janosh/matbench-discovery/commit/d593ae2586b059267b041ee29a762c4ecfbb0e13)
- add wandb.log scatter-parity plot in test_{cgcnn,wrenformer}.py [`255429a`](https://github.com/janosh/matbench-discovery/commit/255429a4c75369de633a2cdc41b3fc537e59df32)
- add slurm_submit_python() in new module mb_discovery/slurm.py [`97c6949`](https://github.com/janosh/matbench-discovery/commit/97c6949fcf9a3ec084bf6d4d7ae92f3ac1800825)
- use stable_metrics() from matbench_discovery.energy in scripts/compile_metrics.py and update site/src/routes/models/2023-01-23-model-stats.json [`75fc095`](https://github.com/janosh/matbench-discovery/commit/75fc0951779c10adcdb65fadf6474a8a0f5f6bdc)
- add MP (train set) elem count heatmap for comparison with WBM (test set) heatmap [`3130c89`](https://github.com/janosh/matbench-discovery/commit/3130c89ce408d6d16c3bad8183ec2fb55bce1489)
- crop WBM data to formation energy cutoff of +/-5 eV/atom (drops 524 materials, 502 below -5, 22 above +5) [`ad8349b`](https://github.com/janosh/matbench-discovery/commit/ad8349b17b9b322ad999ca38d4125bbcc4757edb)
- add ml_stability/m3gnet/slurm_array_m3gnet_relax_wbm.py [`1e96458`](https://github.com/janosh/matbench-discovery/commit/1e9645840f2241d5744a2f5290085f6344c37f5f)
- rename plot func precision_recall_vs_calc_count() to cumulative_clf_metric() that plots single metric at a time [`86f85f3`](https://github.com/janosh/matbench-discovery/commit/86f85f36488ec901b92b574f8307f0361bfa6295)
- fix scripts/hist_classified_stable_vs_hull_dist_models.py [`4ae422d`](https://github.com/janosh/matbench-discovery/commit/4ae422d71c548d1c13e8827a59cf3328d8c698b1)
- add models/bowsr/slurm_array_bowsr_megnet_relax_wbm.py [`e6bf955`](https://github.com/janosh/matbench-discovery/commit/e6bf9557daa0ae77116352225ec3fbccaa8cc10b)
- fix scripts/prc_roc_curves_models.py and roc-models.svelte fig [`a42472c`](https://github.com/janosh/matbench-discovery/commit/a42472c35073aa7b1a7b47e65a32c2bd9c66c218)
- add 2023-01-26-model-run-times-pie.svelte to /models page (from scripts/compile_metrics.py) [`0b8426a`](https://github.com/janosh/matbench-discovery/commit/0b8426abddf50100498050b9386a2b5f52828e5c)
- add test_precision_recall_vs_calc_count() [`e54a8c6`](https://github.com/janosh/matbench-discovery/commit/e54a8c6dd8b16f018c2b25e3b7f12b8652317cde)
- add mb_discovery/build_phase_diagram.py [`42a7909`](https://github.com/janosh/matbench-discovery/commit/42a7909bd753adacd67b5bf8d84691ab743f0104)
- fix legend/subplot titles in scripts/scatter_e_above_hull_models.py [`2f795f7`](https://github.com/janosh/matbench-discovery/commit/2f795f7c755865b326ed5cec203b291931249d7b)
- add precision_recall_vs_calc_count() to plot_funcs.py extracted from plot_scripts/precision_recall_vs_calc_count.py [`7ed1b09`](https://github.com/janosh/matbench-discovery/commit/7ed1b09da288dafdc403d1a201d9a8c360e05d5f)
- provisionally last set of fixes/refactors to data/wbm/fetch_process_wbm_dataset.py [`4936079`](https://github.com/janosh/matbench-discovery/commit/493607918bb4b49a6ca611b756e97822a4250660)
- add 2023-01-18-e-form-scatter-models.png to paper [`d1751a3`](https://github.com/janosh/matbench-discovery/commit/d1751a35c0e045f50cd7545d2ecea885d847cbd6)
- remove kwarg stability_crit from hist_classified_stable_vs_hull_dist() and cumulative_clf_metric() [`c5d3496`](https://github.com/janosh/matbench-discovery/commit/c5d34963b035d94d3f81d55ee087838751411bbc)
- add plot_scripts/all_models_scatter.py [`0236c36`](https://github.com/janosh/matbench-discovery/commit/0236c367171651c483b7a963d7342eca06ebfe21)
- add scripts/difficult_structures.py [`db34c09`](https://github.com/janosh/matbench-discovery/commit/db34c092502e557bb017b58e09116e25fd3299ec)
- make 2nd arg elemental_ref_entries to get_form_energy_per_atom() optional [`2517855`](https://github.com/janosh/matbench-discovery/commit/2517855ef971cabeecd0e796eaf27dd58c4d79a0)
- fix load_train_test() caching all data versions to same directory [`5084886`](https://github.com/janosh/matbench-discovery/commit/50848865f8a47dfdd45cad1c8d8b81fed0778f20)
- add citation.cff, add step-by-step guide for adding new models to the leaderboard to site/src/routes/how-to-contribute/+page.md [`4121f49`](https://github.com/janosh/matbench-discovery/commit/4121f4985008775d665b0f60843f27dccdf7e9b0)
- fix voronoi RF metadata.yml [`387722a`](https://github.com/janosh/matbench-discovery/commit/387722a006074c592354e8f1cfe2ad115baae891)
- add slurm submit and wandb logging to train_voronoi_rf.py [`6e58a1b`](https://github.com/janosh/matbench-discovery/commit/6e58a1b36390d4ca7b37b6ef152b76d9b9522bb3)
- eda_wbm_pre_vs_post_m3gnet_relaxation.py add code for 2 new plots [`bf36e42`](https://github.com/janosh/matbench-discovery/commit/bf36e423b9c67ff997a760fa5987abc170e74b39)
- SSoT for projects URLs in site/package.json [`a4b37a3`](https://github.com/janosh/matbench-discovery/commit/a4b37a352fe40f597db4c99ed5b561794321179d)
- add scripts/roc_models.py [`32a02d8`](https://github.com/janosh/matbench-discovery/commit/32a02d8232f888a90efd716b79d6a6a578bdb935)
- add rolling_accuracy kwarg and doc str to hist_classified_stable_as_func_of_hull_dist() [`9c6d61c`](https://github.com/janosh/matbench-discovery/commit/9c6d61c0de88cfc1799639d44fccad21b0b47747)
- add scripts/metrics_table.py [`20ef518`](https://github.com/janosh/matbench-discovery/commit/20ef518e6e7f4b79f01c62fb37efa4cdbc19f863)
- add data/wbm/compare_cse_vs_ce_mp_2020_corrections.py [`c1e55e1`](https://github.com/janosh/matbench-discovery/commit/c1e55e1ef3fad178b9ea949a69451152136032dc)
- add code to generate hist_classify_stable_as_func_of_hull_dist at end of ml_stability/m3gnet/m3gnet_relax_wbm.py [`383b8f4`](https://github.com/janosh/matbench-discovery/commit/383b8f46ec84419dd769066776fb2090605903b1)
- add kwarg show_dft_acc=False to rolling_mae_vs_hull_dist() [`9aebb08`](https://github.com/janosh/matbench-discovery/commit/9aebb08207ffade01a26723bee7163b909838533)
- split model pred loading from CSV into new module matbench_discovery/preds.py [`0e9e5dc`](https://github.com/janosh/matbench-discovery/commit/0e9e5dc6af1e156ad2f0b8a639f58af385eab82a)
- add structure perturbation to train_cgcnn.py [`6dd4398`](https://github.com/janosh/matbench-discovery/commit/6dd43982ac3ca8ae720ccd9d89fc19414f7a793e)
- move `mb_discovery/{energy/__init__.py -> energy.py}` and add `tests/test_energy.py` [`aec9933`](https://github.com/janosh/matbench-discovery/commit/aec99338305a54ee121acedd529eee5b971ca6a7)
- make model switching easy in hist_classified_stable_as_func_of_hull_dist_batches.py [`c487910`](https://github.com/janosh/matbench-discovery/commit/c487910787939f887ca24503305bade8b9c1201c)
- convert old data and plot file paths from rhys to new repo [`e61c8c7`](https://github.com/janosh/matbench-discovery/commit/e61c8c73682b7217b706b9d22a430a9897154a47)
- add write_html() and write test for it [`7a642d7`](https://github.com/janosh/matbench-discovery/commit/7a642d7fb818a6139c5495a87d759dcaf84c3128)
- return slurm environment variables from slurm_submit_python() [`444fb7f`](https://github.com/janosh/matbench-discovery/commit/444fb7fe9edbee75024f4b71acb5b41a8bc7440d)
- add data/2022-09-19-wbm-formation-energy+wyckoff.csv [`50b5f28`](https://github.com/janosh/matbench-discovery/commit/50b5f2833f46598d18561fadb6c54fcbb4136964)
- add cumulative F1 score to cumulative precision recall plot [`6e36278`](https://github.com/janosh/matbench-discovery/commit/6e3627801ab1cbf05de80c547bf0aba69736a70e)
- compare IS2RE and RS2RE energies in eda_wbm_pre_vs_post_m3gnet_relaxation.py [`90e1b89`](https://github.com/janosh/matbench-discovery/commit/90e1b89a7ddfda6f3d6527afb181b3f23e187655)
- refactor models/wrenformer/{mp,m3gnet_train_set}/slurm_submit.py to use slurm_submit_python() [`a19ca5d`](https://github.com/janosh/matbench-discovery/commit/a19ca5d8fd9c56eae28b38aedeba21e59d8e8c70)
- don't hydrate pseudo-relaxed structures in join_{bowsr,m3gnet}_results.py [`2073300`](https://github.com/janosh/matbench-discovery/commit/2073300eefce23055d53a443633c9b5ea2729f90)
- append '-debug' to job_name if debugging automatically [`f9c348c`](https://github.com/janosh/matbench-discovery/commit/f9c348ce8b1f3e2879590ef0a76a429828b76177)
- add models/megnet/slurm_array_megnet_wbm.py [`ffa075e`](https://github.com/janosh/matbench-discovery/commit/ffa075e648f08a6da943ca5a673ce40448749d15)
- add models/bowsr/join_bowsr_results.py [`e7f4582`](https://github.com/janosh/matbench-discovery/commit/e7f45826e59233dc50aa232bcd72e23e52225bbb)
- add mb_discovery/energy/slurm_e_above_hull.py [`4f6d853`](https://github.com/janosh/matbench-discovery/commit/4f6d853d4bc3004fbd943e60e0d5c5374cec62f9)
- more refactors in precision_recall_vs_calc_count.py and moving_hull_dist_mae_compare_models.py [`8daf748`](https://github.com/janosh/matbench-discovery/commit/8daf74855a97c330ef4da35b1f737de442dcefb3)
- add ml_stability/pre-vs-post-m3gnet-relaxation.py [`68a370a`](https://github.com/janosh/matbench-discovery/commit/68a370adf57f97faafe3db4ba0a0db25a4b68d51)
- add site Footer, add next/prev page links (with wrap-around) [`98a4289`](https://github.com/janosh/matbench-discovery/commit/98a4289e0830352132f14b35af83622a08736175)
- rename job_id->slurm_job_id in wandb run.config, rename 2022-08-16-m3gnet-wbm-relax-results-IS2RE.json.gz to 2022-08-16-m3gnet-wbm-IS2RE.json.gz [`0473994`](https://github.com/janosh/matbench-discovery/commit/047399422d703c18188d7ba0279eba2e5a3f2cea)
- update all figures with M3GNet + MEGNet and CGCNN=P results [`f9d4d04`](https://github.com/janosh/matbench-discovery/commit/f9d4d04726e718390a87a50b4b0433db45caf597)
- migrate setup.py to pyproject.toml [`81dc5f0`](https://github.com/janosh/matbench-discovery/commit/81dc5f036719d6ee0ee3507a6459583fd0ce65cc)
- rename project from ml-stability to matbench-discovery [`7c30b09`](https://github.com/janosh/matbench-discovery/commit/7c30b094d54bcc31c4e832bf5ef3de49e8a7c404)
- make PNG of WBM e_form hist in data/wbm/readme.md interactive plotly figure [`9223c75`](https://github.com/janosh/matbench-discovery/commit/9223c7556b9e87183c91d098cf18ab083ce8005c)
- fix misnamed variable in rolling_mae_vs_hull_dist() e_above_hull_pred->e_above_hull_error [`f5057ac`](https://github.com/janosh/matbench-discovery/commit/f5057ac0e1bb7e1252d44a90f27bb35cc34728f8)
- compare_cse_vs_ce_mp_2020_corrections.py code for <https://github.com/materialsproject/pymatgen/issues/2730> [`6101995`](https://github.com/janosh/matbench-discovery/commit/6101995c0eb8efd96ff97b2f195c238a95cd3b48)
- add mb_discovery/wrenformer/{mp,m3gnet_train_set} [`3d42214`](https://github.com/janosh/matbench-discovery/commit/3d42214b11a4644c60210e5dd128632958f2b017)
- add wandb scatter plot logging to slurm_array_megnet_wbm.py [`fed968f`](https://github.com/janosh/matbench-discovery/commit/fed968ff2768623574618946b387ad85d4341d13)
- add m3gnet to precision_recall_vs_calc_count.py script and save output pdf [`e776882`](https://github.com/janosh/matbench-discovery/commit/e776882faf33f9db271a03e0984673290b7b924f)
- add code to run test_cgcnn.py with task_type=RS2RE [`a2a99f2`](https://github.com/janosh/matbench-discovery/commit/a2a99f2323dd51e80b882563dbba3bf64466be88)
- fix recursion error when saving voronoi-tesselation to JSON [`38a9d7a`](https://github.com/janosh/matbench-discovery/commit/38a9d7afcef8e608146dcbdb453a2e59b21bae22)
- rename load_wbm() -> load_train_test() and add ability to download MP training files too [`811f581`](https://github.com/janosh/matbench-discovery/commit/811f581e5bfb9743d8245f51d9cb4c12c46bc83d)
- add tests/test_models.py [`ae020a7`](https://github.com/janosh/matbench-discovery/commit/ae020a7240dd6931416256a204d892c15bb8ed83)
- rename enrichment factor to DAF (discovery acceleration factor) [`1ee98fe`](https://github.com/janosh/matbench-discovery/commit/1ee98fe11326431d3cecea981b965f10ff6c4f4d)
- pnpm add -D katex remark-math for equation support in docs [`18be9dc`](https://github.com/janosh/matbench-discovery/commit/18be9dcb95ca3f79e143f6894717a78c382ea501)
- merge all /api/* routes into single page /api [`2908fdf`](https://github.com/janosh/matbench-discovery/commit/2908fdf5255e4cf1f7c02d5ddd07041750f2312b)
- add wandb_log_scatter() to plots.py, use in test_{wrenformer,cgcnn,megnet} [`65172ff`](https://github.com/janosh/matbench-discovery/commit/65172ffcc977bc4a099cd7dae43f4647c7ba638c)
- move model run/eval scripts from mb_discovery/ to new dir models/ [`89976c4`](https://github.com/janosh/matbench-discovery/commit/89976c4d10405999fd217c2ad7855273d2708c1c)
- add usage example code fence and WBM summary column glossary to how-to-use/+page.svx [`5405005`](https://github.com/janosh/matbench-discovery/commit/540500586e7cf753f780fb52a951d29f25234d50)
- add kwarg intersect_lines: str | Sequence[str] = () to precision_recall_vs_calc_count() [`39fa65a`](https://github.com/janosh/matbench-discovery/commit/39fa65a7422fa3554546f33dadeeddd340a9e2ba)
- refactor hist_clf_vary.py [`d5422bd`](https://github.com/janosh/matbench-discovery/commit/d5422bd5d9e4b7d7f6a5c90a58ded1e30ae9371c)
- add models/voronoi/join_voronoi_features.py [`b3c3aba`](https://github.com/janosh/matbench-discovery/commit/b3c3abaf56a12e96fe61bf4c6a8742732deb9fef)
- add models/voronoi/train_voronoi_rf.py [`65d1b54`](https://github.com/janosh/matbench-discovery/commit/65d1b54fd7c9b23b2049bc14bd2f545b8281e5aa)
- file tables and improved wording in data/wbm/readme.md [`d491439`](https://github.com/janosh/matbench-discovery/commit/d491439654a7ab3b2e7a710256546d9c19b20267)
- mv {mb->matbench}_discovery [`9fdab8c`](https://github.com/janosh/matbench-discovery/commit/9fdab8cb304b8d451104a21463ff86605172744d)
- update all plot scripts to use new 2022-10-19-wbm-summary.csv [`8d9e346`](https://github.com/janosh/matbench-discovery/commit/8d9e346d6bc52a509059cffa9fbe19dfe911b5fe)
- improve test_slurm_submit(), add tests/test_init.py [`da2337a`](https://github.com/janosh/matbench-discovery/commit/da2337a80f41eb0d4baf41943c1bab8b53ad892d)
- drop trajectories when joining slurm array m3gnet results [`c3c084b`](https://github.com/janosh/matbench-discovery/commit/c3c084b22677d2058a07360eba8dc6128ef4c5c1)
- add aflow wyckoff labels to 2022-10-19-wbm-summary.csv [`6450ebb`](https://github.com/janosh/matbench-discovery/commit/6450ebb45e3f9922f9628166cdc69bbcd0e0fc28)
- add scripts/hist_classified_stable_vs_hull_dist_models.py [`6030ef3`](https://github.com/janosh/matbench-discovery/commit/6030ef3b37d4aa8786b6bae1c121d42d84c8c6f5)
- add scripts/update_wandb_runs.py [`2779538`](https://github.com/janosh/matbench-discovery/commit/277953877f8e3eac8ee0c4f8ec9ae975de3610d6)
- add figures/2022-11-17-m3gnet-wbm-hull-dist-hist-batches.pdf [`de61b89`](https://github.com/janosh/matbench-discovery/commit/de61b89cde6ffc1e746aa1e88e0da55653ddf939)
- lower dft accuracy cone in hist_classified_stable_vs_hull_dist() [`8777870`](https://github.com/janosh/matbench-discovery/commit/877787046359e15bac05c234965b5d66be5e9f02)
- add test_rolling_mae_vs_hull_dist() to test_plot_funcs.py [`17df9d0`](https://github.com/janosh/matbench-discovery/commit/17df9d07eaada84567649918629ed105f6bab146)
- create no-structure CSVs of m3gnet and bowsr-megnet preds for faster loading used in load_df_wbm_with_preds() [`63b14aa`](https://github.com/janosh/matbench-discovery/commit/63b14aa82338366bd9344a2815ea798bac7e63f1)
- add slurm_submit_python() to use_cgcnn_ensemble.py and use_wrenformer_ensemble.py [`5d9a3b2`](https://github.com/janosh/matbench-discovery/commit/5d9a3b2b93e8df269ae6a4d37a9a1f28ed2cca3a)
- add models/voronoi/featurize_mp_wbm.py [`6932567`](https://github.com/janosh/matbench-discovery/commit/6932567ebb880f1084d1f6a9b5f8dfd21dd4180a)
- add slurm_submit_python() to featurize_mp_wbm.py [`784ee96`](https://github.com/janosh/matbench-discovery/commit/784ee96892c51149527d26339360418907d5f30e)
- make slurm_submit_python() kwargs partition, account non-optional [`d6c9a42`](https://github.com/janosh/matbench-discovery/commit/d6c9a4249f6b45ae019f040df0dd134bb8228a4f)
- record numpy + pytorch versions in train/test scripts [`7988f52`](https://github.com/janosh/matbench-discovery/commit/7988f52c580d220b0abb6b9c85df215e3973ac9a)
- slurm_submit() accept strings for slurm_flags, return timelimit, slurm_flags, pre_cmd as part of slurm_vars [`3a0173b`](https://github.com/janosh/matbench-discovery/commit/3a0173b1c5c2cb17e7f3956c2453f38fa77c7e3c)
- change plotly template to plotly_dark [`856c173`](https://github.com/janosh/matbench-discovery/commit/856c1736fc5ac754c7aeac448af3234e3cbd28e7)
- add GH actions that run pytest and markdown-link-check in CI [`92451da`](https://github.com/janosh/matbench-discovery/commit/92451da7ed00628d3d88616ab0405ec5d211f80a)
- rename e_above_mp_hull->e_above_hull_mp [`f25d91f`](https://github.com/janosh/matbench-discovery/commit/f25d91fd981f303b771dd8e1cee7d094f59b76af)
- centralize plot defaults into `mb_discovery/plot_scripts/__init__.py` [`f1cc667`](https://github.com/janosh/matbench-discovery/commit/f1cc6674c0847d7e37e1644527c6ee4c7fcda8d3)
- auto-regenerate API docs on production builds [`9a59191`](https://github.com/janosh/matbench-discovery/commit/9a5919149d64a4f301a5c950bf613ef2edc4c1a0)
- add df metadata to slurm_array_{m3gnet,bowsr}_wbm.py run_params [`f127a9e`](https://github.com/janosh/matbench-discovery/commit/f127a9ea60b971c54b61b0a50aca1959d5b0c917)
- set isort known_third_party = wandb [`da42037`](https://github.com/janosh/matbench-discovery/commit/da420373247db9beb5c0e3b96be61bdbd360a3db)
- wrap bowsr.optimize() in try/except [`8219c43`](https://github.com/janosh/matbench-discovery/commit/8219c4321dbe7811fc03d74981146b29720df0ce)
- more refactoring of rhys plotting scripts for clearer variable names [`a16b46a`](https://github.com/janosh/matbench-discovery/commit/a16b46a56b7a5083d4aa12ce12741cf87c252edf)
- fix models/bowsr/test_bowsr.py passing unrelaxed, not bowsr-relaxed structure to megnet [`0a2284a`](https://github.com/janosh/matbench-discovery/commit/0a2284ad14db848c500165c0203b56519a06809d)
- add m3gnet and bowsr-megnet to plot moving_hull_dist_mae_compare_models.py [`0ea1ff3`](https://github.com/janosh/matbench-discovery/commit/0ea1ff3d182e08e4babc95e3062f7d9fd9ea9109)
- add m3gnet/plots/2022-08-16-m3gnet-wbm-hull-dist-hist.pdf [`f50e1b3`](https://github.com/janosh/matbench-discovery/commit/f50e1b3dd9cf98be094f7fa3269c7e548756d1e9)
- fix models/voronoi/featurize_mp_wbm.py featurizer.set_n_jobs(1) [`8508c38`](https://github.com/janosh/matbench-discovery/commit/8508c38dafc07e22774d445fe4f9270a23896799)
- fix landing page clf metrics plot not applying inline styles [`89a33b3`](https://github.com/janosh/matbench-discovery/commit/89a33b3eaf58d8a8b9c1e3b47e8eeff0cef3a101)
- update wrenformer preds CSV path [`612d308`](https://github.com/janosh/matbench-discovery/commit/612d308e776d0d74f0790cb0d98bb0f6e7137a4d)
- fix slurm_array_m3gnet_relax_wbm.py wandb project m3gnet->matbench-discovery [`ba932c2`](https://github.com/janosh/matbench-discovery/commit/ba932c2038730586d68f09a3441a1b950edf86f5)
- matbench_discovery/plot_scripts/{moving_hull_dist_mae_compare_models -> rollng_mae_vs_hull_dist_all_models}.py [`b292e9b`](https://github.com/janosh/matbench-discovery/commit/b292e9b334803b61382adfa57288d1a15e9bfbcd)
- rename data files -all-mp-.../-mp-all-... to just -mp- [`9a41f7b`](https://github.com/janosh/matbench-discovery/commit/9a41f7ba86571935ad3dfd9a07874d507d7e09e1)
- add task_type variable to toggle between relaxing initial and final WBM structures in slurm_array_m3gnet_relax_wbm.py [`7006822`](https://github.com/janosh/matbench-discovery/commit/7006822ed5dcb30fdee1eae4b5c38f6d0219edf9)
- fix predict_from_wandb_checkpoints() didn't return ensemble_metrics due to missing target_col [`5804d13`](https://github.com/janosh/matbench-discovery/commit/5804d13b4b6dd2e4f8cc0a38aee691f9cdca3e43)
- mkdir data/mp and move some PPD pickles and MP CSEs in there [`8a8aac6`](https://github.com/janosh/matbench-discovery/commit/8a8aac65886dfcc2fce89a3b08a35364b89516c9)
- fix bad import in train_cgcnn [`1859e85`](https://github.com/janosh/matbench-discovery/commit/1859e858be8bb6aa2da92a0d906efec161c22669)
- `matbench_discovery/__init__.py` define CHECKPOINT_DIR = f"{ROOT}/wandb/checkpoints" [`4f1e5b6`](https://github.com/janosh/matbench-discovery/commit/4f1e5b6a8ead955af00730213f8271997100b5be)
- add ml_stability/m3gnet/plots/2022-08-02-m3gnet-wbm-hull-dist-hist.pdf [`1c3cc92`](https://github.com/janosh/matbench-discovery/commit/1c3cc92bf1f7c36c157bb1e1d9d71a0ef2cf2c63)
- slurm_submit_python() print sbatch command at submit time and in slurm job [`7b0918a`](https://github.com/janosh/matbench-discovery/commit/7b0918acd76b19cbeafac61ddadb64430399f0a2)
- remove wandb.login() calls, seems enough to do it once when initially running on new machine [`bac8551`](https://github.com/janosh/matbench-discovery/commit/bac85510f815d1a698e3f253ede9ec9660b95c7e)
- replace figshare wbm-steps-summary.csv imports with data/wbm/2022-10-19-wbm-summary.csv [`73655f6`](https://github.com/janosh/matbench-discovery/commit/73655f6051f4f7ac84f7a69d9fbc025528d8dbc5)
- mv matbench_discovery/plot_scripts -> scripts [`5860a5e`](https://github.com/janosh/matbench-discovery/commit/5860a5e52bec8b117ef708f1d28d18076227a9ab)
- migrate matbench_discovery/build_phase_diagram.py to new data/wbm/2022-10-19-wbm-cses+init-structs.json.bz2 [`f5e755e`](https://github.com/janosh/matbench-discovery/commit/f5e755eb85cc1ce843e421e9e207f029a6879967)
- fix path issue on case-sensitive file systems [`5e9f5df`](https://github.com/janosh/matbench-discovery/commit/5e9f5df44b4e238948e41760db9efc9d1791d954)
- rename col e_above_{->mp_}hull in data/2022-06-11-from-rhys/wbm-e-above-mp-hull.csv [`105e468`](https://github.com/janosh/matbench-discovery/commit/105e468f05afe24c1f8b7cd3049ef3ec1e175fd3)
- fill readme with project goals [`c369d18`](https://github.com/janosh/matbench-discovery/commit/c369d1819f789afbde2674e9ca11bfc4e50f7e49)
- improve package structure [`2be7bc3`](https://github.com/janosh/matbench-discovery/commit/2be7bc399955691b93867e9980ed7a3fc80ba12e)
- more code clean up [`b957855`](https://github.com/janosh/matbench-discovery/commit/b95785543f4c8a5cb24f8f1ba931b040d22724d8)
- rename hist_classified_stable_as_func_of_hull_dist() to hist_classified_stable_vs_hull_dist() [`24cab3d`](https://github.com/janosh/matbench-discovery/commit/24cab3d236fa8a36cc3e473c63d4ee4f970b9830)
- set python_requires>=3.9 so we can use | operator for dict merge [`03c6694`](https://github.com/janosh/matbench-discovery/commit/03c6694243a923645e77071494a6710a8e1457de)
- git rm --cached -r data/2022-06-11-from-rhys/ [`44d5133`](https://github.com/janosh/matbench-discovery/commit/44d5133769b1a572cb331a6048286c4d7804fc60)
- add test dep pytest-markdown-docs to test python code fences in markdown/svx docs [`359dfae`](https://github.com/janosh/matbench-discovery/commit/359dfae52a224f3df12dab9b1529ae32a9107edd)
- slurm_submit_python() don't print cmd if running slurm interactively [`3b2be74`](https://github.com/janosh/matbench-discovery/commit/3b2be7417a9d57fe2807e89fded77249362db8bf)
- mv ml_stability/{stability_plot_scripts->plots} [`c2a45b3`](https://github.com/janosh/matbench-discovery/commit/c2a45b3968a2904e5d3be7668ef76a71b8b8f66d)
- update file paths to CSV files in data/2022-06-11-from-rhys/ [`a9645b7`](https://github.com/janosh/matbench-discovery/commit/a9645b7aadbca26b29d8af0b94a5c3969f62e577)
- remove figures/ dir [`bf7f53a`](https://github.com/janosh/matbench-discovery/commit/bf7f53af2fe47e168b203663995faec332d51f2b)
- tweak plt.rc params [`1fb2149`](https://github.com/janosh/matbench-discovery/commit/1fb214922a7f6d6ef92892d07cf63e095db66fa4)
- dissolve dir models/wrenformer/m3gnet_train_set [`8acba18`](https://github.com/janosh/matbench-discovery/commit/8acba18161ab16487a3506fd8d75f4a11ed61aee)
- big file rename: all model scripts now named train|test_{model_name}.py [`06911dc`](https://github.com/janosh/matbench-discovery/commit/06911dcf151ded05a82205d24a8723158cc0fa90)
- add several new figures [`88dd6b4`](https://github.com/janosh/matbench-discovery/commit/88dd6b426322f669f8fed35ce0c2a54485572d44)
- data/2022-06-11-from-rhys/process_wbm_cleaned.py add warning about baked-in energy corrections in rhys' ComputedStructureEntries [`e5b099c`](https://github.com/janosh/matbench-discovery/commit/e5b099c54e632bffa08d7564bcc518fbbffb786f)
- improve readability of moving MAE scripts [`e13d624`](https://github.com/janosh/matbench-discovery/commit/e13d6244ebf83e5309480b493252eb7c72af118f)
