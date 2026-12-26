# MD benchmark metric design

Rationale for the molecular-dynamics (finite-temperature) task metrics, which score how well an MLIP's NVT trajectory reproduces the ab-initio MD references (DynaMat v1.0, 8 scored systems, 300–1500 K) on structural, dynamical and thermodynamic observables. Records what each metric measures, its virtues and flaws, its current discriminating power across models, and open questions. The public reference artifact intentionally omits energies and forces so it cannot serve as a supervised validation set; energy/force RMSEs remain displayable private-label diagnostics computed only by maintainer infrastructure.

## Metrics at a glance

| metric                  | measures                      | form                                                            | better |
| ----------------------- | ----------------------------- | --------------------------------------------------------------- | ------ |
| `energy_rmse`           | private energy diagnostic     | RMSE of mean-subtracted per-atom energy fluctuations (meV/atom) | lower  |
| `force_rmse`            | private force diagnostic      | RMSE of forces on reference frames (meV/Å)                      | lower  |
| `rdf_error`             | radial structure              | L1 of `g(r)` deviations ÷ distance to ideal gas, %              | lower  |
| `adf_error`             | bond-angle structure          | W1 of bond-angle dist. ÷ distance to `sin θ` background, %      | lower  |
| `vdos_error`            | vibrational dynamics          | W1 of normalized VACF power spectra ÷ σ_ref (band-clipped), %   | lower  |
| `pressure_mae`          | mean stress bias              | `abs(mean(P_ref) − mean(P_pred))` (GPa)                         | lower  |
| `pressure_wasserstein`  | pressure distribution         | W1 between pressure distributions (GPa)                         | lower  |
| `pressure_error` (E_P)  | pressure distribution overlap | L1 histogram non-overlap, %                                     | lower  |
| `pressure_score`        | pressure component of CMDS    | mean over systems of `s / (s + W1)`, [0,1]                      | higher |
| `combined_score` (CMDS) | aggregate                     | weighted mean of vdos/adf/pressure + speed subscores, [0,1]     | higher |

`rdf_error` is still computed and shown on model detail pages but hidden from the leaderboard and excluded from CMDS: across the 54 active models of the December 2026 rerun it has Spearman r = 0.91 with `vdos_error`, 0.95 with `adf_error` and 0.94 with `force_rmse`, so it double-counts structural accuracy.

**Paper lineage.** `rdf_error`, the pressure metrics (`pressure_mae`, `pressure_error`) and `vdos_error` track the reference paper's MD observables, though `vdos_error` swaps the paper's L1 spectral overlap for a W1/σ_ref distance (see below). `adf_error` and `combined_score` (CMDS) are Matbench _additions_. Single-point energy/force RMSEs require private supervised AIMD labels and are intentionally excluded from CMDS.

## Discriminating power

(N = 54 active models of the December 2026 rerun, 8 scored systems. The W1 vs L1 and leave-one-out experiments further down predate it: they used 33-36 models, 17 systems, 0.25 fs rollouts with a 25 fs Nose-Hoover chain and no equilibration crop.)

| metric                 | min  | max   | mean | CV (std/mean) | note                                                                |
| ---------------------- | ---- | ----- | ---- | ------------- | ------------------------------------------------------------------- |
| `energy_rmse`          | 0.30 | 6.70  | 0.93 | **1.03**      | private-label diagnostic                                            |
| `force_rmse`           | 27.8 | 190.9 | 65.1 | 0.54          | private-label diagnostic                                            |
| `rdf_error`            | 1.97 | 13.93 | 3.34 | 0.66          | moderate                                                            |
| `adf_error`            | 0.83 | 9.83  | 1.78 | 0.93\*        | \*outlier-driven (CHGNet 8.7%, M3GNet 9.8%; rest 0.8–4.0%, CV 0.48) |
| `vdos_error`           | 3.2  | 26.1  | 7.1  | 0.66          | moderate                                                            |
| `pressure_mae`         | 0.26 | 1.46  | 0.48 | 0.42          | moderate                                                            |
| `pressure_wasserstein` | 0.28 | 1.46  | 0.49 | 0.40          | moderate                                                            |
| `pressure_error`       | 35.0 | 81.3  | 49.7 | 0.22          | low                                                                 |
| `pressure_score`       | 0.32 | 0.69  | 0.56 | 0.14          | compressed (it is a [0,1] score)                                    |
| `combined_score`       | 0.61 | 0.85  | 0.73 | 0.07          | compressed (it is a [0,1] score)                                    |

Cross-metric Pearson `r`: `adf↔rdf` 0.99, `rdf↔vdos` 0.95, `adf↔force` 0.87; `pressure_error↔force` 0.77, `↔rdf` 0.65, `↔vdos` 0.70. The structural/dynamical metrics are highly correlated with each other and with force RMSE. Pressure is the most independent.

## Distance metric: L1 overlap vs Wasserstein-1 (W1)

Several metrics compare two area-normalized 1-D distributions (spectra/histograms), using one of two distances with very different behavior:

- **L1 (overlap)** = `∫|f_ref − f_pred|`: a _vertical_, pointwise difference, the "% non-overlapping area". Only credits mass that lands in the _same_ bin.
- **W1 (earth-mover)** = `∫|CDF_ref − CDF_pred|`: a _horizontal_ transport distance, the work (mass × distance) to reshape one distribution into the other.

**Key behavioral difference: saturation/inversion vs monotonic growth.** Synthetic test (reference bands at 5 & 15 THz, both shifted by Δ):

| shift Δ (THz) | L1 (%)   | W1 (THz) |
| ------------- | -------- | -------- |
| 0.25          | 14.5     | 0.25     |
| 1.0           | 53.4     | 1.00     |
| 2.0           | 84.9     | 2.00     |
| 5.0           | 99.9     | 5.00     |
| 10.0          | **57.6** | 10.00    |

W1 is exactly monotonic. **L1 saturates by ~5 THz and then _decreases_**: a grossly shifted distribution scores _better_ than a mildly shifted one because the displaced peak accidentally re-overlaps the reference. So L1 not only loses resolution on large shifts, it can **invert rankings**. This matters because the dominant structural/dynamical failure mode (bond-length, bond-angle, phonon softening/hardening) is a _shift_.

W1 virtues/flaws:

- **+** grows with how far mass moved, so it resolves shifts that L1 cannot; also captures broadening monotonically (not blind to peak shape).
- **−** unbounded (axis units), so it needs normalization (see below).
- **−** distance-weighting makes it sensitive to far-tail mass: a small spurious peak far out, or estimation noise, is penalized heavily and even ranked by _where_ the noise lands. **Mitigation:** clip the distribution to the physically meaningful band before computing W1 (e.g. to 99.9% of reference power); in synthetic tests this drives the tail-noise contribution to ~0 while preserving shift sensitivity.

**Normalizing W1 to a bounded, comparable score:**

- where a "featureless" reference exists, divide by the distance to it, giving the bounded "fraction of the way to random" (ADF uses `W1(ref,pred)/W1(ref, sin θ)`; RDF's analog is the ideal gas `g = 1`).
- otherwise divide by the reference's own scale, `W1/σ_ref` (its spectral/distribution std): dimensionless and scale-invariant, capped at 1 (score 100). A zero-spread reference scores 0 for an exact match and 100 otherwise.

L1 virtues/flaws:

- **+** bounded in [0, 100%] and robust: each unit of misplaced mass contributes the same regardless of location (insensitive to far-tail noise).
- **−** saturates and can invert rankings on shifts (above); blind to _how far_ mass moved.

## Reference selection

The December 2026 benchmark scores the same 8 of 17 DynaMat v1.0 systems for every model. The comparison needs consistent electronic structure settings and a continuous trajectory with enough time at equilibrium to distinguish models. The table explains why the other nine systems are outside this scoring set.

| Reference systems             | Reason for exclusion                                                                                                                                                                         |
| ----------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Anthracene, picene, tetracene | The original simulations used different DFT settings from the inorganic references. DynaMat is repeating them with the same VASP settings.                                                   |
| Naphthalene, pentacene        | Each trajectory joins two independent simulations. The jump in atomic positions at the join creates an artificial spike in the velocities used to calculate the vibrational spectrum (vDOS). |
| bulkCuZrAl                    | Two simulations meet at frame 1,418. The jump dominated the spectrum, giving every model a `vdos_error` between 50.2% and 51.2%. The first continuous segment lasts only 1.42 ps.            |
| bulkCuAu                      | The trajectory lasts 1.25 ps. As with the first segment of bulkCuZrAl, the model rankings depend strongly on which frames are scored.                                                        |
| MAPbBr3                       | The average temperature was 296 K, but the atoms did not share kinetic energy evenly over the 30 ps run. Hydrogen stayed at 390–425 K while lead and bromine stayed at 100–170 K.            |
| bulkPt3Co                     | Temperature oscillations persisted throughout the run. The 1st and 99th percentiles were 44 and 897 K. Skipping the beginning of the trajectory cannot remove those oscillations.            |

### How the references were checked

**Continuity.** The root mean square displacement of atoms between consecutive frames jumped to 22–52 times its median at the joins. Continuous references peaked at 2.8 times the median. The runner and reference converter stop for inspection when `metrics.md.find_splices` detects a step above five times the median.

**Duration.** For bulkCuAu and bulkCuZrAl, the median model error in the radial distribution function (`rdf_error`) was smaller than the difference between the two halves of the reference itself (2.87 vs 7.1 and 2.47 vs 3.6, respectively). In bulkCuZrAl, shifting the scoring window changed the error by 0.24–0.46, more than the 0.19 spread across models. Rank correlations before and after the equilibration cut were 0.75–0.83. Temperature and pressure settled within about 0.5 ps in both systems, leaving too little data for a reliable comparison.

Duration alone does not determine inclusion. Both short bulkLiMgAlZnSn references remain in the benchmark. At 600 K, the median model `vdos_error` after equilibration was 4.46, compared with 1.38 between the two halves of the reference. At 900 K, the median was 1.58. The split-half comparison was not measured at 900 K.

**Equilibrium.** The temperature measurements above motivated the exclusions. Model scores help show the effect. For MAPbBr3 every model had at least 15% error in both RDF and vDOS. The coefficient of variation across models for `rdf_error` was 0.07, compared with 0.37–1.2 for the other systems. For bulkPt3Co the temperature standard deviation was 276 K, compared with about 24 K expected at equilibrium. All models had 86–100% pressure error, and the vDOS error floor was 43%.

Across 57 models, each system’s errors were compared with the mean over the other nine systems considered at this stage. The Spearman rank correlation for bulkPt3Co’s pressure error was −0.65 (others −0.29 to 0.44). MAPbBr3’s vDOS correlation was 0.09 (others 0.29–0.80). Low agreement alone would also flag equilibrated systems such as bulkAu at 1500 K, whose correlations were 0.13 for RDF and 0.24 for ADF.

**Earlier runs.** `metrics.md.DROPPED_REFERENCE_SYSTEMS` lists the nine exclusions. Rescoring preserves their rows in older CSVs. Scoring, coverage and protocol checks ignore those rows, including any `load_time_sec` and `n_processes` recorded there when a resumed process loaded the model for an excluded system.

## Scoring window

RDF, ADF, vDOS and the pressure metrics score the reference and the rollout on the same closed time interval `[t_crop, t_match]` (`metrics.md.scored_frame_windows`). `t_match` is the largest time on the trajectories' common (LCM) frame grid that both reach. `t_crop = min(1 ps, t_match / 4)`, rounded down to that grid, is an equilibration crop dropped from both alike. The private-label `energy_rmse` and `force_rmse` are single points on reference frames and use no window.

- **Why crop**: a rollout starts from its reference's first frame, mostly an ideal lattice with freshly drawn velocities, so both trajectories open with a start-up transient that is not equilibrium sampling. The crop is symmetric because the transient is shared: cropping only one side would compare different intervals.
- **Why the 25% cap**: two scored references are shorter than 4 ps (bulkLiMgAlZnSn at 900 K and 600 K, 2.18 and 3.01 ps), so a flat 1 ps would discard up to 46% of them. The cap keeps ≥ 75% of every matched span: they lose 0.55 and 0.75 ps.
- **Effect**: mainly on the pressure metrics of the two short references, where most of the uncropped pressure variance is the shared transient (reference pressure SD over the whole window vs after the crop: bulkLiMgAlZnSn 0.189 vs 0.102 GPa at 600 K and 0.308 vs 0.129 GPa at 900 K). For RDF, ADF and vDOS, cropping the first interval moved scores about as much as cropping the same number of frames from the end, i.e. within window-length noise.
- **Not fixed by the crop**: a single Nose-Hoover thermostat rings at an amplitude set by the initial velocity draw, and that ringing persists for the whole trajectory, so it stays in the scored window, as does the seed-to-seed spread it causes.
- **Publication checks.** The evaluator and reproducibility scorer check each row's `scoring_protocol`, `equilibration_fs` and `scored_span_fs` against the DynaMat reference. A rollout that stops as soon as a short reference ends would cover the right frames but understate the runtime. New submissions therefore also record `rollout_duration_fs`, measured from the first and last saved frames, and must run the full 20 ps. The December 2026 files predate this column. To regenerate a run's CSVs on CPU, use `uv run scripts/run_md.py --model <model> --rescore --out-dir <run-dir>`.

## Per-metric notes

- **`energy_rmse`**: private-label mean-subtracted fluctuation RMSE. The mean subtraction removes the absolute-energy offset, which is not comparable across systems with different DFT energy zeros (all-electron vs PAW). It also makes the metric **functional-agnostic**: energy _fluctuations_ stay comparable across a change of reference DFT functional (e.g. the planned PBE → r2SCAN migration), where absolute energies shift but the ensemble-relevant fluctuations are preserved. Excluded from CMDS because the public reference artifact omits energies.

- **`force_rmse`**: private-label force diagnostic; improves systematically across model generations and correlates strongly with the structural/dynamical observables. Excluded from CMDS because the public reference artifact omits forces.

- **`rdf_error`**: L1 of `g(r)` deviations normalized by distance to the ideal gas, with a minimum-image radial cutoff. Flaws: global all-pair pooling can hide minority-environment failures, and L1 saturates on bond-length shifts. A W1 form (on the pair-distance density `∝ r²ρg(r)`, normalized by the ideal-gas distance) is the shift-sensitive alternative but requires reformulating away from `g(r)`, which is a ratio, not a density.

- **`adf_error`**: angular complement to the RDF over species-aware covalent-radius bonded triplets, deliberately using **W1** to resolve angular shifts like tetrahedral 109.5° → square-planar 90° without saturating. Flaws: (1) global triplet pooling weights common coordination environments by raw count, hiding minority failures; (2) its 0.99 correlation with RDF limits its _independent_ signal; (3) its spread is driven by two outliers, CHGNet and M3GNet. A per-unordered-species-triplet form (support-weighted, missing reference triplet → 100%) is a candidate to surface minority-environment errors and decorrelate from RDF.

- **`vdos_error`**: **W1** between Hann-windowed VACF power spectra of finite-difference velocities, both taken on the trajectories' common (LCM) frame grid so the central difference damps each mode by the same sinc²(ωh) (differencing each at its own spacing scored a perfect model up to 26% on the H-rich systems), area-normalized, normalized by the reference spectral std `σ_ref` and capped at 100%, after clipping the reference tail beyond 99.9% of its cumulative power. Chosen over the former L1 overlap because the dominant failure mode is a _shift_, where L1 saturates/inverts (quantified in "W1 vs L1 for vDOS" below). Sensitive to the saved-frame interval `dt_fs` (velocities ∝ 1/dt, so a wrong `dt_fs` rescales the frequency axis); guarded by an equipartition-temperature sanity check on the reference. A reference that concatenates independent runs breaks it: the velocity spike at the join dominates the spectrum (the DynaMat bulkCuZrAl, naphthalene and pentacene files score 100%, 47% and 19% against themselves with the jump bridged). `metrics.md.find_splices` detects such joins as frame-to-frame steps above 5× the median (clean references peak at 2.8×, the joins are 22-52×), so naphthalene and pentacene are dropped. bulkCuZrAl is dropped too: its first run is too short to score (see [Reference selection](#reference-selection)).

- **pressure**: `P = −tr(σ)/3`, in three views:
  - `pressure_mae = |mean(P_ref) − mean(P_pred)|` (mean-stress bias). No frame-by-frame pairing: reference and MLIP trajectories are independently thermalized, so paired instantaneous pressures decorrelate and a paired MAE measures fluctuation noise, not model quality.
  - `pressure_wasserstein`: W1 of the pressure distributions (GPa); robust to frame decorrelation, captures both mean offset and width, and does **not** saturate.
  - `pressure_error` (E_P) reports the fraction of the two histograms that does not overlap. It remains available for comparison with the paper. It saturates when the distributions are disjoint, and the most extreme pressure in either trajectory determines the bin width.

  Pressure is the least correlated with the other observables and the hardest to predict (often attributed to noisy stress labels in large training sets).

## Combined score (CMDS)

CMDS is a weighted mean from 0 to 1. Higher scores indicate better agreement or faster runs. The site calculates CMDS from the model YAMLs so readers can adjust the [default weights](../../../lib/labels.ts) without rerunning simulations.

| Component                     | Weight | Score                                                          |
| ----------------------------- | -----: | -------------------------------------------------------------- |
| Vibrational density of states |    30% | `1 − vdos_error / 100`                                         |
| Pressure                      |    30% | `pressure_score`: mean over systems of `s / (s + W1)`          |
| Angular distribution          |    20% | `1 − adf_error / 100`                                          |
| Speed                         |    20% | Linear in log runtime, clamped to 1 at 800 s and 0 at 55,000 s |

**Why pressure uses Wasserstein distance.** In a synthetic test with 19,001 frames, adding a 1 GPa bias to the reference gave 100% histogram error. Replacing just the first predicted pressure with 200 GPa widened the bins enough to reduce that error to 0.0053%. The Wasserstein distance (W1) increased from 1 to 1.0105 GPa. To reproduce the test, use `np.random.default_rng(42).normal(0, 0.1, 19001)` for the reference and compare both predictions with `metrics.md.calc_pressure_metrics`.

**Scale.** For each of the eight reference trajectories, take the population standard deviation of pressure in its scored window. The arithmetic mean of those eight values is `s = 0.292112 GPa` (rounded to six decimal places, `metrics.md.PRESSURE_SCALE`). A perfect match scores 1, a distance of `s` scores 0.5, and larger distances continue to reduce the score. The scale stays fixed as models enter the benchmark.

**Why each system is scored before averaging.** W1 is in GPa, and Ag, Au and Cu differ from their references by 0.5–1.2 GPa where most other systems differ by less than 0.1. In a mean of W1 these three metals make up 83% of the error (sum of per-system medians) and 70% of the differences between models. Scoring first bounds what one system can cost.

| system          | share of W1 | share of model differences, mean W1 | same, `pressure_score` | median bias (GPa) | models above the reference |
| --------------- | ----------: | ----------------------------------: | ---------------------: | ----------------: | -------------------------: |
| Au              |         37% |                                 26% |                     1% |              1.17 |                   56 of 57 |
| Ag              |         29% |                                 24% |                     4% |              0.93 |                   57 of 57 |
| Cu              |         17% |                                 19% |                    20% |             -0.46 |                    9 of 57 |
| MoS2            |         10% |                                 14% |                    14% |              0.23 |                   46 of 57 |
| LiMgAlZnSn 900K |          2% |                                  6% |                    19% |              0.03 |                   39 of 57 |
| LiMgAlZnSn 600K |          2% |                                  7% |                    21% |              0.03 |                   39 of 57 |
| CsSnI3          |          2% |                                  2% |                    12% |             -0.05 |                    8 of 57 |
| TiSe2           |          1% |                                  1% |                     8% |              0.00 |                   31 of 57 |

**Shared bias in Au and Ag.** 56 of 57 models put Au at a higher pressure than the reference and all 57 do so for Ag. In Au the error has no rank correlation with force RMSE (−0.04, against 0.27–0.51 for the other systems). The likely cause is the training data, not the reference. [Materials Project](https://docs.materialsproject.org/methodology/materials-methodology/calculation-details/gga+u-calculations/pseudopotentials) calculations, and so MPtrj, use the `Au 06Sep2000` and `Ag 06Sep2000` pseudopotentials. VASP's 52, 54 and 64 libraries, including the one DynaMat used, have `Au 04Oct2007` and `Ag 02Apr2005`. `Cu_pv` is the same in all of them, and Cu has no such shared bias. Figure 4 of the [DynaMat paper](https://arxiv.org/abs/2607.03433) agrees: its MPtrj, Alexandria and OAM models miss Au by at least 1.06 GPa, while MACE-MH-1-OMAT and both UMA models, which predict stresses at OMat24's newer settings, miss it by 0.10–0.30 GPa. Recomputing the same frames with both pseudopotentials would confirm it.

In `pressure_score` Au and Ag lower every current model by a similar amount and barely affect the ranking. A model that predicts stresses at the newer settings would gain about 0.09 from them (0.03 in CMDS) for matching the reference's pseudopotentials.

**Why one scale for all systems.** Dividing by each system's own pressure spread would tie the score to choices unrelated to accuracy: the spread shrinks as the supercell grows and includes thermostat oscillations. The low-spread systems would also score mostly noise: the two halves of the 900 K LiMgAlZnSn reference score 0.66 against each other with its own scale and 0.81 with the common one.

**Limits.** The systems are balanced over the whole field, not among the best models. In the top 28 by `pressure_score`, Cu makes up 58% of the differences. The score is also noisier than one of the mean W1: ranking models by the first and the second half of their rollouts gives a Spearman correlation of 0.92 (0.62 in the top 28), against 0.98 (0.91) before. Most of that noise comes from the two LiMgAlZnSn references, which are 2–3 ps long. The halves of a model typically differ by 0.017, or 0.005 in CMDS, so small gaps between neighbors mean little.

**Effect on rankings.** Compared with scoring the mean W1, 44 of 54 active CMDS ranks change (Spearman 0.982). The top two stay in order. BAM-MP-DeNS falls furthest, from 36th to 49th, and Eqnorm MPtrj rises furthest, from 40th to 34th.

**Speed.** Sum rollout wall times across systems. Models without a recorded runtime have no CMDS unless the speed weight is zero. The bounds reflect the December 2026 field and stay fixed as models enter the benchmark.

The December 2026 rerun uses 46 measured times and 11 estimates (`cost.source: estimated`). The full-run timer includes initialization and lazy compilation during the rollout. It excludes model loading and metric evaluation. Two HyFF estimates adjust for a redundant stress evaluation. Nine estimates use short timing windows on the same NERSC A100-PCIE-40GB as the shared runs. These windows omit startup costs. The per-system result CSVs retain the full-run times. Hardware differences remain.

**Reproducing the nine shared-GPU estimates.** Run `uv run --no-project scripts/data/md_cost_estimates.py` from the repository root. The [timing table](../../../../../scripts/data/md_cost_estimates.csv) records steps/s for each model and system. Divide 20,000 by the measured rate, apply the sharing adjustment below where needed, sum the eight durations and round once to whole seconds.

- **54 idle windows.** After 150 warm-up steps, time 500 steps while other jobs report 0% GPU utilization. This covers all eight systems for GRACE-1L-OAM, GRACE-2L-MPtrj, GRACE-2L-OAM, GRACE-2L-OAM-L, M3GNet and Mena-LAM-6, plus six for GRACE-3L-OAM-L. No full idle run checks the extrapolation.
- **18 shared windows.** Divide the projected time by 1.75 for both TACE models (no idle window long enough) and GRACE-3L-OAM-L on both LiMgAlZnSn systems (insufficient free memory on the idle GPU). These windows are separate from the full shared runs.
- **Calibration.** Divide the idle rate by each of three shared rates on CsSnI3, Au and LiMgAlZnSn at 600 K for each control. Exclude all three GRACE-2L-OAM-L CsSnI3 windows because the first window included XLA compilation. Two gave negative rates and the third a ratio of 0.444. Retain the raw entries for inspection. Mena-LAM-6 averages 1.592021 across nine ratios and GRACE-2L-OAM-L averages 1.897176 across six. Weight the controls equally. The applied factor follows from averaging their two-decimal means (1.59 and 1.90) and rounding 1.745 half-up to 1.75. Averaging at full precision gives 1.744598. Using that instead would change TACE-OAM-L from 7,793 to 7,817 s and leave all active ranks unchanged.
- **Spread.** The 15 retained ratios span 1.4482–2.0541. Applying those endpoints to the shared windows moves TACE-OAM-L between 6,639 and 9,417 s (13th to 17th). Both TACE estimates depend entirely on the adjustment. This range describes sensitivity only. A separate GRACE-3L-OAM-L comparison on CsSnI3 gave 4.17, well outside the control range.

**Sensitivity to timing estimates.** Using raw times for every estimate changes 37 of the 54 active ranks at the default weights. TACE-OAM-L moves from 14th to 32nd (7,793 s estimated vs 33,385 s measured, CMDS 0.7668 vs 0.6980). The raw timings include contention or extra work.

**What drives CMDS.** Pressure accounts for 84% of the average loss in the three fidelity components, vDOS for 14% and ADF for 2%. The pressure subscore explains 90% of the variance in the speed-free score. With default weights, the speed subscore explains 58% of the variance in CMDS and the pressure subscore explains 3% in separate linear fits. These figures cover the 54 active models in December 2026.

**Why use fixed scales?** In an earlier experiment with 34 models, recomputing min-max or z-score normalization after removing one model moved other models by up to four or three places, respectively. Fixed scales keep each model's score independent of the roster.

## Decisions (implemented)

- **W1 over L1 for shift-dominated distributions** (with band-clipping + a principled normalization): W1 is monotonic where L1 saturates/inverts. Adopt per metric on evidence, not blanket.
- **`vdos_error` = W1/σ_ref (band-clipped)**, replacing the L1 overlap for ~2× the discriminating spread and monotonicity (no rank inversion on phonon shifts). Unlike the experiment's raw-density variant, the shipped (mass-weighted) metric is _not_ less redundant with RDF (see results below).
- **`pressure_mae` = mean-stress bias**, not a frame-paired MAE (independent trajectories decorrelate).
- **CMDS** stays a simple weighted `[0,1]` mean score (observables + log-scaled speed, no roster-dependent calibration).
- **`adf_error`** uses W1 + background normalization; a minority-environment / per-triplet redesign is a candidate, gated on whether it adds signal independent of RDF.
- Input validation (finite/non-negative) on all distribution-error functions.

## Result: W1 vs L1 for vDOS (36 models)

Both metrics recomputed on identical spectra for every cached rollout at the time (36 models, vs the 33 with committed MD metrics used elsewhere):

| variant                    | CV (spread) | Spearman ρ vs L1 | Pearson r vs RDF | vs force |
| -------------------------- | ----------- | ---------------- | ---------------- | -------- |
| L1 overlap (former)        | 0.059       | —                | 0.90             | 0.89     |
| W1 raw (THz)               | 0.048       | 0.73             | —                | —        |
| **W1/σ_ref, band-clipped** | **0.121**   | 0.91             | 0.71\*           | 0.71\*   |

\*raw-density experiment variant. The **shipped** metric adds trapezoidal mass-weighting and is **0.95** vs RDF / 0.95 vs force on the 54 models of the December 2026 rerun (discriminating-power table), i.e. as redundant as L1.

- **~2× discriminating spread**: W1/σ_ref CV 0.121 vs L1 0.059. The σ_ref normalization is essential: _raw_ W1 in THz (CV 0.048) is no better than L1.
- **Redundancy reduction did _not_ survive to production**: the raw-density W1/σ here dropped the RDF correlation from L1's ≈0.90 to ≈0.71, but the shipped mass-weighted metric is back to 0.95. So W1's retained edge over L1 is spread and monotonicity, not independence.
- **Robust**: identical to 4 decimal places under Gaussian smoothing (corr 1.0000), so the far-tail-noise concern does not bite in practice once band-clipped.
- **Caveat**: W1 reshuffles the _top_ of the ranking (e.g. it promotes some older Tier-2 models that L1 rates mid-pack; worst models agree). It is not merely "same order, more spread", so a physical spot-check of the promoted/demoted models' spectra is still pending (see [Open questions](#open-questions--in-progress)).

**Force-RMSE cross-check (20 models with both vdos-variant and YAML force metrics).** How well each vDOS variant's model-level mean tracks force quality, using the raw-density experiment variants from the table above (the shipped mass-weighted metric is 0.95 vs force on the 54 models of the December 2026 rerun):

| variant                    | CV (spread) | Pearson r vs force | Spearman ρ vs force |
| -------------------------- | ----------- | ------------------ | ------------------- |
| L1 overlap                 | 0.059       | 0.88               | 0.88                |
| W1 raw (THz)               | 0.048       | 0.57               | 0.63                |
| **W1/σ_ref, band-clipped** | **0.121**   | 0.83               | **0.93**            |

W1/σ_ref band-clipped has both the highest spread _and_ the highest rank agreement with force RMSE; L1 edges it only on Pearson (linear) correlation. Raw unnormalized W1 is worse on every axis, so the σ_ref normalization does the work. This confirms W1/σ_ref (band-clipped) as the shipped vDOS metric. The two rank models nearly identically overall (L1 vs W1/σ Spearman 0.91), with differences concentrated at the top of the table.

## Open questions / in-progress

- **vDOS top-of-ranking spot-check**: W1/σ_ref is now the headline metric; a physical spot-check of the spectra of the models it promotes/demotes vs L1 is still advisable.
- **ADF**: per-species-triplet redesign to surface minority-environment errors (with RDF out of CMDS, ADF is the sole structural component, strengthening the case).
- **RDF**: optional W1 (pair-distance density) and species-resolved components, if it is ever to earn its way back into CMDS as an independent signal.
- **Energy-distribution W1**: a bounded 0–1 alternative to the energy-fluctuation RMSE (W1 between the sampled energy distributions, normalized like the other observables). Moot for the public leaderboard while energies are private-label diagnostics, but the natural form if energy metrics ever become public (e.g. via a released labeled subset).
