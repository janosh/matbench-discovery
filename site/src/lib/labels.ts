import { format_datetime } from 'svelte-widgets/table'
import { format_num, format_power_ten } from 'svelte-widgets/format'
import type { DiscoverySet, Label, OrgLogo, RerunTask } from '#lib/types.ts'
import score_scales from '$pkg/metrics/diatomics/score-scales.json'
import MODELING_TASKS from '$pkg/modeling-tasks.yml'
import { Meta, Microsoft } from 'svelte-widgets/icons'
import { strip_html } from 'svelte-widgets/utils'
import { capitalize } from 'matterviz/labels'
import { SPACEGROUP_NUM_TO_SYMBOL } from 'matterviz/symmetry'

// Check each label while keeping the group's literal keys
const label_group = <Key extends string>(labels: Record<Key, Label>) => labels

// Default CMDS/CDS weights and the CDS element roster size live here (not in
// combined-scores, which imports this module) so score descriptions can quote them.
export const DEFAULT_CMDS_WEIGHTS = {
  vdos_error: 0.3,
  adf_error: 0.2,
  run_time_sec: 0.2,
  pressure_score: 0.3,
} as const
// Preserve the established default weights used by published rankings.
export const DEFAULT_CDS_WEIGHTS = {
  accuracy: 4 / 9,
  geometry: 2 / 9,
  speed: 1 / 9,
  physicality: 2 / 9,
} as const
export const N_SCORED_DIATOMIC_ELEMENTS = 87
const pct = (weight: number): string => format_num(weight, `.0%`)
const { vdos_error, adf_error, run_time_sec, pressure_score } = DEFAULT_CMDS_WEIGHTS
const { accuracy, geometry, speed, physicality } = DEFAULT_CDS_WEIGHTS

// Plain-text label for exports, keeping sub/superscripts readable: E<sub>MAE</sub> -> E_MAE,
// R<sup>2</sup> -> R^2 (bare tag stripping would run them together as EMAE, R2)
export const plain_label = (label: string): string =>
  strip_html(
    label
      .replaceAll(/<sub>(?<sub>.*?)<\/sub>/g, `_$<sub>`)
      .replaceAll(/<sup>(?<sup>.*?)<\/sup>/g, `^$<sup>`),
  )

// "1y 2mo ago" / "3d from now" via svelte-widgets; missing or unparsable dates show N/A
export const format_relative_time = (date?: string, now_ms?: number): string => {
  const timestamp = Date.parse(date ?? ``)
  return Number.isNaN(timestamp) ? `N/A` : format_datetime(timestamp, `relative`, now_ms)
}

// Declare shared task defaults once; an explicit undefined omits an inherited field.
type MetricDefinition = Omit<Label, `key`> & { key?: string }
const metric_group = <Key extends string>(
  defaults: Partial<Label>,
  definitions: Record<Key, MetricDefinition>,
): Record<Key, Label> =>
  Object.fromEntries(
    Object.entries<MetricDefinition>(definitions).map(
      ([key, definition]): [string, Label] => {
        const label = { key, ...defaults, ...definition }
        for (const [field, value] of Object.entries(label)) {
          if (value === undefined) Reflect.deleteProperty(label, field)
        }
        return [key, label]
      },
    ),
  ) as Record<Key, Label>

export const DISCOVERY_METRICS = metric_group(
  { path: `metrics.discovery.unique_prototypes` },
  {
    Accuracy: {
      label: `Acc`,
      description: `Accuracy of classifying crystals as thermodynamically stable or unstable`,
      better: `higher`,
    },
    F1: {
      label: `F1`,
      description: `F1 Score: Harmonic mean of precision and recall for stable/unstable material classification`,
      range: [0, 1],
      better: `higher`,
    },
    DAF: {
      label: `DAF`,
      description: `Discovery Acceleration Factor measuring how much better ML models classify thermodynamic stability compared to random guessing`,
      better: `higher`,
    },
    Precision: {
      label: `Prec`,
      description: `Precision of classifying thermodynamic stability`,
      better: `higher`,
    },
    Recall: {
      label: `Recall`,
      description: `Recall of classifying thermodynamic stability`,
      better: `higher`,
    },
    MAE: {
      label: `MAE`,
      description: `Mean Absolute Error of predicted vs. DFT convex hull distance`,
      unit: `eV/atom`,
      better: `lower`,
    },
    R2: {
      label: `R<sup>2</sup>`,
      description: `Coefficient of determination`,
      better: `higher`,
    },
    RMSE: {
      label: `RMSE`,
      description: `Root Mean Squared Error`,
      unit: `eV/atom`,
      better: `lower`,
    },
    discovery_run_time_sec: {
      path: `metrics.discovery.cost`,
      property: `run_time_sec`,
      label: `t<sub>wall</sub>`,
      description: `Wall time to relax all 256,963 WBM structures one at a time, excluding model loading. Extrapolated from 1,000 sampled structures on one NVIDIA A100. Hover for the GPU and timing source. Times are not normalized across hardware`,
      unit: `s`,
      better: `lower`,
      format: `.3~s`,
      scale_type: `log`,
    },
    discovery_max_gpu_mem_gb: {
      path: `metrics.discovery.cost`,
      property: `max_gpu_mem_gb`,
      label: `VRAM`,
      description: `Peak GPU memory (torch CUDA allocator high-water mark) while relaxing WBM structures, including the 10 largest. Blank for JAX models`,
      unit: `GB`,
      better: `lower`,
      format: `.3~g`,
      visible: false,
    },
  },
)

export const METADATA_COLS = label_group({
  model_name: {
    key: `Model`,
    label: `Model`,
    pin: `left`,
    sortable: true,
    better: undefined,
  },
  training_sets: {
    key: `Training Set`,
    label: `Training Set`,
    description: `Size of and link to model training set`,
  },
  targets: {
    key: `Targets`,
    label: `Targets`,
    description: `Target property used to train the model`,
  },
  benchmark_added: {
    key: `benchmark_added`,
    label: `Added`,
    path: `dates`,
    format: `%b %y`,
    description: `Date the model was included on the benchmark leaderboard`,
  },
  links: {
    key: `Links`,
    label: `Links`,
    description: `Model resources: paper, code repository and submission pull request`,
    sortable: false,
  },
  n_training_materials: {
    key: `n_training_materials`,
    label: `N<sub>materials</sub>`,
    description: `Number of training materials`,
    format: `~s`,
  },
  n_training_structures: {
    key: `n_training_structures`,
    label: `N<sub>structures</sub>`,
    description: `Number of training structures`,
    format: `~s`,
  },
  training_gpu_hours: {
    key: `training_gpu_hours`,
    label: `GPU·h`, // the label is the unit: device-summed training GPU hours
    format: `.3~s`,
    better: `lower`,
    description: `Reported training cost in GPU hours, summed over all listed devices (device count × hours per device)`,
  },
  checkpoint_license: {
    key: `Ckpt License`,
    label: `Ckpt License`,
    description: `Model checkpoint license`,
    visible: false,
  },
  code_license: {
    key: `Code License`,
    label: `Code License`,
    description: `Model code license`,
    visible: false,
  },
  'Run Time (h)': {
    key: `Run Time`,
    label: `Run Time`,
    description: `Runtime in hours`,
    unit: `h`,
    visible: false,
    better: `lower`,
  },
  org: {
    key: `Org`,
    label: `Org`,
    sortable: false,
    description: `Model author affiliations`,
    cell_style: `text-align: center; width: 2.5em; max-width: 2.5em;`,
    visible: true,
    better: undefined,
  },
})

// Settings columns (relaxation steps, f_max) are context, not scores: fade their
// heatmap to half opacity and keep the page text color on the lighter fill
const HALF_HEATMAP = `--table-fill-opacity: 50%; color: var(--text-color);`

export const HYPERPARAMS = label_group({
  model_params: {
    key: `model_params`,
    label: `Params`,
    description: `Number of trainable model parameters`,
    format: `~s`,
  },
  graph_construction_radius: {
    key: `graph_construction_radius`,
    label: `r<sub>cut</sub>`,
    path: `hyperparams.architecture`,
    description: `Graph construction radius in Ångströms (cutoff distance for creating edges in the graph)`,
  },
  max_force: {
    key: `max_force`,
    label: `f<sub>max</sub>`,
    path: `hyperparams.evaluation.geo_opt`,
    description: `Max remaining force allowed on any atom in the structure for geometry optimization convergence`,
    unit: `eV/Å`,
    cell_style: HALF_HEATMAP,
  },
  max_steps: {
    key: `max_steps`,
    label: `Steps`,
    path: `hyperparams.evaluation.geo_opt`,
    description: `Maximum number of optimization steps allowed`,
    cell_style: HALF_HEATMAP,
  },
  struct_optimizer: {
    key: `Optimizer`,
    label: `Optimizer`,
    path: `hyperparams.evaluation.geo_opt`,
    description: `Structure optimizer used for relaxation (FIRE, BFGS, LBFGS, PreconLBFGS, GOQN or custom), custom being the model's own procedure`,
  },
  cell_filter: {
    key: `Cell filter`,
    label: `Cell filter`,
    path: `hyperparams.evaluation.geo_opt`,
    description: `Cell filter used during relaxation (FrechetCellFilter, ExpCellFilter or none for a fixed cell)`,
  },
  displacement_distance: {
    key: `displacement_distance`,
    label: `Δx<sub>κ</sub>`,
    path: `hyperparams.evaluation.phonons`,
    description: `Finite-difference atomic displacement for the κ force constants. The PhononDB-PBE reference uses 0.03 Å, so κ<sub>SRME</sub> of models run with other step sizes (e.g. 0.01 Å) is not strictly comparable`,
    unit: `Å`,
  },
  batch_size: { key: `batch_size`, label: `Batch size`, path: `hyperparams.training` },
  epochs: {
    key: `epochs`,
    label: `Epochs`,
    path: `hyperparams.training`,
    description: `Number of training epochs`,
  },
  n_layers: {
    key: `n_layers`,
    label: `Layers`,
    path: `hyperparams.architecture`,
    description: `Number of (usually message passing) layers`,
  },
  learning_rate: {
    key: `LR`,
    label: `LR`,
    path: `hyperparams.training`,
    description: `Learning rate`,
  },
  max_neighbors: {
    key: `Max neighbors`,
    label: `Max neighbors`,
    path: `hyperparams.architecture`,
    description: `Maximum number of neighbors during graph construction`,
  },
  n_estimators: { key: `n_estimators`, label: `Estimators` },
})

// Symbol, better direction and description of each symmetry metric.
const symmetry_metrics = {
  symmetry_match: [
    `Σ<sub>=</sub>`,
    `higher`,
    `Fraction of valid relaxations matching the DFT space group`,
  ],
  symmetry_preservation: [
    `Preserved`,
    `higher`,
    `Fraction matching DFT when DFT kept the starting space group`,
  ],
  symmetry_recovery: [
    `Recovered`,
    `higher`,
    `Fraction matching DFT when DFT changed the starting space group`,
  ],
  symmetry_decrease: [
    `Σ<sub>↓</sub>`,
    `lower`,
    `Fraction with a different space group and fewer symmetry operations in the relaxed cell than DFT`,
  ],
  symmetry_increase: [
    `Σ<sub>↑</sub>`,
    null,
    `Fraction with a different space group and more symmetry operations in the relaxed cell than DFT`,
  ],
} as const

// Object.fromEntries loses key specificity, returning Record<string, V>.
// Cast is unavoidable since the keys are dynamically constructed template literals.
export const GEO_OPT_SYMMETRY_METRICS = Object.fromEntries(
  [`1e-2`, `1e-5`].flatMap((symprec) =>
    Object.entries(symmetry_metrics).map(([property, [symbol, better, desc]]) => [
      `${property}_${symprec}`,
      {
        key: `${property}_${symprec}`,
        property,
        symprec,
        path: `metrics.geo_opt.symprec=${symprec}`,
        label: `${symbol} ${format_power_ten(symprec)}`,
        description: `${desc} at symprec ${format_power_ten(symprec)} Å`,
        better,
        format: `.1~%`,
        // The operation-count diagnostics start hidden in every table and stay out of
        // the comparison dialog. Other task pages hide the rest via their col_filter.
        visible: property !== `symmetry_decrease` && property !== `symmetry_increase`,
      },
    ]),
  ),
) as Record<`${keyof typeof symmetry_metrics}_${`1e-2` | `1e-5`}`, Label>

export const MD_METRICS = metric_group(
  { path: `metrics.md`, better: `lower`, format: `.1f` },
  {
    md_energy_rmse: {
      key: `energy_rmse`,
      label: `ΔE<sub>RMSE</sub>`,
      description: `Private-label diagnostic: root mean squared error of model vs ab-initio energy fluctuations on reference MD frames (each trajectory's mean energy is subtracted from both). Excluded from CMDS because public DynaMat reference files do not include energies`,
      unit: `meV/atom`,
      style: `border-left: 1px solid var(--border);`,
    },
    md_force_rmse: {
      key: `force_rmse`,
      label: `F<sub>RMSE</sub>`,
      description: `Private-label diagnostic: root mean squared error of model-predicted forces on reference ab-initio MD frames. Excluded from CMDS because public DynaMat reference files do not include forces`,
      unit: `meV/Å`,
    },
    md_rdf_error: {
      key: `rdf_error`,
      label: `ΔRDF`,
      description: `Mean radial distribution function error between MLIP and ab-initio MD trajectories. 0% = perfect match, 100% = as different from the reference as an ideal gas. Hidden from the leaderboard and excluded from CMDS: it correlates 0.9+ with ΔvDOS and ΔADF across models, so it adds columns but little signal`,
      unit: `%`,
      range: [0, 100],
      visible: false,
    },
    md_adf_error: {
      key: `adf_error`,
      label: `ΔADF`,
      description: `Bond-angle distribution error between MLIP and ab-initio MD trajectories. Wasserstein-1 distance over first-coordination-shell bond angles (neighbor pairs within species-aware covalent-radius cutoffs), normalized by the reference's distance to a structureless background. 0% = perfect match, 100% = as different from the reference as a featureless angular distribution`,
      unit: `%`,
      range: [0, 100],
    },
    md_vdos_error: {
      key: `vdos_error`,
      label: `ΔvDOS`,
      description: `Vibrational density of states error between MLIP and ab-initio MD trajectories (from the velocity autocorrelation spectrum): Wasserstein-1 distance between the spectra normalized by the reference's spectral spread, so it grows with systematic frequency softening/hardening rather than saturating. 0% = perfect match, 100% = displaced by at least the reference's own spectral width`,
      unit: `%`,
      range: [0, 100],
    },
    md_pressure_mae: {
      key: `pressure_mae`,
      label: `P<sub>MAE</sub>`,
      description: `Absolute difference between the mean pressures of the MLIP and ab-initio MD trajectories (mean-stress bias); independent of frame pairing`,
      unit: `GPa`,
      format: `.2f`,
    },
    md_pressure_wasserstein: {
      key: `pressure_wasserstein`,
      label: `P<sub>W1</sub>`,
      description: `Mean Wasserstein-1 distance between model and reference pressure distributions. Dominated by Ag, Au and Cu, so CMDS uses P<sub>score</sub> instead`,
      unit: `GPa`,
      format: `.2f`,
    },
    md_pressure_score: {
      key: `pressure_score`,
      label: `P<sub>score</sub>`,
      description: `Pressure component of CMDS in [0,1] (higher is better). Each system scores 0.292 / (0.292 + W1 in GPa) from the Wasserstein-1 distance between model and reference pressure distributions, then systems are averaged so that each counts the same`,
      range: [0, 1],
      better: `higher`,
      format: `.3f`,
    },
    md_pressure_error: {
      key: `pressure_error`,
      label: `ΔP`,
      description: `Pressure-distribution error: the non-overlap of the area-normalized MLIP and ab-initio pressure histograms over shared bin edges. 0% = identical distributions, 100% = disjoint. A single extreme value can widen every bin, so CMDS uses the Wasserstein distance instead.`,
      unit: `%`,
      range: [0, 100],
      visible: false,
    },
    md_combined_score: {
      key: `combined_score`,
      label: `CMDS`,
      description: `Combined MD score in [0,1] (higher is better). Weighted mean of ΔvDOS (${pct(vdos_error)}), ΔADF (${pct(adf_error)}), pressure score (${pct(pressure_score)}) and Speed (summed rollout wall time, log-scaled, ${pct(run_time_sec)}). ΔvDOS and ΔADF score 1 − error/100. Speed uses measured or estimated times without hardware normalization. Set its weight to zero to include untimed models.`,
      range: [0, 1],
      better: `higher`,
      format: `.3f`,
    },
    md_run_time_sec: {
      path: `metrics.md.cost`,
      property: `run_time_sec`,
      label: `t<sub>wall</sub>`,
      description: `Measured or estimated wall time for all 8 scored DynaMat rollouts (20 ps NVT each). Includes lazy compilation, excludes model loading and scoring. Some slow models are extrapolated from the first 20% of each rollout. Hover for the GPU and timing source. Times are not normalized across hardware`,
      unit: `s`,
      format: `.3~s`,
    },
    md_time_multiplier: {
      path: undefined,
      label: `t/t<sub>min</sub>`,
      description: `Slowdown relative to the fastest model in this table: this model's MD wall time divided by the fastest MD wall time among the models shown under the current filters. Ratios mix hardware and can include estimated times`,
      unit: `×`,
      format: `.2~f`,
    },
    // memory columns are hidden by default until enough models have re-run with memory
    // tracking (published all-or-nothing over the 8 systems); toggle via column controls
    md_max_gpu_mem_gb: {
      path: `metrics.md.cost`,
      property: `max_gpu_mem_gb`,
      label: `VRAM`,
      description: `Peak GPU memory (torch CUDA allocator high-water mark) over the NVT rollouts of all 8 scored DynaMat v1.0 systems, set by the largest (500 atoms). Answers "what GPU does this model need for MD?"`,
      unit: `GB`,
      format: `.3~g`,
      visible: false,
    },
    md_max_rss_gb: {
      path: `metrics.md.cost`,
      property: `max_rss_gb`,
      label: `RAM`,
      description: `Peak host memory (resident set size high-water mark) over the NVT rollouts of all 8 scored DynaMat v1.0 systems`,
      unit: `GB`,
      format: `.3~g`,
      visible: false,
    },
  },
)

const scored_diatomic_range = `scored range from 0.9× covalent radius to min(3.1× Alvarez vdW radius, max sampled distance)`
const pbe_diatomic_window = `the range from the first PBE point at most 5 eV above the energy at 6 Å to the largest separation both curves reach`

// A CDS metric averages errors clipped per element, so it isn't an ordinary mean.
const capped_mean = (key: keyof typeof score_scales, unit = ``) =>
  `Averaged over elements after capping each at ${score_scales[key].baseline}${unit}, where it earns no CDS credit, so not comparable to an ordinary mean:`

export const DIATOMICS_METRICS = metric_group(
  { path: `metrics.diatomics`, better: `lower`, format: `.3~g` },
  {
    tortuosity: {
      label: `τ`,
      description: `${capped_mean(`tortuosity`)} tortuosity over ${scored_diatomic_range}, measuring extra energy variation beyond a single-well or monotonic curve`,
      style: `border-left: 1px solid var(--border);`,
    },
    energy_diff_flips: {
      label: `E<sub>flips</sub>`,
      description: `Mean number of sign flips in adjacent diatomic energy differences over ${scored_diatomic_range}`,
    },
    energy_jump: {
      label: `E<sub>jump</sub>`,
      description: `${capped_mean(`energy_jump`, ` eV`)} energy jump at sign-flip points over ${scored_diatomic_range}`,
      unit: `eV`,
    },
    pbe_wall_dist_mae: {
      label: `Δr<sub>wall</sub>`,
      description: `${capped_mean(`pbe_wall_dist_mae`, ` Å`)} error relative to PBE of the separation at which the repulsive wall, followed inwards from the well, first reaches 1, 5, 10, 20, 50 and 100 eV above it, where PBE reaches them. Predictions that never reach an energy, or first fall that far below the well, count as having their wall at zero separation`,
      unit: `Å`,
    },
    pbe_energy_mae: {
      label: `E<sub>MAE, capped</sub>`,
      description: `${capped_mean(`pbe_energy_mae`, ` eV`)} mean absolute energy error relative to PBE over ${pbe_diatomic_window}, after aligning curves at the largest shared separation`,
      unit: `eV`,
    },
    pbe_bond_length_error: {
      label: `Δr<sub>e</sub>`,
      description: `${capped_mean(`pbe_bond_length_error`, ` Å`)} equilibrium bond-length error relative to PBE from a local quadratic fit near the minimum over ${pbe_diatomic_window}, for pairs PBE binds by at least 0.05 eV`,
      unit: `Å`,
    },
    pbe_well_depth_error: {
      label: `ΔD<sub>e</sub>`,
      description: `${capped_mean(`pbe_well_depth_error`, ` eV`)} well-depth error relative to PBE over ${pbe_diatomic_window}, D_e = E(r_max) - E_min, for pairs PBE binds by at least 0.05 eV`,
      unit: `eV`,
    },
    pbe_force_mae: {
      label: `F<sub>MAE, capped</sub>`,
      description: `${capped_mean(`pbe_force_mae`, ` eV/Å`)} mean absolute force error relative to PBE over ${pbe_diatomic_window}. Each atom contributes the error along the bond plus the absolute values of both predicted perpendicular components`,
      unit: `eV/Å`,
    },
    pbe_vib_freq_error: {
      label: `Δω`,
      description: `Median harmonic vibrational-frequency error relative to PBE over valid local quadratic fits near the minimum over ${scored_diatomic_range}. Failed fits count as infinite error. Cells with incomplete coverage show valid fits / reference-eligible elements; hover for missing or failed fits. This diagnostic does not affect CDS`,
      unit: `cm⁻¹`,
    },
    force_flips: {
      label: `F<sub>flips</sub>`,
      description: `${capped_mean(`force_flips`)} number of force-direction flips over ${scored_diatomic_range}. A single well needs ${score_scales.force_flips.floor}, so fewer count as ${score_scales.force_flips.floor}`,
    },
    force_total_variation: {
      label: `F<sub>TV</sub>`,
      description: `Median total variation of forces over ${scored_diatomic_range}`,
      unit: `eV/Å`,
    },
    force_jump: {
      label: `F<sub>jump</sub>`,
      description: `Median force jump at force-direction flip points over ${scored_diatomic_range}`,
      unit: `eV/Å`,
    },
    force_energy_mismatch: {
      label: `F≠−∇E`,
      description: `How closely the force along the bond matches the negative slope of the model's energy curve. Median over elements. Near zero for conservative forces unless the energy jumps between samples. This diagnostic does not affect CDS`,
      unit: `eV/Å`,
    },
    diatomics_combined_score: {
      property: `combined_score`,
      label: `CDS`,
      description: `Combined Diatomics Score in [0,1] (higher is better): weighted mean of 4 pillar subscores - Accuracy (PBE energy/force MAE, ${pct(accuracy)}), Geometry (repulsive wall, bond length, well depth vs PBE, ${pct(geometry)}), Physicality (reference-free smoothness: energy jumps, force flips, tortuosity, ${pct(physicality)}) and Speed (sweep wall time, log-scaled, ${pct(speed)}; measured on each model's own GPU, shown on hover, and not normalized across hardware) - multiplied by the fraction of ${N_SCORED_DIATOMIC_ELEMENTS} benchmark elements completed and reweightable on the diatomics page. Components use fixed normalization baselines so scores remain stable as models are added. Computed on the fly like CPS/CMDS, never stored with submissions`,
      range: [0, 1],
      better: `higher`,
      format: `.3f`,
    },
    diatomics_run_time_sec: {
      path: `metrics.diatomics.cost`,
      property: `run_time_sec`,
      label: `t<sub>wall</sub>`,
      description: `Wall time in seconds for the full homonuclear diatomic curve sweep (H-U, 119 separations each): steady-state compute excluding model load/compile, summed over shards for parallel runs. Measured on each model's own GPU, shown on hover, and not normalized across hardware; blank for submissions without recorded timings`,
      unit: `s`,
      format: `.3~s`,
    },
    diatomics_time_multiplier: {
      path: undefined,
      label: `t/t<sub>min</sub>`,
      description: `Slowdown relative to the fastest model in this table: this model's diatomics wall time divided by the fastest diatomics wall time among the models shown under the current filters. Each time is measured on that model's own GPU (shown on hover), so ratios mix hardware`,
      unit: `×`,
      format: `.2~f`,
    },
    // memory columns hidden by default until submissions record them (see MD equivalents)
    diatomics_max_gpu_mem_gb: {
      path: `metrics.diatomics.cost`,
      property: `max_gpu_mem_gb`,
      label: `VRAM`,
      description: `Peak GPU memory (torch CUDA allocator high-water mark) over the full homonuclear diatomic sweep; max over shards for parallel runs`,
      unit: `GB`,
      format: `.3~g`,
      visible: false,
    },
    diatomics_max_rss_gb: {
      path: `metrics.diatomics.cost`,
      property: `max_rss_gb`,
      label: `RAM`,
      description: `Peak host memory (resident set size high-water mark) over the full homonuclear diatomic sweep; max over shards for parallel runs`,
      unit: `GB`,
      format: `.3~g`,
      visible: false,
    },
  },
)

export const PHONON_METRICS = metric_group(
  { path: `metrics.phonons.kappa_103`, better: `lower`, format: `.3~f` },
  {
    κ_SRME: {
      label: `κ<sub>SRME</sub>`,
      description: `Symmetric relative mean error in predicted phonon-mode contributions to thermal conductivity κ, averaged over the 103 PhononDB-PBE materials (range [0, 2])`,
      range: [0, 2],
    },
    κ_SRE: {
      label: `κ<sub>SRE</sub>`,
      description: `Symmetric relative error of total lattice thermal conductivity κ, averaged over the 103 PhononDB-PBE materials (range [0, 2]). Materials with imaginary modes, broken symmetry or invalid κ count as 2`,
      range: [0, 2],
    },
    κ_SRD: {
      better: undefined,
      label: `κ<sub>SRD</sub>`,
      description: `Mean signed symmetric relative difference in total lattice thermal conductivity κ over the 103 PhononDB-PBE materials (range [-2, 2]); negative values indicate underprediction and positive values overprediction. Materials with imaginary modes, broken symmetry or invalid κ count as zero conductivity (SRD = -2)`,
      range: [-2, 2],
      color_scale: { scheme: `interpolateRdBu`, value_range: [-2, 2] }, // white at 0
    },
    κ_failure_rate: {
      label: `κ<sub>failed</sub>`,
      description: `Fraction of the 103 PhononDB-PBE materials where κ prediction failed outright and κ<sub>SRME</sub> was censored to its maximum of 2`,
      range: [0, 1],
      format: `.1~%`,
    },
    imaginary_mode_rate: {
      label: `Im(ω)`,
      description: `Fraction of PhononDB-PBE materials with computed harmonic phonons that have imaginary modes after ML relaxation; materials that failed before the harmonic step are excluded here and counted in κ<sub>failed</sub>`,
      range: [0, 1],
      format: `.1~%`,
    },
    spectrum_w1: {
      label: `W<sub>1</sub>(ω)`,
      description: `Mean Wasserstein-1 distance between ML and DFT phonon frequency spectra. Where the conductivity run failed before giving phonons, a separate phonon run is used. If that has none either, the material counts as if the model predicted zero for every frequency. Robust to error compounding in κ, with an approximately 0.02 THz mesh-comparison noise floor`,
      unit: `THz`,
    },
  },
)

export const ALL_METRICS = label_group({
  CPS: {
    key: `CPS`,
    label: `CPS`,
    description: `Combined Performance Score averages discovery (F1), structure optimization (RMSD AUC), and phonon performance (κ<sub>SRME</sub>) according to user-defined weights. Warning: This is not a stable metric. Further prediction tasks will be added to it in the future with the goal of making it a more holistic measure of overall model utility over time. When referring to it in papers, best include the benchmark version to avoid confusion (e.g. CPS v1 for the first version of CPS introduced in Matbench Discovery v1)`,
    range: [0, 1],
    better: `higher`,
    format: `.3f`,
  },
  ...DISCOVERY_METRICS,
  ...PHONON_METRICS,
  // RMSD is symprec-invariant, so its score sits at task level (not per symprec)
  RMSD: {
    key: `rmsd_auc`,
    path: `metrics.geo_opt`,
    label: `RMSD AUC`,
    range: [0, 1],
    better: `higher`,
    format: `.3f`,
    description: `Area under the cumulative distribution of normalized structure-matching RMSD (pymatgen StructureMatcher, stol=1) between ML- and DFT-relaxed structures, up to RMSD 0.05 and divided by 0.05. Equals the mean over all WBM structures of max(1 - RMSD/0.05, 0), so 1 means every structure's atomic positions match DFT exactly. RMSD ignores lattice strain within the matcher's tolerances (ltol 0.2, angle_tol 5°). Missing predictions and structures that can't be matched to DFT score 0.`,
    style: `border-left: 1px solid var(--border);`,
  },
  ...GEO_OPT_SYMMETRY_METRICS,
  ...MD_METRICS,
  ...DIATOMICS_METRICS,
})

// Default column filter for task pages: hide every metric except those passed in,
// keep all metadata columns visible. Keyed by col.key (unique per column) rather than
// label, which repeats across tasks (MD and diatomics both have wall-time and t/t_min cols).
// Other columns (e.g. hyperparams) are shown.
export const task_page_col_filter = (...shown_metrics: Label[]) => {
  const set_all = (labels: Label[], visible: boolean) =>
    labels.map(({ key }) => [key, visible] as const)
  const visible_cols = new Map([
    ...set_all(Object.values(ALL_METRICS), false),
    ...set_all(Object.values(METADATA_COLS), true),
    [HYPERPARAMS.displacement_distance.key, false], // phonons-only protocol column
    ...set_all(shown_metrics, true),
  ])
  return (col: Label): boolean => visible_cols.get(col.key) ?? true
}

export const DISCOVERY_SET_LABELS: Record<
  DiscoverySet,
  { label: string; description: string; link?: string }
> = {
  full_test_set: {
    label: `Full Test Set`,
    description: `<strong>257k total structures</strong><br/>
      Metrics computed on all WBM structures including duplicate structure prototypes`,
  },
  unique_prototypes: {
    label: `Unique Prototypes`,
    description: `<strong>~215k unique prototypes</strong><br/>
      Deduplicated by matching Aflow-style prototypes.<br/>
      Use this to avoid counting similar structures that should relax to same ground state multiple times.`,
    link: `https://github.com/janosh/matbench-discovery/blob/37baf7986f848/data/wbm/compile_wbm_test_set.py#L640-L654`,
  },
} as const

// Reproducible column, added only on its task's page (MetricsTable repro_task)
const repro_col = (task: RerunTask): Label => ({
  key: `${task}_reproducible`,
  label: `Reproducible`,
  description: `Whether a rerun reproduced the registered scores within 0.1% under the scoring rules on the check date${task === `md` ? ` (judged on frame-wise energy/force errors; chaotic trajectory metrics are excluded)` : ``}. Hover a cell for details`,
  color_scale: null, // statuses, not magnitudes: the sort rank must not tint cells
})
export const REPRO_COLS = { diatomics: repro_col(`diatomics`), md: repro_col(`md`) }

export const discovery_set_toggle_options = Object.entries(DISCOVERY_SET_LABELS).map(
  ([value, { label, description: tooltip }]) => ({
    value,
    label,
    tooltip: strip_html(tooltip.replaceAll(/<br\s*\/?\s*>/giu, `\n`)).trim(),
  }),
)

// t/t_min (slowdown) columns are roster-dependent (computed per filtered table view, not
// stored on models), so they can't be scatter axes
const time_multiplier_keys = new Set([
  DIATOMICS_METRICS.diatomics_time_multiplier.key,
  MD_METRICS.md_time_multiplier.key,
])
export const scatter_options = [
  ...Object.values(ALL_METRICS).filter((metric) => !time_multiplier_keys.has(metric.key)),
  HYPERPARAMS.model_params,
  METADATA_COLS.benchmark_added,
  METADATA_COLS.n_training_materials,
  METADATA_COLS.n_training_structures,
  METADATA_COLS.training_gpu_hours,
  HYPERPARAMS.graph_construction_radius,
  HYPERPARAMS.max_force,
  HYPERPARAMS.max_steps,
  HYPERPARAMS.batch_size,
  HYPERPARAMS.epochs,
  HYPERPARAMS.n_layers,
]

// Keyed lookup for bound axis/color selections.
export const scatter_options_by_key = Object.fromEntries(
  scatter_options.map((option) => [option.key, option]),
)

// Labels may contain HTML such as <sub>.
export const scatter_axis_label = (key: string): string =>
  scatter_options_by_key[key]?.label ?? key

const PROPERTY_LABELS = Object.fromEntries(
  Object.values({ ...ALL_METRICS, ...METADATA_COLS, ...HYPERPARAMS }).map((prop) => [
    prop.key,
    prop.label,
  ]),
)

// Format a property path for display in UI components
export function format_property_path(path: string): string {
  const parts = path
    .split(`.`)
    .filter((part) => ![`metrics`, `kappa_103`].includes(part) && part)

  return parts
    .map((part) => {
      const pretty_label = CATEGORY_LABELS[part] ?? PROPERTY_LABELS[part]
      if (pretty_label) return pretty_label
      return format_power_ten(part).replaceAll(`_`, ` `)
    })
    .join(` > `)
}

const CATEGORY_LABELS = Object.fromEntries(
  Object.entries({ ...MODELING_TASKS, ...DISCOVERY_SET_LABELS, ...HYPERPARAMS }).map(
    ([key, task]) => [key, task.label],
  ),
)
CATEGORY_LABELS.hyperparams = `Hyperparams`

export const title_case = (str: string) =>
  str.replaceAll(`_`, ` `).split(` `).map(capitalize).join(` `)

// Affiliation substrings mapped to static files or bundled icons. Add mostly light files to
// light_logos below too.
const org_logos = {
  'Aberystwyth University': `/logos/aberystwyth-university.svg`,
  'AI for Science Institute, Beijing': `/logos/beijing-ai-for-science-institute.svg`,
  'Argonne National Laboratory': `/logos/argonne-national-laboratory.svg`,
  'Beijing Institute of Applied Physics and Computational Mathematics (IAPCM)': `/logos/beijing-institute-of-applied-physics-and-computational-mathematics.svg`,
  FieldQuantum: `/logos/fieldquantum.svg`,
  'Christian-Albrechts-Universität zu Kiel': `/logos/christian-albrechts-university-kiel.svg`,
  'Chinese Academy of Sciences': `/logos/chinese-academy-of-sciences.svg`,
  'Cornell University': `/logos/cornell-university.svg`,
  'DAMO Academy, Alibaba Inc': `/logos/damo-academy-alibaba.svg`,
  'Deep Principle': `/logos/deep-principle.svg`,
  DeePMD: `/logos/deepmd.svg`,
  'FAIR at Meta': Meta,
  'Fudan University': `/logos/fudan-university.svg`,
  'Google DeepMind': `/logos/google-deepmind.svg`,
  'ICAMS, Ruhr University Bochum': `/logos/interdisciplinary-centre-for-advanced-materials-simulation-bochum.svg`,
  'Incheon National University': `/logos/incheon-national-university.svg`,
  'Institute of Computing Technology, Chinese Academy of Science, Beijing': `/logos/institute-of-computing-technology-chinese-academy-of-sciences-beijing.svg`,
  'Johns Hopkins University': `/logos/johns-hopkins-university.svg`,
  'Kairos Materials': `/logos/kairos-materials.svg`,
  'Korea Institute of Science and Technology Information': `/logos/korea-institute-of-science-and-technology-information.svg`,
  'LG AI Research': `/logos/lg-ai-research.svg`,
  'Massachusetts Institute of Technology': `/logos/massachusetts-institute-of-technology.svg`,
  'Materials Genome Institute, Shanghai University': `/logos/mgi.svg`,
  'Microsoft Research': Microsoft,
  'MIR Group, Harvard University': `/logos/materials-intelligence-research-group-harvard-university.svg`,
  'Mirror Physics': `/logos/mirror-physics.svg`,
  'National Institute of Standards and Technology': `/logos/national-institute-of-standards-and-technology.svg`,
  'Ningbo Institute of Artificial Intelligence Industry': `/logos/ningbo-institute-of-artificial-intelligence-industry.svg`,
  'Northwestern University': `/logos/northwestern-university.svg`,
  'Orbital Materials': `/logos/orbital-materials.svg`,
  'Peking University': `/logos/peking-university.svg`,
  'Rutherford Appleton Laboratory': `/logos/science-and-technology-facilities-council.svg`,
  'Seoul National University': `/logos/seoul-national-university.svg`,
  'Samsung Electronics': `/logos/samsung-electronics.svg`,
  'Sungkyunkwan University': `/logos/sungkyunkwan-university.svg`,
  'Technische Universität Ilmenau': `/logos/ilmenau-university-of-technology.svg`,
  'Tencent Hunyuan': `/logos/tencent-hunyuan.svg`,
  'Texas A&M University': `/logos/texas-a-and-m-university.svg`,
  'Tsinghua University': `/logos/tsinghua-university.svg`,
  'UC San Diego': `/logos/uc-san-diego.svg`,
  'UC Berkeley': `/logos/uc-berkeley.svg`,
  'University of California, Los Angeles': `/logos/uc-los-angeles.svg`,
  'University of Cambridge': `/logos/cambridge-university.svg`,
  'University of Florida': `/logos/university-of-florida.svg`,
  'University of Minnesota': `/logos/university-of-minnesota.svg`,
  'University of Texas at Austin': `/logos/university-of-texas-austin.svg`,
  'Beijing Information Science and Technology University': `/logos/beijing-information-science-and-technology-university.svg`,
  'Zhejiang Lab': `/logos/zhejiang-lab.svg`,
  EPFL: `/logos/ecole-polytechnique-federale-de-lausanne.svg`,
  'ShanghaiTech University': `/logos/shanghaitech-university.svg`,
  'Nanjing University': `/logos/nanjing-university.svg`,
  'Zhongguancun Academy': `/logos/zhongguancun-academy.svg`,
  'Zhongguancun Institute of Artificial Intelligence': `/logos/zhongguancun-institute-of-artificial-intelligence.svg`,
  'German Federal Institute of Materials Research and Testing': `/logos/bundesanstalt-fuer-materialforschung-und-pruefung.svg`,
  'Bundesanstalt für Materialforschung und -prüfung': `/logos/bundesanstalt-fuer-materialforschung-und-pruefung.svg`,
  'Lawrence Berkeley National Laboratory': `/logos/lawrence-berkeley-national-laboratory.svg`,
  'University of Oxford': `/logos/university-of-oxford.svg`,
} as const

// Logos whose opaque pixels have a mean luminance above 0.5. Logo.svelte inverts all others
// in dark mode, where they'd vanish.
export const light_logos: ReadonlySet<string> = new Set([
  `/logos/beijing-information-science-and-technology-university.svg`,
  `/logos/cornell-university.svg`,
  `/logos/deep-principle.svg`,
  `/logos/incheon-national-university.svg`,
  `/logos/interdisciplinary-centre-for-advanced-materials-simulation-bochum.svg`,
  `/logos/lg-ai-research.svg`,
  `/logos/massachusetts-institute-of-technology.svg`,
  `/logos/northwestern-university.svg`,
  `/logos/texas-a-and-m-university.svg`,
  `/logos/uc-san-diego.svg`,
  `/logos/university-of-texas-austin.svg`,
])

export function get_org_logo(affiliation: string): OrgLogo | undefined {
  const affiliation_lower = affiliation.toLowerCase()
  for (const [name, logo] of Object.entries(org_logos)) {
    if (!affiliation_lower.includes(name.toLowerCase())) continue
    if (typeof logo !== `string`) return { name, icon: logo }
    return { name, src: logo }
  }
  return undefined
}

const subscripts = `₀₁₂₃₄₅₆₇₈₉`
// Plain-text space group for <option> labels, which can't render the markup of matterviz's
// spacegroup_symbol_html: screw axes get subscripts and rotoinversions a combining
// overline (U+0305), e.g. 14 -> `P2₁/c #14`, 225 -> `Fm3̅m #225`.
export const spacegroup_text = (num: number) =>
  `${SPACEGROUP_NUM_TO_SYMBOL[num]
    .replaceAll(/_(?<digit>\d)/gu, (_, digit: string) => subscripts[Number(digit)])
    .replaceAll(/-(?<digit>\d)/gu, `$<digit>\u0305`)} #${num}`
