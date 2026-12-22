import {
  ALL_METRICS,
  CMDS_PRESSURE_SCALE,
  DEFAULT_CDS_WEIGHTS,
  DEFAULT_CMDS_WEIGHTS,
  MD_METRICS,
  N_SCORED_DIATOMIC_ELEMENTS,
} from '#lib/labels.ts'
import type { DiatomicsMetrics, MdMetrics } from '#lib/schema/model.d.ts'
import scales from '$pkg/metrics/diatomics/score-scales.json'
import { untrack } from 'svelte'
import type { Label, ModelData } from '#lib/types.ts'

export const DEFAULT_CPS_CONFIG = {
  F1: { ...ALL_METRICS.F1, weight: 0.5 },
  κ_SRME: { ...ALL_METRICS.κ_SRME, weight: 0.4 },
  RMSD: { ...ALL_METRICS.RMSD, weight: 0.1 },
} as const

export type CpsConfig = Record<
  keyof typeof DEFAULT_CPS_CONFIG,
  Label & { weight: number }
>
// deep clone: a shallow spread would share the nested metric objects with
// DEFAULT_CPS_CONFIG, coupling weight edits to the defaults they're reset from
export const CPS_CONFIG: CpsConfig = $state(structuredClone(DEFAULT_CPS_CONFIG))

const is_valid_score = (value: number | undefined, max = Infinity): value is number =>
  value !== undefined && Number.isFinite(value) && value >= 0 && value <= max

type WeightedTerm = { weight: number; value: number | null }

// Weighted mean shared by CPS, CMDS and CDS. Missing values invalidate only terms
// whose weight is non-zero; an all-zero weight vector has no defined score.
const weighted_mean = (terms: WeightedTerm[]): number | null => {
  let weighted_sum = 0
  let total_weight = 0
  for (const { weight, value } of terms) {
    if (!Number.isFinite(weight) || weight < 0) return null
    total_weight += weight
    if (weight === 0) continue
    if (value === null || !Number.isFinite(value)) return null
    weighted_sum += value * weight
  }
  return total_weight === 0 || !Number.isFinite(total_weight)
    ? null
    : weighted_sum / total_weight
}

// Calculate a combined score using normalized metrics weighted by importance factors.
// Fixed normalization reference points keep scores stable as new models are added.
export function calculate_cps(
  f1: number | undefined,
  rmsd_auc: number | undefined,
  kappa: number | undefined,
  cps_config: CpsConfig, // Weights for each metric
): number | null {
  const { F1, RMSD, κ_SRME } = cps_config
  return weighted_mean([
    // F1 and RMSD AUC are already [0,1]; invert the lower-is-better κ_SRME error.
    { weight: F1.weight, value: is_valid_score(f1, 1) ? f1 : null },
    { weight: RMSD.weight, value: is_valid_score(rmsd_auc, 1) ? rmsd_auc : null },
    {
      weight: κ_SRME.weight,
      value: is_valid_score(kappa, 2) ? 1 - kappa / 2 : null,
    },
  ])
}

// Fix the log speed scale near the fastest and 90th percentile runtimes of Dec 2026.
export const CMDS_SPEED = { baseline: 55_000, floor: 800, log: true } as const

// RDF would double-count structural accuracy (r > 0.9 with vDOS and ADF).
// See routes/benchmarks/md/md-metrics-design.md for the scales and weights.
export const DEFAULT_CMDS_CONFIG = {
  vdos_error: { ...MD_METRICS.md_vdos_error, weight: DEFAULT_CMDS_WEIGHTS.vdos_error },
  adf_error: { ...MD_METRICS.md_adf_error, weight: DEFAULT_CMDS_WEIGHTS.adf_error },
  run_time_sec: {
    ...MD_METRICS.md_run_time_sec,
    label: `Speed`,
    description: `${MD_METRICS.md_run_time_sec.description}. Speed scores decrease on a log scale from 800 s (1) to 55,000 s (0). Models without timings get no CMDS unless the speed weight is zero`,
    weight: DEFAULT_CMDS_WEIGHTS.run_time_sec,
  },
  pressure_wasserstein: {
    ...MD_METRICS.md_pressure_wasserstein,
    weight: DEFAULT_CMDS_WEIGHTS.pressure_wasserstein,
  },
} as const

export type CmdsConfig = Record<
  keyof typeof DEFAULT_CMDS_CONFIG,
  Label & { weight: number }
>
export const CMDS_CONFIG: CmdsConfig = $state(structuredClone(DEFAULT_CMDS_CONFIG))

// Clamped [0,1] subscore for a lower=better value on a floor->baseline scale,
// optionally in log10 space. Shared by the CMDS speed component and all CDS pillars.
type ScoreScale = { baseline: number; floor: number; log: boolean }
const subscore = ({ baseline, floor, log }: ScoreScale, value: number): number => {
  const [val, lo, hi] = log
    ? [Math.log10(value), Math.log10(floor), Math.log10(baseline)]
    : [value, floor, baseline]
  return Math.min(1, Math.max(0, 1 - (val - lo) / (hi - lo)))
}

// Pressure uses the mean W1 in GPa. Unlike histogram overlap, its scale cannot
// be stretched by a single outlier. vDOS and ADF are percentage errors.
export function calculate_cmds(
  values: Partial<Record<keyof CmdsConfig, number>>,
  cmds_config: CmdsConfig,
): number | null {
  const terms: WeightedTerm[] = []
  for (const key of Object.keys(cmds_config) as (keyof CmdsConfig)[]) {
    const { weight } = cmds_config[key]
    const raw = values[key]
    let value: number | null
    if (!is_valid_score(raw)) value = null
    else if (key === `run_time_sec`) value = raw > 0 ? subscore(CMDS_SPEED, raw) : null
    else if (key === `pressure_wasserstein`) {
      value = CMDS_PRESSURE_SCALE / (CMDS_PRESSURE_SCALE + raw)
    } else value = Math.max(0, 1 - raw / 100)
    terms.push({ weight, value })
  }
  return weighted_mean(terms)
}

// Recompute a task's on-the-fly combined_score into every model's
// metrics[task].combined_score, the shared path all consumers (tables, scatter plots,
// URL params) read. Delete rather than write NaN when components are missing: a NaN
// field still counts as "present" in scatter model counts and exports literally in CSVs.
function write_combined_scores(
  models: ModelData[],
  task: `md` | `diatomics`,
  score: (
    metrics: (DiatomicsMetrics | MdMetrics) & { run_time_sec?: number },
  ) => number | null,
) {
  for (const model of models) {
    const metrics = model.metrics?.[task]
    if (!metrics) continue
    // run time lives in the task's cost block; untracked since this effect writes metrics
    const values = untrack(() => ({
      ...metrics,
      run_time_sec: metrics.cost?.run_time_sec,
    }))
    const value = score(values)
    if (value === null) Reflect.deleteProperty(metrics, `combined_score`)
    else Object.assign(metrics, { combined_score: value })
  }
}

export const update_models_cmds = (models: ModelData[], config: CmdsConfig) =>
  write_combined_scores(models, `md`, (metrics) => calculate_cmds(metrics, config))

// Combined Diatomics Score (CDS): like CPS/CMDS, computed on the fly from the stored
// per-metric errors instead of being persisted in model YAMLs, so users can reweight the
// pillars live. The floors and baselines come from the file the Python scoring clips each
// element's error with before averaging. An element at or past the baseline thus earns
// nothing, like a missing one, and one exploding curve can't decide a component.
//
// Each component subscore = clamp(1 - (value - floor) / (baseline - floor), 0, 1),
// with value/floor/baseline in log10 space for log: true components (run time spans
// two orders of magnitude, 57s-4500s across models, so a linear clamp would compress
// most of the field into the top decile; log treats 2x slower the same at any scale).
// Baselines are frozen reference scales so scores stay stable as models are added.
// Baselines of the PBE errors are the mean errors of a guess that ignores the elements, over
// the 87 scored pairs: no interaction at all for energy (0.82 eV) and force (2.07 eV/Å), the
// median PBE value for every pair for bond length (0.67 Å), well depth (1.51 eV) and wall
// distance (0.26 Å). ML-PEG's "bad" thresholds are the same. For scale, r2SCAN differs from
// PBE by 0.19 eV, 0.26 eV/Å, 0.13 Å, 0.42 eV and 0.026 Å.
// floor=1 for metrics with a physical minimum of 1: tortuosity (path length /
// net displacement) and force_flips (a well-formed PEC has exactly one force
// zero-crossing at the equilibrium bond length).
//
// Deliberately excluded: pbe_vib_freq_error (curvature at the minimum, already
// captured by force MAE + well depth, heavy-tailed 43-450 cm⁻¹ across models),
// energy_diff_flips (near-duplicate of force_flips), force_total_variation and
// force_jump (double-count smoothness already scored by energy_jump/force_flips and
// can penalize physically sharp repulsive walls).
// Component weights sum to 1 within each pillar.
export const CDS_COMPONENTS = {
  accuracy: [
    { key: `pbe_energy_mae`, weight: 5 / 9, ...scales.pbe_energy_mae, log: false }, // eV
    { key: `pbe_force_mae`, weight: 4 / 9, ...scales.pbe_force_mae, log: false }, // eV/Å
  ],
  geometry: [
    { key: `pbe_wall_dist_mae`, weight: 1 / 2, ...scales.pbe_wall_dist_mae, log: false }, // Å
    {
      key: `pbe_bond_length_error`,
      weight: 1 / 3,
      ...scales.pbe_bond_length_error,
      log: false,
    }, // Å
    {
      key: `pbe_well_depth_error`,
      weight: 1 / 6,
      ...scales.pbe_well_depth_error,
      log: false,
    }, // eV
  ],
  speed: [
    { key: `run_time_sec`, weight: 1, baseline: 5000, floor: 50, log: true }, // s
  ],
  physicality: [
    { key: `energy_jump`, weight: 2 / 5, ...scales.energy_jump, log: false }, // eV
    { key: `force_flips`, weight: 2 / 5, ...scales.force_flips, log: false },
    { key: `tortuosity`, weight: 1 / 5, ...scales.tortuosity, log: false },
  ],
} as const

export type CdsPillar = keyof typeof CDS_COMPONENTS
export type CdsConfig = Record<CdsPillar, Label & { weight: number }>
type CdsComponent = (typeof CDS_COMPONENTS)[CdsPillar][number]
export type CdsValues = Partial<Record<CdsComponent[`key`], number>> & {
  excluded_formula_reasons?: Record<string, string>
}

export const DEFAULT_CDS_CONFIG: CdsConfig = {
  accuracy: {
    key: `cds_accuracy`,
    label: `Accuracy`,
    description: `PEC agreement with PBE: energy MAE (5/9) and force MAE (4/9) over the scored separation range, each element capped where it earns no credit. Note PBE itself is unreliable for stretched diatomics (dissociation limits, spin states), so models trained on other references may deviate here without being worse potentials`,
    weight: DEFAULT_CDS_WEIGHTS.accuracy,
  },
  geometry: {
    key: `cds_geometry`,
    label: `Geometry`,
    description: `Curve-shape agreement with PBE: repulsive-wall distance from 1 to 100 eV where supported by the reference (1/2), equilibrium bond length (1/3) and well depth (1/6) errors`,
    weight: DEFAULT_CDS_WEIGHTS.geometry,
  },
  speed: {
    key: `cds_speed`,
    label: `Speed`,
    description: `Wall time of the full diatomic sweep (steady-state compute, excluding model load/compile), scored on a log scale from 50 s (subscore 1) to 5,000 s (subscore 0). Speeds are compared as reported on each model's own GPU, shown on hover, and are not normalized across hardware. Models without recorded timings get no CDS unless this weight is zeroed`,
    weight: DEFAULT_CDS_WEIGHTS.speed,
  },
  physicality: {
    key: `cds_physicality`,
    label: `Physicality`,
    description: `Reference-free smoothness diagnostics: energy jumps at sign flips (2/5), force-direction flips (2/5) and tortuosity (1/5). Penalizes pathological potential energy curves regardless of DFT reference`,
    weight: DEFAULT_CDS_WEIGHTS.physicality,
  },
}

// deep clone so weight edits don't mutate the defaults they're reset from
export const CDS_CONFIG: CdsConfig = $state(structuredClone(DEFAULT_CDS_CONFIG))

// CDS is the weighted mean of the pillar subscores, each pillar a fixed-weight mean
// of its component subscores, multiplied by the fraction of benchmark elements
// the model completed. Any missing/NaN component in a non-zero-weight pillar invalidates
// the score (matches calculate_cps/calculate_cmds).
export function calculate_cds(values: CdsValues, cds_config: CdsConfig): number | null {
  const terms: WeightedTerm[] = []
  for (const pillar of Object.keys(cds_config) as CdsPillar[]) {
    const { weight } = cds_config[pillar]
    let pillar_score = 0
    let valid = true
    for (const component of CDS_COMPONENTS[pillar]) {
      const value = values[component.key]
      if (!is_valid_score(value) || (component.log && value === 0)) {
        valid = false
        break
      }
      pillar_score += subscore(component, value) * component.weight
    }
    terms.push({ weight, value: valid ? pillar_score : null })
  }
  const score = weighted_mean(terms)
  if (score === null) return null
  const n_excluded = Object.keys(values.excluded_formula_reasons ?? {}).length
  const coverage = Math.max(0, 1 - n_excluded / N_SCORED_DIATOMIC_ELEMENTS)
  return score * coverage
}

export const update_models_cds = (models: ModelData[], config: CdsConfig) =>
  write_combined_scores(models, `diatomics`, (metrics) => calculate_cds(metrics, config))
