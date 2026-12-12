import type { ModelData } from '#lib/types.ts'
import type {
  CpsConfig,
  CdsConfig,
  CdsValues,
  CmdsConfig,
} from '#lib/combined-scores.svelte.ts'
import {
  calculate_cds,
  calculate_cps,
  CDS_COMPONENTS,
  CMDS_SPEED,
  CPS_CONFIG,
  DEFAULT_CDS_CONFIG,
  DEFAULT_CPS_CONFIG,
  update_models_cds,
  calculate_cmds,
  DEFAULT_CMDS_CONFIG,
  update_models_cmds,
} from '#lib/combined-scores.svelte.ts'
import { afterEach, beforeEach, describe, expect, it } from 'vite-plus/test'

const clone_config = (): CmdsConfig => structuredClone(DEFAULT_CMDS_CONFIG)
// geometric midpoint of the speed scale (log-scored), subscore exactly 0.5
const mid_speed = Math.sqrt(CMDS_SPEED.floor * CMDS_SPEED.baseline)
const observables = { adf_error: 10, vdos_error: 20, pressure_wasserstein: 0.292112 }
const mixed_md_values = { ...observables, run_time_sec: mid_speed }
// default weights: 30% vdos, 20% adf, 20% speed, 30% pressure
const mixed_md_cmds = 0.3 * 0.8 + 0.2 * 0.9 + 0.2 * 0.5 + 0.3 * 0.5
// config with speed zeroed and equal-weight observables
const observables_only_config = (): CmdsConfig => {
  const config = clone_config()
  config.run_time_sec.weight = 0
  for (const key of [`adf_error`, `vdos_error`, `pressure_wasserstein`] as const) {
    config[key].weight = 1 / 3
  }
  return config
}
const clone_cds_config = (): CdsConfig => structuredClone(DEFAULT_CDS_CONFIG)
const make_cps_config = (f1: number, rmsd_auc: number, kappa: number): CpsConfig => ({
  F1: { ...DEFAULT_CPS_CONFIG.F1, weight: f1 },
  RMSD: { ...DEFAULT_CPS_CONFIG.RMSD, weight: rmsd_auc },
  κ_SRME: { ...DEFAULT_CPS_CONFIG.κ_SRME, weight: kappa },
})

// Every CDS component at the same fraction of its floor->baseline range (geometric
// interpolation for log-scaled components), so all subscores equal 1 - frac.
const cds_values_at = (frac: number): CdsValues =>
  Object.fromEntries(
    Object.values(CDS_COMPONENTS)
      .flat()
      .map(({ key, baseline, floor, log }) => [
        key,
        log ? floor * (baseline / floor) ** frac : floor + frac * (baseline - floor),
      ]),
  )
const perfect_cds_values = cds_values_at(0)
const halfway_cds_values = cds_values_at(0.5)
const baseline_cds_values = cds_values_at(1)

describe(`calculate_cps`, () => {
  it.each([
    { name: `all perfect`, f1: 1.0, rmsd_auc: 1, kappa: 0, expected: 1 },
    { name: `all worst`, f1: 0, rmsd_auc: 0, kappa: 2, expected: 0 },
    { name: `mixed`, f1: 0.75, rmsd_auc: 0.5, kappa: 0.5, expected: 0.6667 },
  ])(
    `returns weighted average for $name metrics with equal weights`,
    ({ f1, rmsd_auc, kappa, expected }) => {
      const config = make_cps_config(1 / 3, 1 / 3, 1 / 3)
      expect(calculate_cps(f1, rmsd_auc, kappa, config)).toBeCloseTo(expected, 4)
    },
  )

  it.each([
    { metric: `F1`, f1: undefined, rmsd: 0.05, kappa: 0.5 },
    { metric: `RMSD`, f1: 0.8, rmsd: undefined, kappa: 0.5 },
    { metric: `κ_SRME`, f1: 0.8, rmsd: 0.05, kappa: undefined },
    { metric: `F1 (NaN)`, f1: NaN, rmsd: 0.05, kappa: 0.5 },
    { metric: `RMSD (NaN)`, f1: 0.8, rmsd: NaN, kappa: 0.5 },
    { metric: `κ_SRME (NaN)`, f1: 0.8, rmsd: 0.05, kappa: NaN },
    { metric: `κ_SRME (Infinity)`, f1: 0.8, rmsd: 0.05, kappa: Infinity },
    { metric: `F1 (negative)`, f1: -1, rmsd: 0.05, kappa: 0.5 },
    { metric: `F1 (>1)`, f1: 2, rmsd: 0.05, kappa: 0.5 },
    { metric: `RMSD (negative)`, f1: 0.8, rmsd: -1, kappa: 0.5 },
    { metric: `RMSD (>1)`, f1: 0.8, rmsd: 1.1, kappa: 0.5 },
    { metric: `κ_SRME (negative)`, f1: 0.8, rmsd: 0.05, kappa: -1 },
    { metric: `κ_SRME (>2)`, f1: 0.8, rmsd: 0.05, kappa: 3 },
    { metric: `every metric`, f1: undefined, rmsd: undefined, kappa: undefined },
  ])(`returns null for invalid required $metric`, ({ f1, rmsd, kappa }) => {
    const config = make_cps_config(0.5, 0.3, 0.2)
    expect(calculate_cps(f1, rmsd, kappa, config)).toBeNull()
  })

  it.each([
    { case: `missing F1`, weights: [0, 0.5, 0.5], vals: [undefined, 1, 0] },
    { case: `missing RMSD`, weights: [0.5, 0, 0.5], vals: [1, undefined, 0] },
    { case: `missing κ_SRME`, weights: [0.5, 0.5, 0], vals: [1, 1, undefined] },
    { case: `out-of-range values`, weights: [0, 1, 0], vals: [1.2, 1, 3] },
  ])(`ignores zero-weight metrics: $case`, ({ weights, vals }) => {
    const config = make_cps_config(weights[0], weights[1], weights[2])
    expect(calculate_cps(vals[0], vals[1], vals[2], config)).toBeCloseTo(1, 5)
  })

  it(`normalizes weights that do not sum to 1`, () => {
    const config = make_cps_config(1.0, 0.5, 0.5)
    expect(calculate_cps(1.0, 0, 2, config)).toBeCloseTo(0.5, 4)
  })

  // all-zero weights leave the score undefined (null, not worst)
  it.each([0, -1, NaN, Infinity, Number.MAX_VALUE])(
    `rejects all-zero, invalid or overflowing weights: %s`,
    (weight) => {
      expect(
        calculate_cps(0.8, 0.05, 0.5, make_cps_config(weight, weight, weight)),
      ).toBeNull()
      const cmds_config = clone_config()
      for (const metric of Object.values(cmds_config)) metric.weight = weight
      expect(calculate_cmds(mixed_md_values, cmds_config)).toBeNull()
      const cds_config = clone_cds_config()
      for (const pillar of Object.values(cds_config)) pillar.weight = weight
      expect(calculate_cds(halfway_cds_values, cds_config)).toBeNull()
    },
  )

  it.each([
    { name: `F1`, value: 0.5, weights: [1, 0, 0], expected: 0.5 },
    { name: `F1 perfect`, value: 1.0, weights: [1, 0, 0], expected: 1.0 },
    // RMSD AUC is already a [0, 1] score and enters CPS unchanged
    { name: `RMSD AUC perfect`, value: 1, weights: [0, 1, 0], expected: 1.0 },
    { name: `RMSD AUC worst`, value: 0, weights: [0, 1, 0], expected: 0.0 },
    { name: `RMSD AUC passthrough`, value: 0.83, weights: [0, 1, 0], expected: 0.83 },
    { name: `κ_SRME perfect`, value: 0, weights: [0, 0, 1], expected: 1.0 },
    { name: `κ_SRME worst`, value: 2, weights: [0, 0, 1], expected: 0.0 },
    { name: `κ_SRME linear`, value: 0.4, weights: [0, 0, 1], expected: 0.8 },
    { name: `κ_SRME midpoint`, value: 1, weights: [0, 0, 1], expected: 0.5 },
  ])(`$name normalizes correctly`, ({ value, weights, expected }) => {
    const config = make_cps_config(weights[0], weights[1], weights[2])
    const args: [number | undefined, number | undefined, number | undefined] = [
      weights[0] > 0 ? value : undefined,
      weights[1] > 0 ? value : undefined,
      weights[2] > 0 ? value : undefined,
    ]
    expect(calculate_cps(...args, config)).toBeCloseTo(expected, 5)
  })

  it(`calculates correct CPS with default weights`, () => {
    // 0.5 * 0.8 + 0.1 * 0.5 + 0.4 * (1 - 0.5 / 2)
    const result = calculate_cps(0.8, 0.5, 0.5, DEFAULT_CPS_CONFIG)
    expect(result).toBeCloseTo(0.75, 5)
  })
})

describe(`CPS_CONFIG reactivity`, () => {
  let original_weights: [number, number, number]

  beforeEach(() => {
    original_weights = [
      CPS_CONFIG.F1.weight,
      CPS_CONFIG.RMSD.weight,
      CPS_CONFIG.κ_SRME.weight,
    ]
  })

  afterEach(() => {
    ;[CPS_CONFIG.F1.weight, CPS_CONFIG.RMSD.weight, CPS_CONFIG.κ_SRME.weight] =
      original_weights
  })

  it(`weight edits must not corrupt DEFAULT_CPS_CONFIG`, () => {
    CPS_CONFIG.F1.weight = 0.9
    expect(DEFAULT_CPS_CONFIG.F1.weight).toBe(0.5)
  })
})

describe(`calculate_cmds`, () => {
  const perfect = { adf_error: 0, vdos_error: 0, pressure_wasserstein: 0 }
  it.each([
    [{ ...perfect, run_time_sec: CMDS_SPEED.floor }, 1],
    [
      {
        adf_error: 100,
        vdos_error: 100,
        pressure_wasserstein: 0.876336,
        run_time_sec: CMDS_SPEED.baseline,
      },
      0.3 / 4,
    ],
    [mixed_md_values, mixed_md_cmds],
    // per-component subscores clamp to [0,1]: the >100% ADF error clamps to subscore
    // 0 and the faster-than-floor speed clamps to 1, so neither over/undershoots
    [{ adf_error: 150, vdos_error: 0, pressure_wasserstein: 0, run_time_sec: 1 }, 0.8],
  ])(`default-weight score for %o = %f`, (values, expected) => {
    expect(calculate_cmds(values, clone_config())).toBeCloseTo(expected, 10)
  })

  it(`averages equal-weight observables without speed`, () => {
    const score = calculate_cmds(observables, observables_only_config())
    expect(score).toBeCloseTo((0.9 + 0.8 + 0.5) / 3, 10)
  })

  it.each([
    [{ adf_error: 10, vdos_error: 20, run_time_sec: 100 }], // missing component
    [{ ...mixed_md_values, pressure_wasserstein: NaN }],
    [{ ...perfect, run_time_sec: 0 }], // log speed scale needs positive wall time
    [{ ...perfect, run_time_sec: 100, adf_error: -1 }],
    [{ ...perfect }], // missing run_time_sec with non-zero speed weight
  ])(`returns null when a non-zero-weight component is invalid: %o`, (values) => {
    expect(calculate_cmds(values, clone_config())).toBeNull()
  })

  it(`penalizes a pressure spike even when it makes histogram overlap look perfect`, () => {
    // Measured on 19,001 frames with a 1 GPa bias, then one frame set to 200 GPa.
    const biased = { ...mixed_md_values, pressure_wasserstein: 1, pressure_error: 100 }
    const spike = {
      ...biased,
      pressure_wasserstein: 1.01047153,
      pressure_error: 0.005263,
    }
    const expected = 0.3 * 0.8 + 0.2 * 0.9 + 0.2 * 0.5 + (0.3 * 0.292112) / 1.292112
    expect(calculate_cmds(biased, clone_config())).toBeCloseTo(expected, 10)
    expect(calculate_cmds(spike, clone_config())).toBeLessThan(expected)
  })

  it(`skips missing components with zero weight`, () => {
    const config = observables_only_config()
    config.pressure_wasserstein.weight = 0
    // mean of (1 - 10/100) and (1 - 20/100) weighted 1/3 each = 0.85
    expect(calculate_cmds({ adf_error: 10, vdos_error: 20 }, config)).toBeCloseTo(0.85)
  })
})

describe(`calculate_cds`, () => {
  it.each([
    [`perfect`, perfect_cds_values, 1],
    [`all at baseline`, baseline_cds_values, 0],
    [`all halfway`, halfway_cds_values, 0.5],
    [`beyond baseline`, { ...baseline_cds_values, pbe_energy_mae: 100 }, 0],
    [`below floor`, { ...perfect_cds_values, force_flips: 0.5 }, 1],
    [
      `pillar weighting`,
      { ...baseline_cds_values, pbe_energy_mae: 0, pbe_force_mae: 0 },
      4 / 9,
    ],
    // force MAE (eV/Å) half its baseline of 2: 4/9 * (5/9 + 4/9 * 1/2)
    [
      `force MAE at 1 eV/Å`,
      { ...baseline_cds_values, pbe_energy_mae: 0, pbe_force_mae: 1 },
      28 / 81,
    ],
  ])(`default-weight score: %s = %f`, (_desc, values, expected) => {
    expect(calculate_cds(values, clone_cds_config())).toBeCloseTo(expected, 10)
  })

  it(`penalizes excluded benchmark elements through coverage`, () => {
    const values = {
      ...perfect_cds_values,
      excluded_formula_reasons: { [`He-He`]: `non-finite repulsive wall` },
    }
    expect(calculate_cds(values, clone_cds_config())).toBeCloseTo(86 / 87, 10)
  })

  it.each([
    [{ ...halfway_cds_values, tortuosity: undefined }],
    [{ ...halfway_cds_values, pbe_force_mae: Number.NaN }],
    [{ ...halfway_cds_values, pbe_force_mae: Number.POSITIVE_INFINITY }],
    [{ ...halfway_cds_values, pbe_force_mae: -1 }],
    [{ ...halfway_cds_values, run_time_sec: 0 }],
  ])(
    `returns null when a non-zero-weight pillar has an invalid component: %o`,
    (values) => {
      expect(calculate_cds(values as CdsValues, clone_cds_config())).toBeNull()
    },
  )

  it(`skips missing components in zero-weight pillars`, () => {
    const config = clone_cds_config()
    config.physicality.weight = 0
    const {
      energy_jump: _energy_jump,
      force_flips: _force_flips,
      tortuosity: _tortuosity,
      ...values
    } = halfway_cds_values

    expect(calculate_cds(values, config)).toBeCloseTo(0.5, 10)
  })
})

it.each([
  {
    task: `md` as const,
    update: (models: ModelData[]) => update_models_cmds(models, clone_config()),
    complete: mixed_md_values,
    // no run_time_sec: stale score must be removed under default (non-zero) speed weight
    incomplete: observables,
    expected: mixed_md_cmds,
  },
  {
    task: `diatomics` as const,
    update: (models: ModelData[]) => update_models_cds(models, clone_cds_config()),
    complete: halfway_cds_values,
    incomplete: { pbe_energy_mae: 1 },
    expected: 0.5,
  },
])(
  `writes metrics.$task.combined_score and deletes it when components are missing`,
  ({ task, update, complete, incomplete, expected }) => {
    // run time lives in the task's cost block
    const { run_time_sec, ...rest } = complete
    const models = [
      { metrics: { [task]: { ...rest, cost: { run_time_sec } } } },
      { metrics: { [task]: { ...incomplete, combined_score: 0.99 } } },
      { metrics: {} },
    ] as unknown as ModelData[]
    update(models)
    const scored = models[0].metrics?.[task] as { combined_score?: number }
    expect(scored.combined_score).toBeCloseTo(expected, 10)
    // incomplete components: stale score removed, not overwritten with NaN (a NaN
    // field would count as present in scatter model counts and export as 'NaN')
    expect(models[1].metrics?.[task]).not.toHaveProperty(`combined_score`)
    expect(models[2].metrics?.[task]).toBeUndefined()
  },
)
