import DATASETS from '$pkg/datasets.yml'
import { MODELS } from '#lib/models.svelte.ts'
import {
  ALL_METRICS,
  DIATOMICS_METRICS,
  MD_METRICS,
  PHONON_METRICS,
} from '#lib/labels.ts'
import { CMDS_CONFIG, CPS_CONFIG } from '#lib/combined-scores.svelte.ts'
import {
  assemble_row_data,
  cost_annotation,
  format_metric,
  format_train_set,
  get_nested_value,
  label_data_path,
  missing_metric_reason,
  openness_text,
  repro_cell_html,
  sort_models,
  test_set_informed_note,
  type TaskKey,
} from '#lib/metrics.ts'
import type { ModelData } from '#lib/types.ts'
import { describe, expect, it, onTestFinished } from 'vite-plus/test'
import { REPRO_CASES } from '../index.ts'

// labels own their direction (no fallback list), so a metric added without `better` would
// silently lose its heatmap orientation and better-hint
it(`every metric declares a direction except the deliberate exceptions`, () => {
  const no_direction = Object.values(ALL_METRICS)
    .filter(({ better }) => better !== `higher` && better !== `lower`)
    .map(({ key }) => key)
  expect(no_direction).toEqual([
    `κ_SRD`,
    `symmetry_increase_1e-2`,
    `symmetry_increase_1e-5`,
  ])
})

it.each([
  [
    { S: false, D: true, W: false },
    `Closed source code, open training data, closed weights`,
  ],
  [
    { S: true, D: false, W: true },
    `Open source code, closed training data, open weights`,
  ],
] as const)(`openness_text(%o) spells out each part`, (openness, expected) => {
  expect(openness_text(openness)).toBe(expected)
})

describe(`format_train_set`, () => {
  const mp2022 = DATASETS[`MP 2022`]
  const mptrj = DATASETS.MPtrj

  it.each([`MP 2022`, `OC22`, `OCx24`])(
    `formats single training set %s correctly`,
    (key) => {
      const dataset = DATASETS[key]
      const result = format_train_set([key], {
        n_training_structures: dataset.n_structures,
        n_training_materials: dataset.n_materials,
      })

      expect(result).toContain(`/data/${dataset.slug}`)
      if (dataset.n_structures === null || dataset.n_materials == null) {
        expect(result).toContain(`size not fully reported`)
        expect(result).toContain(
          dataset.n_structures === null
            ? `unknown number of structures`
            : `material count not reported`,
        )
        expect(result).toContain(`n/a`)
        expect(result).not.toContain(`data-sort-value=`)
        return
      }
      expect(result).toContain(`data-sort-value="${dataset.n_materials}"`)
      expect(result).toContain(key)
      expect(result).toContain(`materials in training set`)
    },
  )

  it(`renders _x dataset-key suffixes as subscripts`, () => {
    const result = format_train_set([`MDR-MP PBE ω_q`], {})
    expect(result).toContain(`ω<sub>q</sub>`)
    expect(result).not.toContain(`ω_q`)
  })

  it(`formats multiple training sets correctly`, () => {
    const model = {
      n_training_structures: (mp2022.n_structures ?? 0) + (mptrj.n_structures ?? 0),
      n_training_materials: (mp2022.n_materials ?? 0) + (mptrj.n_materials ?? 0),
    }
    const result = format_train_set([`MP 2022`, `MPtrj`], model)

    expect(result).toContain(`data-sort-value="${model.n_training_materials}"`)
    expect(result).toContain(mp2022.name)
    expect(result).toContain(mptrj.name)
  })

  it.each([
    [[`MPtrj`, `OMat24`, `sAlex`], `OAM`],
    [[`MPtrj`, `OMat24`, `sAlex`, `ELEMENTA`], `OAM+<a href="/data/`],
    [[`MPtrj`, `sAlex`], `<a href="/data/`],
  ])(`collapses OMat24 + sAlex + MPtrj in %o into one OAM label`, (sets, cell_start) => {
    const result = format_train_set(sets, {})
    const cell = /<small>(?<cell>.*)<\/small>/.exec(result)?.groups?.cell ?? ``
    expect(cell.startsWith(cell_start)).toBe(true)
    // the cell names each OAM dataset at most once (as OAM), the tooltip lists them all
    expect(cell).not.toContain(`>OMat24<`)
    for (const key of sets) expect(result).toContain(DATASETS[key].name)
  })

  it(`shows materials and structures when they differ`, () => {
    const result = format_train_set([`MPtrj`], {
      n_training_structures: mptrj.n_structures,
      n_training_materials: mptrj.n_materials,
    })
    expect(result).toContain(`<small>(`)
    expect(result).toContain(`materials in training set (`)
    expect(result).toContain(`structures`)
  })

  it(`throws for unknown training sets`, () => {
    expect(() => format_train_set([`MP 2022`, `NonExistent`], {})).toThrow(
      `Training set NonExistent not found in DATASETS`,
    )
  })

  it(`never presents structures as materials when the material count is absent`, () => {
    const { n_structures, n_materials, slug } = DATASETS[`MAD-1.6`]
    expect(n_materials).toBeUndefined()
    const result = format_train_set([`MAD-1.6`], { n_training_structures: n_structures })
    expect(result).toContain(`362,646 structures; material count not reported`)
    expect(result).not.toContain(`362,646 materials`)
    expect(result).not.toContain(`0 materials`)
    expect(result).not.toContain(`data-sort-value=`)
    expect(result).toContain(`<a href="/data/${slug}"`)
  })
})

describe(`assemble_row_data`, () => {
  const test_model_keys = [`mace-mp-0`, `chgnet-0.3.0`]
  const model_filter = (model: ModelData): boolean =>
    test_model_keys.includes(model.model_key)
  const get_test_rows = () => assemble_row_data(`unique_prototypes`, model_filter)
  const tece_model = MODELS.find((model) => model.model_key === `tece-oam-rra-1.0`)
  if (!tece_model) throw new Error(`missing TECE-OAM-RRA-1.0 test fixture`)
  const gnome = MODELS.find(({ model_key }) => model_key === `gnome`)
  if (!gnome) throw new Error(`Missing GNoME test fixture`)

  it(`returns formatted rows for selected models with expected properties`, () => {
    const rows = get_test_rows()

    expect(rows).toHaveLength(test_model_keys.length)
    const mace_row = rows.find((row) => row.Model.includes(`mace-mp-0`))

    expect(mace_row?.model_key).toBe(`mace-mp-0`)
    expect(mace_row?.graph_construction_radius).toBe(
      `<span data-sort-value="6">6 Å</span>`,
    )
    // Missing metadata carries its own explanation.
    const n_layers_val = mace_row?.n_layers as string
    expect(n_layers_val).toMatch(
      /^<span (?:data-sort-value="\d+">\d+|data-title="[^"]+">n\/a)<\/span>$/,
    )
    // phonon cells carry the raw YAML values from each label's data path
    const mace = MODELS.find(({ model_key }) => model_key === `mace-mp-0`)
    if (!mace) throw new Error(`Missing mace-mp-0`)
    for (const metric of Object.values(PHONON_METRICS)) {
      const expected = get_nested_value(mace, label_data_path(metric))
      expect(typeof expected, metric.key).toBe(`number`)
      expect(mace_row?.[metric.key]).toBe(expected)
    }
    const cps_vals = rows.map((row) => row.CPS) as number[]
    expect(cps_vals).toStrictEqual(
      cps_vals.toSorted((score_1, score_2) => score_2 - score_1),
    )
    expect(JSON.stringify(mace_row?.Links)).not.toMatch(/icon|title|viewBox/)
  })

  it(`includes task-only models without discovery metrics`, () => {
    const model_key = `task-only-regression`
    const task_only_model = {
      ...tece_model,
      model_key,
      model_name: `Task-only regression`,
      metrics: { diatomics: { pbe_energy_mae: 1 } },
    } as ModelData

    const rows = assemble_row_data(
      `unique_prototypes`,
      (model) => model.model_key === model_key,
      () => true,
      [task_only_model],
    )
    expect(rows).toHaveLength(1)
    expect(rows[0].F1).toBeUndefined()
    expect(rows[0][DIATOMICS_METRICS.pbe_energy_mae.key]).toBe(1)
  })

  it.each([
    [ALL_METRICS.RMSD, {}, `predicts only energies`, false, `E`],
    [PHONON_METRICS.κ_SRME, {}, `requires forces`, false, `E`],
    [MD_METRICS.md_combined_score, {}, `no results reported`, true],
    [DIATOMICS_METRICS.diatomics_combined_score, {}, `no results reported`, true],
    [
      ALL_METRICS.RMSD,
      {
        geo_opt: { status: `not_applicable`, reason: `No structure relaxation support.` },
      },
      `unsupported. No structure relaxation support.`,
      false,
    ],
    [
      PHONON_METRICS.κ_SRME,
      { phonons: { status: `pending`, reason: `Evaluation is queued.` } },
      `pending. Evaluation is queued.`,
      true,
    ],
    [
      PHONON_METRICS.κ_SRME,
      { phonons: { status: `not_available`, reason: `Predictions were not retained.` } },
      `unavailable. Predictions were not retained.`,
      true,
    ],
    [
      PHONON_METRICS.κ_SRME,
      {
        phonons: {
          status: `partial`,
          reason: `Missing conductivity predictions.`,
          kappa_103: {},
        },
      },
      `incomplete results. Missing conductivity predictions.`,
      true,
    ],
    [
      MD_METRICS.md_combined_score,
      { md: { adf_error: 0, vdos_error: 0, pressure_error: 0 } },
      `runtime not reported`,
      false,
    ],
    [
      MD_METRICS.md_max_gpu_mem_gb,
      { md: { vdos_error: 0 } },
      `peak memory not reported`,
      false,
    ],
    [ALL_METRICS.CPS, {}, `requires forces`, true, `E`],
    [ALL_METRICS.CPS, {}, `no results reported`, true],
  ] as const)(
    `explains missing results (%#)`,
    (label, metrics, expected, invite, targets: ModelData['targets'] = `EFS_G`) => {
      const model = { ...tece_model, targets, metrics } as ModelData
      const reason = missing_metric_reason(model, label)
      expect(reason).toContain(expected)
      expect(
        reason.match(/Contributions welcome to add missing model predictions/g) ?? [],
      ).toHaveLength(invite ? 1 : 0)
      if (invite)
        expect(reason).toMatch(
          /Contributions welcome to add missing model predictions\.$/,
        )
    },
  )

  it(`reads the CDS speed input from the diatomics cost block`, () => {
    const diatomics = { cost: { source: `runner`, hardware: `H200`, run_time_sec: 100 } }
    const model = { ...tece_model, metrics: { diatomics } } as ModelData
    const reason = missing_metric_reason(
      model,
      DIATOMICS_METRICS.diatomics_combined_score,
    )
    expect(reason).not.toMatch(/runtime|run time|wall time/i)
  })

  it.each([
    ALL_METRICS.CPS,
    ALL_METRICS.RMSD,
    PHONON_METRICS.κ_SRME,
    MD_METRICS.md_combined_score,
    MD_METRICS.md_run_time_sec,
    MD_METRICS.md_max_gpu_mem_gb,
    DIATOMICS_METRICS.diatomics_combined_score,
  ])(`explains GNoME's missing $label without soliciting predictions`, (label) => {
    const reason = missing_metric_reason(gnome, label)
    expect(reason).not.toMatch(/Contributions welcome|not evaluated yet/)
    expect(reason).toMatch(/Model weights are not publicly available\.$/)
    expect(reason.match(/Model weights are not publicly available\./g)).toHaveLength(1)
  })

  it.each([
    { task: `diatomics`, multiplier_key: `diatomics_time_multiplier` },
    { task: `md`, multiplier_key: `md_time_multiplier` },
  ] as const)(
    `computes $task runtime multipliers relative to fastest shown model`,
    ({ task, multiplier_key }) => {
      const rows = assemble_row_data(
        `unique_prototypes`,
        (model) => model.model_key.startsWith(`${task}-time-`),
        () => true,
        Object.entries({
          Fast: 10,
          Medium: 20,
          Slow: 40,
          Zero: 0,
          Missing: undefined,
          Infinite: Infinity,
          NaN: Number.NaN,
        }).map(([model_name, run_time_sec]) => ({
          ...tece_model,
          model_key: `${task}-time-${model_name.toLowerCase()}`,
          model_name,
          metrics: {
            ...tece_model.metrics,
            [task]: run_time_sec === undefined ? {} : { cost: { run_time_sec } },
          },
        })),
      )

      expect(
        Object.fromEntries(
          rows.map((row) => [
            row.model_name,
            (row as Record<string, unknown>)[multiplier_key],
          ]),
        ),
      ).toEqual({
        Fast: 1,
        Medium: 2,
        Slow: 4,
        Zero: undefined,
        Missing: undefined,
        Infinite: undefined,
        NaN: undefined,
      })
    },
  )

  it.each([
    {
      model_key: `sevennet-l3i5`,
      diatomics: undefined,
      expected_title: `Diatomics metrics exclude He-He due to exploding errors`,
    },
    {
      model_key: `mixed-diatomics-exclusions`,
      diatomics: {
        excluded_formula_reasons: {
          'H-H': `unsupported "quoted" reason`,
          'He-He': `exploding errors`,
          'Li-Li': `exploding errors`,
        },
      },
      expected_title:
        `Diatomics metrics exclude H-H due to unsupported &quot;quoted&quot; reason; ` +
        `He-He, Li-Li due to exploding errors`,
    },
  ])(
    `renders name-marker tooltip for $model_key`,
    ({ model_key, diatomics, expected_title }) => {
      const test_models = [
        ...MODELS,
        ...(diatomics
          ? [
              {
                ...tece_model,
                model_key,
                model_name: `Mixed Diatomics Exclusions`,
                metrics: { ...tece_model.metrics, diatomics },
              } as ModelData,
            ]
          : []),
      ]
      const [row] = assemble_row_data(
        `unique_prototypes`,
        (model) => model.model_key === model_key,
        () => true,
        test_models,
      )

      expect(row?.Model).toContain(
        `<span class="excluded" title="${expected_title}">*</span>`,
      )
    },
  )
})

// ordering rules are matterviz's sort_table_rows; this covers the site-side mapping
it.each([
  [`Model`, `asc`, [`a9`, `a10`, `b`, `c`]],
  [`Model`, `desc`, [`c`, `b`, `a10`, `a9`]],
  [`metrics.F1`, `asc`, [`b`, `a10`, `a9`, `c`]],
  [`metrics.F1`, `desc`, [`a10`, `b`, `a9`, `c`]],
] as const)(`sort_models by %s %s`, (sort_by, order, expected) => {
  const models = [
    { model_name: `b`, metrics: { F1: 0.2 } },
    { model_name: `a10`, metrics: { F1: 0.9 } },
    { model_name: `a9`, metrics: { F1: NaN } },
    { model_name: `c`, metrics: {} },
  ] as unknown as ModelData[]
  const names = sort_models(models, sort_by, order).map(({ model_name }) => model_name)
  expect(names).toStrictEqual(expected)
})

const note = (tasks: string, plural = false) =>
  `${tasks} test set${plural ? `s` : ``} informed this model's development`

// a score is flagged only when its own task's test set informed the model; CPS when any of
// its weighted tasks did; runtimes, memory and slowdowns never. Tasks are given per evidence
// entry, so the note must merge entries, drop repeats and list tasks in MODELING_TASKS order.
it.each([
  [ALL_METRICS.F1, [[`discovery`]], note(`Discovery`)],
  [ALL_METRICS.κ_SRME, [[`discovery`]], undefined],
  [ALL_METRICS.κ_SRME, [[`discovery`], [`phonons`]], note(`Phonons`)],
  [ALL_METRICS.CPS, [[`phonons`]], note(`Phonons`)],
  [
    ALL_METRICS.CPS,
    [[`phonons`, `geo_opt`]],
    note(`Geometry Optimization and Phonons`, true),
  ],
  [
    ALL_METRICS.CPS,
    [[`phonons`], [`discovery`, `phonons`]],
    note(`Discovery and Phonons`, true),
  ],
  [ALL_METRICS.CPS, [[`md`]], undefined],
  [ALL_METRICS.F1, undefined, undefined],
  // no label: every informed task (the model-name †)
  [
    undefined,
    [[`phonons`], [`md`, `discovery`]],
    note(`Discovery, Phonons, and Molecular Dynamics`, true),
  ],
  [undefined, undefined, undefined],
  [MD_METRICS.md_run_time_sec, [[`md`]], undefined],
  [MD_METRICS.md_time_multiplier, [[`md`]], undefined],
] as const)(`test_set_informed_note(%o, %o)`, (label, task_lists, expected) => {
  const test_set_informed = task_lists?.map((tasks: readonly TaskKey[]) => ({ tasks }))
  expect(test_set_informed_note({ test_set_informed }, label)).toBe(expected)
})

it(`test_set_informed_note skips CPS tasks weighted zero`, () => {
  const { weight } = CPS_CONFIG.κ_SRME
  onTestFinished(() => {
    CPS_CONFIG.κ_SRME.weight = weight
  })
  CPS_CONFIG.κ_SRME.weight = 0
  expect(
    test_set_informed_note(
      { test_set_informed: [{ tasks: [`phonons`] }] },
      ALL_METRICS.CPS,
    ),
  ).toBeUndefined()
})

describe(`cost and reproducibility`, () => {
  const cost = { source: `salvaged`, hardware: `NVIDIA H200`, run_time_sec: 1e4 }
  const timed = { metrics: { md: { cost }, diatomics: { cost } } }
  const tag = `NVIDIA H200 (earlier cluster run), not normalized across hardware`
  it.each([
    [MD_METRICS.md_run_time_sec, timed, `Timed on ${tag}`],
    [DIATOMICS_METRICS.diatomics_max_rss_gb, timed, `Timed on ${tag}`],
    [MD_METRICS.md_combined_score, timed, `Speed subscore timed on ${tag}`],
    [DIATOMICS_METRICS.diatomics_combined_score, timed, `Speed subscore timed on ${tag}`],
    [MD_METRICS.md_run_time_sec, { metrics: { md: {} } }, undefined],
    [ALL_METRICS.CPS, timed, undefined],
  ])(`cost_annotation(%s)`, (label, model, expected) => {
    expect(cost_annotation(model, label)).toBe(expected)
  })

  it(`drops the GPU from combined scores once Speed has no weight`, () => {
    const { weight } = CMDS_CONFIG.run_time_sec
    CMDS_CONFIG.run_time_sec.weight = 0
    onTestFinished(() => {
      CMDS_CONFIG.run_time_sec.weight = weight
    })
    expect(cost_annotation(timed, MD_METRICS.md_combined_score)).toBeUndefined()
  })

  it.each([
    [REPRO_CASES.reproduced, `✓ Reproduced`, `0`, `Rerun reproduced within 0.1%`],
    [
      REPRO_CASES.drifted,
      `≠ Drifted`,
      `2`,
      `Rerun drifted (environment change): torch 2.9`,
    ],
    [REPRO_CASES.inconclusive, `? Inconclusive`, `1`, `Rerun inconclusive`],
    [undefined, `not checked`, `3`, `No rerun check yet`],
  ])(`repro_cell_html(%o)`, (reproducibility, text, rank, title) => {
    const model = { ...MODELS[0], metrics: { md: { reproducibility } } }
    const cell = new DOMParser()
      .parseFromString(repro_cell_html(model, `md`), `text/html`)
      .querySelector(`span`)
    expect([cell?.textContent, cell?.dataset.sortValue, cell?.title]).toEqual([
      text,
      rank,
      title,
    ])
  })
})

describe(`format_metric`, () => {
  it.each([
    [MD_METRICS.md_run_time_sec, 10_720.95, `2h 58m 41s`],
    [DIATOMICS_METRICS.diatomics_run_time_sec, 108.15, `1m 48s`],
    // GB values stay plain decimals: SI prefixes would print 0.763 GB as 763m
    [MD_METRICS.md_max_gpu_mem_gb, 0.763, `0.763`],
    [MD_METRICS.md_max_rss_gb, 22.27, `22.3`],
    [DIATOMICS_METRICS.diatomics_max_gpu_mem_gb, 0.083, `0.083`],
  ])(`formats %s.key %s as %s`, (label, value, expected) => {
    expect(format_metric(value, label)).toBe(expected)
  })
})
