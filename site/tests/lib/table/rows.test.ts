import { CPS_CONFIG } from '#lib/combined-scores.svelte.ts'
import {
  ALL_METRICS,
  DIATOMICS_METRICS,
  MD_METRICS,
  PHONON_METRICS,
  MD_RANK,
  REPRO_COLS,
} from '#lib/labels.ts'
import { get_nested_value, label_data_path, type TaskKey } from '#lib/metrics.ts'
import { MODELS } from '#lib/models.svelte.ts'
import {
  assemble_row_data,
  repro_cell_html,
  test_set_informed_note,
} from '#lib/table/rows.ts'
import type { ModelData } from '#lib/types.ts'
import { describe, expect, it, onTestFinished } from 'vite-plus/test'
import { REPRO_CASES } from '../../index.ts'

describe(`assemble_row_data`, () => {
  const test_model_keys = [`mace-mp-0`, `chgnet-0.3.0`]
  const model_filter = (model: ModelData): boolean =>
    test_model_keys.includes(model.model_key)
  const get_test_rows = () =>
    assemble_row_data(`unique_prototypes`, MODELS.filter(model_filter))
  const tece_model = MODELS.find((model) => model.model_key === `tece-oam-rra-1.0`)
  if (!tece_model) throw new Error(`missing TECE-OAM-RRA-1.0 test fixture`)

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
    const { max_force, max_steps } = mace.hyperparams?.evaluation?.geo_opt ?? {}
    expect(mace_row).toMatchObject({
      max_force: expect.stringContaining(`>${max_force}<`),
      max_steps: expect.stringContaining(`>${max_steps}<`),
      [REPRO_COLS.md.key]: repro_cell_html(mace, `md`),
      [REPRO_COLS.diatomics.key]: repro_cell_html(mace, `diatomics`),
    })
    const cps_vals = rows.map((row) => row.CPS) as number[]
    expect(cps_vals).toStrictEqual(
      cps_vals.toSorted((score_1, score_2) => score_2 - score_1),
    )
    expect(JSON.stringify(mace_row?.Links)).not.toMatch(/icon|title|viewBox/)
  })

  it(`names the models whose CMDS is within run-to-run noise`, () => {
    const models = Object.entries({
      best: 0.9,
      'a<b': 0.895,
      third: 0.885,
      last: 0.8,
    }).map(([model_key, combined_score]) => ({
      ...tece_model,
      model_key,
      model_name: model_key,
      metrics: { md: { combined_score } },
    })) as unknown as ModelData[]
    const rows = assemble_row_data(`unique_prototypes`, models)
    const cells = Object.fromEntries(rows.map((row) => [row.model_key, row[MD_RANK.key]]))
    expect(cells).toEqual({
      best: `<span data-title="Ties with a&lt;b" data-sort-value="1.002">1–2</span>`,
      // ties aren't transitive: the first and third model both tie with this one only
      'a<b': `<span data-title="Ties with best and third" data-sort-value="1.003">1–3</span>`,
      third: `<span data-title="Ties with a&lt;b" data-sort-value="2.003">2–3</span>`,
      last: `<span data-title="No other model is within run-to-run noise" data-sort-value="4.004">4</span>`,
    })
  })

  it(`includes undated, task-only models without discovery metrics`, () => {
    const model_key = `task-only-regression`
    const task_only_model = {
      ...tece_model,
      model_key,
      model_name: `Task-only regression`,
      dates: { ...tece_model.dates, benchmark_added: null },
      metrics: { diatomics: { pbe_energy_mae: 1 } },
    } as ModelData

    const rows = assemble_row_data(`unique_prototypes`, [task_only_model])
    expect(rows).toHaveLength(1)
    expect(rows[0].F1).toBeUndefined()
    expect(rows[0][DIATOMICS_METRICS.pbe_energy_mae.key]).toBe(1)
    expect(rows[0][MD_RANK.key]).toMatch(/^<span data-title="[^"]+">n\/a<\/span>$/)
    // the standard explained n/a cell, not a sort value of NaN
    expect(rows[0].benchmark_added).toBe(
      `<span data-title="Added: not reported.">n/a</span>`,
    )
  })

  it.each([
    { task: `diatomics`, multiplier_key: `diatomics_time_multiplier` },
    { task: `md`, multiplier_key: `md_time_multiplier` },
  ] as const)(
    `computes $task runtime multipliers relative to fastest shown model`,
    ({ task, multiplier_key }) => {
      const rows = assemble_row_data(
        `unique_prototypes`,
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
      model_key: `equflash-29m-oam`,
      diatomics: undefined,
      expected_title: `Diatomics metrics exclude Ac-Ac, Pa-Pa, Th-Th, U-U due to invalid or unsupported curve`,
    },
    {
      model_key: `mixed-diatomics-exclusions`,
      diatomics: {
        excluded_formula_reasons: {
          'H-H': `unsupported "quoted" reason`,
          'He-He': `invalid or unsupported curve`,
          'Li-Li': `invalid or unsupported curve`,
        },
      },
      expected_title:
        `Diatomics metrics exclude H-H due to unsupported &quot;quoted&quot; reason; ` +
        `He-He, Li-Li due to invalid or unsupported curve`,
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
        test_models.filter((model) => model.model_key === model_key),
      )

      expect(row?.Model).toContain(
        `<span class="excluded" title="${expected_title}">*</span>`,
      )
    },
  )
})

it.each([
  [undefined, `unanswered ?`],
  [[], undefined], // answered "none": the plain model name
  [[{ tasks: [`phonons`] }], `informed †`],
])(`name marker for test_set_informed=%o`, (test_set_informed, marker) => {
  const model = { ...MODELS[0], metrics: {}, test_set_informed } as ModelData
  const [{ Model }] = assemble_row_data(`unique_prototypes`, [model])
  const link = /class="(?<css_class>\w+)"[^>]*>(?<mark>.)<\/a>$/.exec(Model)?.groups
  expect(link && `${link.css_class} ${link.mark}`).toBe(marker)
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

it.each([
  [REPRO_CASES.reproduced, `Reproduced`, `0`, `Rerun reproduced within 0.1%`],
  [REPRO_CASES.drifted, `Drifted`, `2`, `Rerun drifted (environment change): torch 2.9`],
  [REPRO_CASES.inconclusive, `Inconclusive`, `1`, `Rerun inconclusive: noisy rerun`],
  [undefined, `not checked`, `3`, `No rerun check yet`],
])(`repro_cell_html(%o)`, (reproducibility, text, rank, title) => {
  const model = { ...MODELS[0], metrics: { md: { reproducibility } } }
  const cell = new DOMParser()
    .parseFromString(repro_cell_html(model, `md`), `text/html`)
    .querySelector(`span`)
  // innerHTML: the table shows markup beyond text formatting tags as raw text
  expect([cell?.innerHTML, cell?.dataset.sortValue, cell?.title]).toEqual([
    text,
    rank,
    reproducibility ? `Checked ${reproducibility.checked}. ${title}` : title,
  ])
})
