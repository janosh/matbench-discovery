import { goto } from '$app/navigation'
import { page } from '$app/state'
import data_files from '$pkg/data-files.yml'
import {
  DIATOMICS_METRICS,
  DISCOVERY_SET_LABELS,
  HYPERPARAMS,
  MD_METRICS,
} from '#lib/labels.ts'
import { training_set_link } from '#lib/metrics.ts'
import { UNANSWERED_NOTE } from '#lib/table/rows.ts'
import { comparison } from '#lib/model-comparison.svelte.ts'
import {
  ACTIVE_MODELS,
  get_pred_file_urls,
  make_table_filters,
  MODELS,
  score_weight_records,
} from '#lib/models.svelte.ts'
import MetricsTable from '#lib/table/MetricsTable.svelte'
import type { DiscoverySet, Label, ModelData } from '#lib/types.ts'
import { tick, type ComponentProps } from 'svelte'
import { beforeEach, describe, expect, it, onTestFinished, vi } from 'vite-plus/test'
import {
  doc_query,
  header_name,
  mount,
  mount_with_url,
  navigate,
  open_column_menu,
  patch_model,
  query_param,
  reset_comparison,
  selected_only_toggle,
} from '../index.ts'
import app_css from '#site/src/app.css?raw'

const mount_table = (props: ComponentProps<typeof MetricsTable> = {}) =>
  mount(MetricsTable, { target: document.body, props })

// all header cells except the structural rank (#) column HeatmapTable renders
// for show_row_numbers
const header_cells = () => [
  ...document.querySelectorAll<HTMLTableCellElement>(`th:not(.row-num-col)`),
]
const header_names = () => header_cells().map(header_name)

// Mock MetricsTable's (max-width: 600px) media query; returns a resize function.
const mock_mobile_media = (initial_mobile: boolean) => {
  let is_mobile = initial_mobile
  const media = Object.assign(new EventTarget(), {
    matches: is_mobile,
    media: `(max-width: 600px)`,
    onchange: null,
    addListener: () => {},
    removeListener: () => {},
  }) as MediaQueryList
  Object.defineProperty(media, `matches`, { get: () => is_mobile })
  const match_media = window.matchMedia
  vi.spyOn(window, `matchMedia`).mockImplementation((query) =>
    query === media.media ? media : match_media(query),
  )
  return async (mobile: boolean): Promise<void> => {
    is_mobile = mobile
    media.dispatchEvent(new Event(`change`))
    await tick()
  }
}
const ranking_context = () =>
  doc_query(`.ranking-context`).textContent?.replaceAll(/\s+/g, ` `)
// open the info popover holding the †, * and CPS notes and return its text
const table_notes = async (): Promise<string | undefined> => {
  doc_query<HTMLButtonElement>(`button[aria-label="Table notes"]`).click()
  await tick()
  return doc_query(`.table-notes`).textContent?.replaceAll(/\s+/g, ` `)
}
// click a column's visibility checkbox in the (popover) column menu
const toggle_column = async (name: string): Promise<void> => {
  const column_menu = await open_column_menu()
  const label = [...column_menu.querySelectorAll(`label`)].find(
    (candidate) => candidate.textContent?.trim() === name,
  )
  if (!label) throw new Error(`No column checkbox labeled ${name}`)
  doc_query<HTMLInputElement>(`input`, label).click()
}

const visible_row_count = (
  extra_filter: (model: ModelData) => boolean = make_table_filters().matches,
) => ACTIVE_MODELS.filter(extra_filter).length

// table filters with the default require-forces constraint cleared (shows all models
// incl. energy-only ones)
const all_targets_filters = () => {
  const filters = make_table_filters()
  filters.targets = {}
  return filters
}

// Row-level logic is exercised on every 5th default-visible model at ~1/5 the full
// table's render cost; column-level tests use only the first 3 of those.
const sampled_keys = new Set(
  ACTIVE_MODELS.filter(make_table_filters().matches)
    .filter((_, idx) => idx % 5 === 0)
    .map(({ model_key }) => model_key),
)
const sampled_models = ({ model_key }: ModelData) => sampled_keys.has(model_key)
const few_keys = new Set([...sampled_keys].slice(0, 3))
const few_models = ({ model_key }: ModelData) => few_keys.has(model_key)
const col_keys_filter =
  (...keys: string[]) =>
  (col: Label) =>
    keys.includes(col.key)
const model_col_only = col_keys_filter(`Model`)

describe(`MetricsTable`, () => {
  // the module-level comparison store persists across tests
  beforeEach(reset_comparison)
  // model behind each rendered row, resolved from its Model-cell link
  const row_models = (): ModelData[] =>
    [...document.querySelectorAll(`tbody td[data-col="Model"]`)].map((cell) => {
      const link = doc_query(`a[href^="/models/"]`, cell)
      const model_key = link.getAttribute(`href`)?.slice(`/models/`.length)
      const model = ACTIVE_MODELS.find((md) => md.model_key === model_key)
      if (!model) throw new Error(`no model for row link ${link.outerHTML}`)
      return model
    })

  it(`renders columns, header tooltips and prediction downloads`, async () => {
    let discovery_set = $state<DiscoverySet>(`unique_prototypes`)
    mount_table({
      col_filter: () => true,
      model_filter: few_models,
      get discovery_set() {
        return discovery_set
      },
    })

    const table = doc_query(`table`)
    const table_container = doc_query(`.table-container`)
    expect(table_container.style.getPropertyValue(`--table-column-max-width`)).toBe(
      `14.4em`,
    )
    expect(table_container.style.getPropertyValue(`--table-row-num-padding-left`)).toBe(
      `0`,
    )

    const header_texts = header_cells().map((header) =>
      header.textContent?.trim().replaceAll(/\s+/g, ` `),
    )
    // Model stays first and Org is a regular metadata column at the far right.
    expect(header_texts[0]).toBe(`Model`)
    expect(header_texts.at(-1)).toBe(`Org`)
    const metric_order = [`CPS ↑`, `F1`, `DAF`].map((col) => header_texts.indexOf(col))
    expect(metric_order).toStrictEqual([...metric_order].toSorted((n1, n2) => n1 - n2))

    const initial_rows = [...table.querySelectorAll(`tbody tr`)]
    const context_group = doc_query(`.ranking-context`)
    expect(context_group.getAttribute(`role`)).toBe(`group`)
    expect(context_group.getAttribute(`aria-label`)).toBe(`Ranking context`)
    expect(ranking_context()).toContain(`Sorted by CPS (descending)`)
    const notes = await table_notes()
    expect(notes).toContain(
      `discovery F1 (50%), geometry RMSD AUC (10%), and phonons κSRME (40%). MD and diatomics are excluded`,
    )
    expect(notes).toContain(`CPS uses unique-prototype discovery scores`)
    for (const subset of [`full_test_set`, `unique_prototypes`] as const) {
      discovery_set = subset
      await tick()
      expect(ranking_context()).toContain(
        `Discovery: ${DISCOVERY_SET_LABELS[subset].label}`,
      )
      const models = row_models()
      for (const [idx, row] of [...table.querySelectorAll(`tbody tr`)].entries()) {
        expect(row).toBe(initial_rows[idx])
        const f1 = models[idx].metrics?.discovery?.[subset]?.F1
        // each row shows its own model's F1 for the selected subset
        const f1_text = doc_query(`td[data-col="F1"]`, row)
          .textContent?.replace(`†`, ``)
          .trim()
        if (f1 == null) expect(f1_text).toBe(`n/a`)
        else expect(Number(f1_text)).toBeCloseTo(f1, 3)
      }
    }

    const org_cell = doc_query(`td[data-col="Org"]:has(.org-preview)`)
    expect(org_cell.getAttribute(`style`)).not.toContain(`min-width:`)
    const cps_header = header_cells().find((header) => header_name(header) === `CPS`)
    if (!cps_header) throw new Error(`CPS header is missing`)
    const style = document.createElement(`style`)
    // happy-dom's CSS parser swallows the first rule after a bare @import.
    style.textContent = app_css.replaceAll(/^@import[^;]+;/gm, ``)
    document.body.append(style)
    cps_header.style.fontWeight = `700`
    await tick()
    expect(getComputedStyle(doc_query(`.control-buttons`)).alignItems).toBe(`baseline`)
    expect(doc_query(`.control-buttons`).firstElementChild).toBe(
      doc_query(`.control-buttons > [aria-label="Active model filters"]`),
    )
    for (const action of document.querySelectorAll(`.control-buttons > :is(button, a)`)) {
      expect(getComputedStyle(action).whiteSpace).toBe(`nowrap`)
    }
    // a described header is a button explaining itself in the shared tooltip on focus
    const trigger = doc_query<HTMLButtonElement>(`button`, cps_header)
    trigger.dispatchEvent(new FocusEvent(`focusin`, { bubbles: true }))
    await vi.waitFor(() => {
      const content = doc_query(`.tooltip-content`)
      expect(content.textContent).toContain(`Combined Performance Score`)
      expect(content.textContent).toContain(`(higher=better)`)
    })

    const links_button = doc_query<HTMLButtonElement>(
      `tbody button[aria-label="Links and prediction files"]`,
    )
    expect(document.querySelector(`.links-dropdown`)).toBeNull()

    // outside-press and Escape dismissal is the Popover's own (native light dismiss)
    for (const open of [true, false]) {
      links_button.click()
      await tick()
      expect(links_button.getAttribute(`aria-expanded`)).toBe(String(open))
      const dropdown = document.querySelector(`.links-dropdown`)
      expect(
        /Prediction files .* \([\d.]+[kMG]B\)/.test(dropdown?.textContent ?? ``),
      ).toBe(open)
    }
  })

  it(`marks test-set-informed models once by name and their scores in tooltips, all upright`, async () => {
    const [informed, plain] = ACTIVE_MODELS.filter(({ CPS }) => Number.isFinite(CPS))
    const { model_key: informed_key } = informed
    const evidence = { source: `authors`, reason: ``, url: `` } as const
    patch_model(informed, {
      test_set_informed: [
        { ...evidence, tasks: [`phonons`] },
        { ...evidence, tasks: [`discovery`] },
      ],
    })
    patch_model(plain, { test_set_informed: undefined })
    mount_table({
      model_filter: (model: ModelData) => [informed, plain].includes(model),
      col_filter: col_keys_filter(`Model`, `CPS`, `F1`, `RMSD`, `κ_SRME`),
    })
    const model_row = (model_key: string) => {
      const row = doc_query(`a[href="/models/${model_key}"]`).closest(`tr`)
      if (!row) throw new Error(`Missing ${model_key} row`)
      return row
    }
    const informed_cols = (model_key: string) =>
      [...model_row(model_key).querySelectorAll(`td span[data-title]`)]
        .filter((span) =>
          span.getAttribute(`data-title`)?.includes(`informed this model`),
        )
        .map((span) => span.closest(`td`)?.getAttribute(`data-col`))
    // RMSD is unflagged: geometry optimization did not inform this model
    expect(new Set(informed_cols(informed_key))).toEqual(
      new Set([`CPS`, `F1`, `κ<sub>SRME</sub>`]),
    )
    expect(informed_cols(plain.model_key)).toEqual([])
    // score cells carry no styling class, so every number renders upright
    expect(model_row(informed_key).querySelector(`td span.informed`)).toBeNull()
    expect(model_row(plain.model_key).querySelector(`a.informed`)).toBeNull()
    // one † per row, in the model cell, linking to the evidence
    const daggers = model_row(informed_key).querySelectorAll(`a.informed`)
    expect(daggers).toHaveLength(1)
    const [dagger] = daggers
    expect(dagger.closest(`td`)?.getAttribute(`data-col`)).toBe(`Model`)
    expect(dagger.getAttribute(`href`)).toBe(`/models/${informed_key}#test-set-informed`)
    expect(dagger.getAttribute(`title`)).toBe(
      `Discovery and Phonons test sets informed this model's development (click for the evidence)`,
    )
    const kappa = model_row(informed_key).querySelector(
      `td[data-col="κ<sub>SRME</sub>"] span[data-title]`,
    )
    expect(kappa?.getAttribute(`data-title`)).toContain(
      `Phonons test set informed this model's development`,
    )
    const notes = await table_notes()
    expect(notes).toContain(`† A benchmark test set informed`)
    expect(notes).toContain(`? ${UNANSWERED_NOTE}. No mark:`)
    // one † per informed row, none in score cells
    expect(doc_query(`table`).textContent?.match(/†/g)).toHaveLength(1)
  })

  it(`omits the notes button when no listed model has a †, ? or * and CPS is hidden`, () => {
    const plain_model = ACTIVE_MODELS.find(
      ({ targets, metrics }) =>
        targets !== `E` && !metrics?.diatomics?.excluded_formula_reasons,
    )
    if (!plain_model) throw new Error(`missing model without exclusions`)
    patch_model(plain_model, { test_set_informed: [] }) // answered "none"
    mount_table({
      model_filter: ({ model_key }: ModelData) => model_key === plain_model.model_key,
      col_filter: col_keys_filter(`Model`, `F1`),
    })
    expect(row_models()).toEqual([plain_model])
    expect(document.querySelector(`button[aria-label="Table notes"]`)).toBeNull()
  })

  it(`explains every n/a cell and displays the reason on hover`, async () => {
    const energy_model = ACTIVE_MODELS.find(({ targets }) => targets === `E`)
    const force_model = ACTIVE_MODELS.find(
      ({ targets, openness }) => targets !== `E` && openness.W,
    )
    if (!energy_model || !force_model) throw new Error(`Missing test models`)
    patch_model(force_model, { metrics: { ...force_model.metrics, md: undefined } })
    mount_table({
      model_filter: (model: ModelData) => [energy_model, force_model].includes(model),
      filters: all_targets_filters(),
      col_filter: () => true,
    })
    await tick()
    const missing_cells = [...document.querySelectorAll(`tbody td`)].filter(
      (cell) => cell.textContent?.trim() === `n/a`,
    )
    expect(missing_cells.length).toBeGreaterThan(0)
    for (const cell of missing_cells) {
      const trigger = doc_query(`[data-title]`, cell)
      expect(trigger.getAttribute(`data-title`)).not.toBe(`Not available`)
      expect(trigger.getAttribute(`data-title`)?.length).toBeGreaterThan(15)
    }
    const unsupported = doc_query(`a[href="/models/${energy_model.model_key}"]`).closest(
      `tr`,
    )
    const pending = doc_query(`a[href="/models/${force_model.model_key}"]`).closest(`tr`)
    if (!unsupported || !pending) throw new Error(`Missing model rows`)
    expect(
      doc_query(`td[data-col="RMSD AUC"] [data-title]`, unsupported).dataset.title,
    ).toContain(`requires forces`)
    const pending_cell = doc_query(`td[data-col="CMDS"]`, pending)
    expect(pending_cell.getAttribute(`data-sort-value`)).toBeNull()
    const trigger = doc_query(`[data-title]`, pending_cell)
    trigger.dispatchEvent(new PointerEvent(`pointerover`, { bubbles: true }))
    await vi.waitFor(() => {
      expect(doc_query(`.custom-tooltip .tooltip-content`).textContent).toBe(
        `Molecular Dynamics: no results reported. Contributions welcome to add missing model predictions.`,
      )
    })
  })

  it.each([
    {
      n_valid: 66,
      n_eligible: 73,
      failed_elements: [`Cs`, `K`, `Rb`],
      missing_elements: [`Ac`, `Pa`, `Th`, `U`],
      tooltip: `Valid fits: 66/73 reference-eligible elements. No valid fit: 3 (Cs, K, Rb). Unavailable curves: 4 (Ac, Pa, Th, U).`,
    },
    {
      n_valid: 0,
      n_eligible: 2,
      failed_elements: [`K`],
      missing_elements: [`U`],
      tooltip: `Valid fits: 0/2 reference-eligible elements. No valid fit: 1 (K). Unavailable curves: 1 (U).`,
    },
    {
      n_valid: 2,
      n_eligible: 2,
      failed_elements: [],
      missing_elements: [],
      tooltip: null, // complete coverage shows the bare value
    },
  ])(
    `shows frequency fit coverage $n_valid/$n_eligible without changing numeric sorting`,
    async ({ tooltip, ...coverage }) => {
      const model = ACTIVE_MODELS[0]
      const { metrics } = model
      if (!metrics) throw new Error(`Missing test model metrics`)
      const previous = metrics.diatomics
      onTestFinished(() => {
        metrics.diatomics = previous
      })
      metrics.diatomics = {
        pbe_vib_freq_error: coverage.n_valid ? 47.7 : undefined,
        pbe_vib_freq_coverage: coverage,
      }
      mount_table({
        model_filter: (candidate: ModelData) => candidate.model_key === model.model_key,
        column_labels: [DIATOMICS_METRICS.pbe_vib_freq_error],
        filters: all_targets_filters(),
      })
      await tick()
      const cell = doc_query(`tbody td[data-col="Δω"]`)
      // the coverage tooltip leaves the cell's own value (what it sorts by) in place
      expect(cell.textContent?.trim()).toContain(coverage.n_valid ? `47.7` : `n/a`)
      if (!tooltip) {
        expect(cell.textContent?.trim()).toBe(`47.7`)
        expect(cell.querySelector(`small, [data-title]`)).toBeNull()
        return
      }
      expect(cell.textContent?.trim()).toBe(
        `${coverage.n_valid ? `47.7` : `n/a`} · ${coverage.n_valid}/${coverage.n_eligible}`,
      )
      expect(doc_query(`small`, cell).style.fontWeight).toBe(`400`)
      doc_query(`[data-title]`, cell).dispatchEvent(
        new PointerEvent(`pointerover`, { bubbles: true }),
      )
      await vi.waitFor(() => {
        expect(doc_query(`.custom-tooltip .tooltip-content`).textContent).toBe(tooltip)
      })
    },
  )

  it(`uses the fastest selected model for the selected-only slowdown`, async () => {
    const models = ACTIVE_MODELS.slice(0, 2)
    for (const [idx, model] of models.entries()) {
      const cost = {
        source: `runner`,
        hardware: `A100`,
        run_time_sec: (idx + 1) * 100,
      } as const
      patch_model(model, { metrics: { ...model.metrics, md: { cost } } })
    }
    const filters = all_targets_filters()
    mount_table({
      model_filter: (model: ModelData) => models.includes(model),
      column_labels: [MD_METRICS.md_time_multiplier],
      filters,
    })
    const ratios = () =>
      [...document.querySelectorAll(`tbody [data-title]`)].map((cell) =>
        Number(cell.textContent?.replace(`×`, ``)),
      )
    await tick()
    expect(ratios()).toEqual(expect.arrayContaining([1, 2]))
    comparison.set([models[1].model_key])
    filters.show_selected_only = true
    await tick()
    expect(ratios()).toEqual([1])
  })

  it(`names the GPU of MD wall time, t/t_min and CMDS in tooltips`, async () => {
    const model = ACTIVE_MODELS[0]
    const cost = { source: `runner`, hardware: `A100`, run_time_sec: 2e4 } as const
    const md = { cost, vdos_error: 1, adf_error: 1, pressure_score: 1, combined_score: 1 }
    patch_model(model, { metrics: { ...model.metrics, md } })
    const { md_run_time_sec, md_time_multiplier, md_combined_score } = MD_METRICS
    mount_table({
      model_filter: (candidate: ModelData) => candidate.model_key === model.model_key,
      column_labels: [md_run_time_sec, md_time_multiplier, md_combined_score],
      filters: all_targets_filters(),
    })
    await tick()
    const gpu = `on A100 (benchmark runner), not normalized across hardware`
    const titles = [...document.querySelectorAll<HTMLElement>(`tbody [data-title]`)]
    expect(titles.map((cell) => cell.dataset.title)).toEqual([
      `Timed ${gpu}`,
      `Timed ${gpu}`,
      `Speed subscore timed ${gpu}`,
    ])
  })

  it(`hides energy-only models by default via the targets filter`, async () => {
    // default filters require force prediction, hiding energy-only models
    const filters = make_table_filters()
    mount_table({ filters, col_filter: model_col_only })
    await tick()
    const rows_without_energy = row_models().length
    expect(rows_without_energy).toBe(visible_row_count())
    const n_energy_only = ACTIVE_MODELS.filter(({ targets }) => targets === `E`).length
    expect(ranking_context()).toContain(
      `· ${n_energy_only} energy-only hidden by "require forces"`,
    )
    expect(ranking_context()).not.toContain(`hidden by filters`)
    const n_inactive = MODELS.length - ACTIVE_MODELS.length
    expect(n_inactive).toBeGreaterThan(0)
    await expect(table_notes()).resolves.toContain(
      `${n_inactive} inactive (e.g. superseded) models are left out`,
    )

    // clearing the targets filter shows them
    filters.targets = {}
    await tick()
    const rows_with_energy = row_models().length

    expect(rows_with_energy).toBe(visible_row_count(filters.matches))
    expect(document.querySelector(`tbody a[href="/models/gnome"]`)).toBeNull()
    expect(rows_with_energy - rows_without_energy).toBe(n_energy_only)
    expect(ranking_context()).not.toContain(`energy-only`)
    // other constraints are counted separately from the forces requirement
    filters.openness = { D: `require` }
    await tick()
    const n_hidden = ACTIVE_MODELS.length - row_models().length
    expect(n_hidden).toBeGreaterThan(0)
    expect(ranking_context()).toContain(`· ${n_hidden} hidden by filters`)
  })

  it(`reactively filters models and displays an empty state when none match`, async () => {
    let model_filter = $state<(model: ModelData) => boolean>(() => false)
    mount_table({
      col_filter: model_col_only,
      get model_filter() {
        return model_filter
      },
    })
    const default_matches = make_table_filters().matches
    for (const matches of [
      () => false,
      () => true,
      (model: ModelData) => model.model_name.includes(`CHG`),
      () => false,
    ]) {
      model_filter = matches
      await tick()
      const expected_models = ACTIVE_MODELS.filter(
        (model) => default_matches(model) && matches(model),
      )
      expect(ranking_context()).toContain(
        `${expected_models.length} of ${ACTIVE_MODELS.filter(matches).length} eligible models`,
      )
      expect(
        row_models()
          .map(({ model_key }) => model_key)
          .toSorted(),
      ).toStrictEqual(expected_models.map(({ model_key }) => model_key).toSorted())
      expect(document.querySelectorAll(`tbody tr.empty-row`)).toHaveLength(
        expected_models.length ? 0 : 1,
      )
      if (!expected_models.length)
        expect(doc_query(`tbody`).textContent?.trim()).toBe(`No data`)
    }
  })

  it.each([
    {
      name: `pinned columns only`,
      col_filter: (col: Label) => col.pin !== undefined,
      expected_headers: [`Model`],
    },
    {
      name: `specific columns`,
      col_filter: col_keys_filter(`Model`, `F1`),
      expected_headers: [`Model`, `F1`],
    },
    {
      name: `Model always first`,
      col_filter: col_keys_filter(`F1`, `Model`, `DAF`, `CPS`),
      expected_headers: [`Model`, `CPS`, `F1`, `DAF`],
    },
  ])(`handles col_filter: $name`, ({ col_filter, expected_headers }) => {
    mount_table({ col_filter, model_filter: few_models })

    expect(header_names()).toStrictEqual(expected_headers)
    expect(header_cells()[0].classList.contains(`pinned`)).toBe(true)
    // every column can be reordered (header_cells() excludes the structural rank column)
    for (const header of header_cells())
      expect(header.getAttribute(`draggable`)).toBe(`true`)
  })

  describe(`Column Sorting`, () => {
    // Added sorts by timestamp (chronological, not alphabetical); Training Set
    // and Params sort by their numeric data-sort-value, not display text
    it.each([
      {
        col_key: `benchmark_added`,
        header: `Added`,
        sort_key: (model: ModelData) => Date.parse(model.dates.benchmark_added ?? ``),
      },
      {
        col_key: `Training Set`,
        header: `Training Set`,
        sort_key: ({ n_training_materials, n_training_structures }: ModelData) =>
          n_training_materials == null || n_training_structures == null
            ? null
            : n_training_materials,
      },
      {
        col_key: HYPERPARAMS.model_params.key,
        header: `Params`,
        sort_key: (model: ModelData) => model.model_params,
      },
    ])(
      `sorts $header numerically via data-sort-value`,
      async ({ col_key, header, sort_key }) => {
        mount_table({ col_filter: col_keys_filter(`Model`, col_key) })
        await tick()

        const sort_header = header_cells().find((cell) =>
          cell.textContent?.includes(header),
        )
        if (!sort_header) throw new Error(`${header} column not found`)

        const cell_values = () =>
          row_models()
            .map(sort_key)
            .filter((value) => value != null)

        sort_header.click()
        await tick()
        expect(ranking_context()).toContain(`Sorted by ${header}`)
        expect(ranking_context()).not.toContain(`Discovery:`)

        const values = cell_values()
        expect(values.length).toBeGreaterThan(1)
        // Known counts must be numerically sorted in either direction.
        const ascending = [...values].toSorted((val_1, val_2) => val_1 - val_2)
        expect([ascending, ascending.toReversed()]).toContainEqual(values)

        // second click toggles sort direction
        sort_header.click()
        await tick()
        expect(cell_values()).toStrictEqual(values.toReversed())
      },
    )

    it(`renders Training Set cells as dataset links`, async () => {
      // a long dataset key that the middle ellipsis splits mid-link
      const model = ACTIVE_MODELS.find(sampled_models)
      if (!model) throw new Error(`No sampled model`)
      patch_model(model, {
        training_sets: [`MPtrj`, `COSMOSDataset`],
        n_training_materials: 1000,
        n_training_structures: 2000,
      })
      mount_table({ col_filter: col_keys_filter(`Model`, `Training Set`) })
      await tick()

      const training_set_cells = [
        ...document.querySelectorAll(`td[data-col="Training Set"]`),
      ]
      expect(training_set_cells.length).toBeGreaterThan(0)
      for (const cell of training_set_cells) {
        // HTML cells get no td[data-sort-value] (HeatmapTable reads it off the inner
        // span instead), so a value there would mean raw markup leaked onto the td
        expect(cell.hasAttribute(`data-sort-value`)).toBe(false)
        // OMat24+sAlex+MPtrj collapse into a plain OAM label (datasets in the tooltip)
        const has_link = cell.querySelector(`a[href^="/data/"]`) !== null
        expect(has_link || /\bOAM\b/.test(cell.textContent ?? ``)).toBe(true)
      }
      // the clipped cell keeps its full text as tooltip and one accessible link per
      // dataset (the visual tail of a split link is aria-hidden)
      const cell = doc_query(
        `tr:has(a[href="/models/${model.model_key}"]) td[data-col="Training Set"]`,
      )
      const full_text = `1k (2k) MPtrj+COSMOSDataset`
      expect(cell.textContent?.trim()).toBe(full_text)
      expect(doc_query(`[data-title]`, cell).dataset.title).toBe(full_text)
      const accessible_links = [
        ...cell.querySelectorAll<HTMLAnchorElement>(`a:not([aria-hidden="true"])`),
      ].map((link) => [
        link.getAttribute(`href`),
        link.getAttribute(`aria-label`) ?? link.textContent,
      ])
      expect(accessible_links).toEqual(
        model.training_sets.map((key) => [training_set_link(key).href, key]),
      )
    })

    it(`sorts by Model name but not by the unsortable Links column`, async () => {
      mount_table({ col_filter: col_keys_filter(`Model`, `Links`) })
      await tick()
      const [model_header, links_header] = header_cells()
      const names = () => row_models().map(({ model_name }) => model_name)

      model_header.click()
      await tick()
      const sorted_names = names()
      expect(sorted_names).toHaveLength(visible_row_count())
      // alphabetical in either direction, the second click reverses it
      const ascending = sorted_names.toSorted((name_a, name_b) =>
        name_a.localeCompare(name_b),
      )
      expect([ascending, ascending.toReversed()]).toContainEqual(sorted_names)
      model_header.click()
      await tick()
      expect(names()).toEqual(sorted_names.toReversed())

      expect(links_header.classList.contains(`not-sortable`)).toBe(true)
      links_header.click()
      await tick()
      expect(names()).toEqual(sorted_names.toReversed())
    })
  })

  describe(`Links Column`, () => {
    it(`lists only each model's available links and its prediction files`, async () => {
      mount_table({ col_filter: col_keys_filter(`Model`, `Links`) })
      await tick()

      const buttons = [
        ...document.querySelectorAll<HTMLButtonElement>(
          `td[data-col="Links"] button[aria-label="Links and prediction files"]`,
        ),
      ]
      expect(buttons).toHaveLength(visible_row_count())
      let rows_missing_links = 0
      for (const button of buttons) {
        const model_key = button
          .closest(`tr`)
          ?.querySelector(`a[href^="/models/"]`)
          ?.getAttribute(`href`)
          ?.slice(`/models/`.length)
        const model = ACTIVE_MODELS.find((md) => md.model_key === model_key)
        if (!model) throw new Error(`no model for row ${model_key}`)
        const expected_hrefs = [
          model.paper ?? model.doi,
          model.repo,
          model.pr_url,
          model.checkpoint_url,
        ].filter(Boolean)
        if (expected_hrefs.length < 4) rows_missing_links++

        button.click()
        await tick()
        const dropdown = doc_query(`.links-dropdown`)
        const [resource_list, files_list] = dropdown.querySelectorAll(`ul, ol`)
        const resource_links = [...resource_list.querySelectorAll(`a`)]
        // no placeholders for missing resources: the menu holds exactly the available ones
        expect(resource_links.map((link) => link.getAttribute(`href`))).toEqual(
          expected_hrefs,
        )
        for (const link of [...resource_links, ...files_list.querySelectorAll(`a`)]) {
          expect(link.getAttribute(`target`)).toBe(`_blank`)
          expect(link.getAttribute(`rel`)).toBe(`noopener noreferrer`)
          expect(link.textContent).toMatch(/\S/)
        }
        for (const link of resource_links) {
          expect(link.querySelector(`svg`)?.getAttribute(`viewBox`)).toMatch(/\S/)
        }
        expect(files_list.querySelectorAll(`a`).length).toBeGreaterThan(0)
        button.click() // close before opening the next row's menu
        await tick()
      }
      // the data has models without some links, so the filtering is exercised
      expect(rows_missing_links).toBeGreaterThan(0)
    })
  })

  it(`renders the correct default columns`, () => {
    mount_table({ model_filter: few_models })

    // Text content (without sub/superscript markup) of the columns shown by default. MD
    // and diatomics each have twall and t/tmin columns, disambiguated by tooltip.
    const expected_core_columns = [
      `Model`,
      `Training Set`,
      `Targets`,
      `Added`,
      `Links`,
      `Org`,
      `Params`,
      `rcut`,
      `Δxκ`, // task pages show it only on phonons
      `Σ= 10-2`,
      `Σ= 10-5`,
      `Preserved 10-2`,
      `Preserved 10-5`,
      `Recovered 10-2`,
      `Recovered 10-5`,
      // Σ↑ and Σ↓ are visible:false (operation-count diagnostics, column menu only)
      `Acc`,
      `F1`,
      `DAF`,
      `Prec`,
      `Recall`,
      `MAE`,
      `RMSE`,
      `twall`,
      `κSRME`,
      `κSRE`,
      `κSRD`,
      `κfailed`,
      `Im(ω)`,
      `W1(ω)`,
      `RMSD AUC`,
      `ΔERMSE`,
      `FRMSE`,
      // ΔRDF is visible:false (hidden from leaderboards, redundant with ΔvDOS/ΔADF)
      `ΔADF`,
      `ΔvDOS`,
      `PMAE`,
      `PW1`,
      `Pscore`,
      `CMDS`,
      `twall`,
      `t/tmin`,
      `CDS`,
      `twall`,
      `t/tmin`,
      `Eflips`,
      `Ejump`,
      `FTV`,
      `Fflips`,
      `Fjump`,
      `F≠−∇E`,
      `ΔDe`,
      `Δrwall`,
      `Δre`,
      `Δω`,
      `EMAE, capped`,
      `FMAE, capped`,
      `τ`,
      `CPS`,
    ]

    // the structural rank column (#, from show_row_numbers) is excluded by
    // header_cells() and covered by its own test below
    // The default visible columns should stay intentionally curated: new default
    // columns must be added to expected_core_columns explicitly. Sorted comparison
    // ignores order but checks exact multiset (incl. duplicate twall and t/tmin labels).
    const by_label = (label_a = ``, label_b = ``) => label_a.localeCompare(label_b)
    expect(header_names().toSorted(by_label)).toEqual(
      expected_core_columns.toSorted(by_label),
    )

    // Every column but Model (whose name needs no description) exposes its
    // description through a hover/focus tooltip trigger.
    for (const header of header_cells()) {
      const has_trigger = header.querySelector(`button`) !== null
      expect(has_trigger, `Header ${header_name(header)} tooltip trigger`).toBe(
        header_name(header) !== `Model`,
      )
    }
  })

  it(`shows rank numbers 1..N in row order`, () => {
    mount_table({ col_filter: model_col_only })

    expect(doc_query(`thead th.row-num-col`).textContent?.trim()).toBe(`#`)
    const rank_texts = [...document.querySelectorAll(`tbody td.row-num-col`)].map(
      (cell) => cell.textContent?.trim(),
    )
    const n_rows = document.querySelectorAll(`tbody tr`).length
    expect(n_rows).toBeGreaterThan(0)
    expect(rank_texts).toEqual(
      Array.from({ length: n_rows }, (_, idx) => String(idx + 1)),
    )
  })

  describe(`Double-click selection functionality`, () => {
    const get_rows = () => document.querySelectorAll(`tbody tr`)
    const get_toggle = selected_only_toggle
    const get_toggle_label = () => get_toggle()?.closest(`label`)
    const double_click_row = (row: Element) => {
      row.dispatchEvent(new MouseEvent(`dblclick`, { bubbles: true }))
    }
    const row_key = (row: Element) =>
      doc_query<HTMLAnchorElement>(`a[href^="/models/"]`, row).pathname.replace(
        `/models/`,
        ``,
      )
    const col_filter = col_keys_filter(`Model`, `CPS`)
    // .compared rings each cell, which stays visible on opaque heatmap cells
    const highlights = () =>
      [...get_rows()].slice(0, 2).map((row) => row.classList.contains(`compared`))

    it(`toggles selection on double-click and seeds Compare from the sort order`, async () => {
      mount_table({ col_filter, model_filter: sampled_models })
      await tick()

      const initial_row = get_rows()[0]
      const [first_key, second_key] = [...get_rows()].slice(0, 2).map(row_key)
      // Initially no selection, no toggle and no count on the compare button
      expect(highlights()).toEqual([false, false])
      expect(get_toggle()).toBeNull()
      const compare_btn = doc_query<HTMLButtonElement>(`button.compare`)
      expect(compare_btn.textContent?.trim()).toBe(`Compare`)

      double_click_row(get_rows()[0])
      await tick()
      expect(highlights()).toEqual([true, false])
      expect([...comparison.keys]).toEqual([first_key])
      expect(get_toggle_label()?.textContent).toContain(`1 selected`)
      // an aria-label would override (and here contradict) the visible label text
      expect(get_toggle()?.hasAttribute(`aria-label`)).toBe(false)
      expect(compare_btn.textContent).toContain(`Compare (1)`)

      double_click_row(get_rows()[1])
      await tick()
      expect(highlights()).toEqual([true, true])
      expect([...comparison.keys]).toEqual([first_key, second_key])
      expect(get_toggle_label()?.textContent).toContain(`2 selected`)

      double_click_row(get_rows()[0])
      await tick()
      expect(highlights()).toEqual([false, true])
      expect([...comparison.keys]).toEqual([second_key])
      expect(get_toggle_label()?.textContent).toContain(`1 selected`)
      expect(get_rows()[0]).toBe(initial_row)

      double_click_row(get_rows()[1])
      await tick()
      expect(get_toggle()).toBeNull()
      expect(compare_btn.textContent?.trim()).toBe(`Compare`)

      // with nothing selected, the compare button seeds the dialog with the top 3 rows
      // in the table's current sort order (rather than opening an empty picker)
      expect(comparison.open).toBe(false)
      compare_btn.click()
      expect(comparison.open).toBe(true)
      const top_3 = () => [...get_rows()].slice(0, 3).map(row_key)
      const cps_top_3 = top_3()
      expect([...comparison.keys]).toEqual(cps_top_3)
      comparison.open = false

      // the seed follows the table's sort: alphabetical by Model gives a different top 3
      comparison.set([])
      header_cells()[0].click()
      await tick()
      compare_btn.click()
      expect(top_3()).not.toEqual(cps_top_3)
      expect([...comparison.keys]).toEqual(top_3())
      comparison.open = false

      // an existing selection is left alone
      comparison.set([cps_top_3[2]])
      compare_btn.click()
      expect([...comparison.keys]).toEqual([cps_top_3[2]])
      comparison.open = false
    })

    it(`toggles models via the row context menu`, async () => {
      mount_table({ col_filter, model_filter: sampled_models })
      await tick()
      // the toolbar with the Compare button is opted out of matterviz's hover-reveal
      expect(document.querySelector(`.table-container.leaderboard`)).not.toBeNull()

      const [row_1, row_2] = get_rows()
      // model cells hold only the link: no per-row buttons that could flash or take space
      expect(row_1.querySelector(`td[data-col="Model"] button`)).toBeNull()
      double_click_row(row_1)
      await tick()
      expect([...comparison.keys]).toEqual([row_key(row_1)])

      // right-clicking a non-link cell opens the row menu (deferred a tick past the
      // contextmenu event); links keep the browser's own menu
      const menu_items = () =>
        [...document.querySelectorAll(`menu [role="menuitem"]`)].map((item) =>
          item.textContent?.trim(),
        )
      const right_click = (element: Element) =>
        element.dispatchEvent(
          new MouseEvent(`contextmenu`, {
            bubbles: true,
            cancelable: true,
            clientX: 5,
            clientY: 5,
          }),
        )
      const flush_timers = () =>
        new Promise((resolve) => {
          setTimeout(resolve, 0)
        })
      right_click(doc_query(`td[data-col="Model"] a`, row_2))
      await flush_timers()
      await tick()
      expect(menu_items()).toEqual([])
      const last_cell = doc_query(`td:last-child`, row_2)
      const link_event = new MouseEvent(`contextmenu`, {
        bubbles: true,
        cancelable: true,
      })
      last_cell.dispatchEvent(link_event)
      expect(link_event.defaultPrevented).toBe(true)
      await flush_timers()
      await tick()
      const items = menu_items()
      expect(items[0]).toContain(`to comparison`)
      expect(items[1]).toContain(`with…`)
      expect(items[2]).toContain(`model page`)
      const menu_item = (idx: number) =>
        document.querySelectorAll<HTMLButtonElement>(`menu [role="menuitem"]`)[idx]
      menu_item(0).click()
      await tick()
      expect([...comparison.keys]).toEqual([row_key(row_1), row_key(row_2)])
      expect(document.querySelector(`menu`)).toBeNull()
      // the model-page item navigates in-app
      right_click(last_cell)
      await flush_timers()
      await tick()
      menu_item(2).click()
      expect(vi.mocked(goto)).toHaveBeenCalledWith(`/models/${row_key(row_2)}`)
    })

    it(`filters selected rows and updates toggle labels and highlighting`, async () => {
      const filters = make_table_filters()
      mount_table({ col_filter, model_filter: sampled_models, filters })
      const initial_count = get_rows().length
      expect(initial_count).toBeGreaterThan(1)

      double_click_row(get_rows()[0])
      await tick()
      const toggle = get_toggle()
      const label = get_toggle_label()
      if (!toggle) throw new Error(`Toggle not found`)
      expect(toggle.checked).toBe(false)
      expect(label?.textContent).toContain(`Show only 1 selected`)

      toggle.click()
      await tick()
      expect(toggle.checked).toBe(true)
      expect(label?.textContent).toContain(`Show all`)
      expect(get_rows()).toHaveLength(1)
      expect(get_rows()[0].classList.contains(`highlight`)).toBe(false)
      expect(filters.url_entries).toContainEqual([`selected_only`, `1`, `0`])

      filters.read(new URLSearchParams())
      await tick()
      expect(toggle.checked).toBe(false)
      expect(get_rows()).toHaveLength(initial_count)
      filters.read(new URLSearchParams(`selected_only=1`))
      await tick()
      expect(toggle.checked).toBe(true)
      expect(get_rows()).toHaveLength(1)

      toggle.click()
      await tick()
      expect(toggle.checked).toBe(false)
      expect(label?.textContent).toContain(`Show only 1 selected`)
      expect(get_rows()).toHaveLength(initial_count)
      expect(get_rows()[0].classList.contains(`highlight`)).toBe(true)
      expect(filters.url_entries).toContainEqual([`selected_only`, `0`, `0`])

      // one click deselects every model and drops the selected-only filter
      double_click_row(get_rows()[1])
      toggle.click()
      await tick()
      doc_query<HTMLButtonElement>(`button.clear-selection`).click()
      await tick()
      expect([comparison.keys.size, filters.show_selected_only]).toEqual([0, false])
      expect(get_rows()).toHaveLength(initial_count)
      expect(document.querySelector(`button.clear-selection`)).toBeNull()
    })
  })

  // full_test_set (not the default unique_prototypes) proves the prop reaches the export
  it(`exports the visible ordered cohort directly from table data`, async () => {
    const discovery_set = `full_test_set`
    const filters = make_table_filters()
    const models = ACTIVE_MODELS.filter(
      (model) =>
        filters.matches(model) && model.metrics?.discovery?.[discovery_set]?.F1 != null,
    ).slice(0, 3)
    patch_model(models[0], { hyperparams: undefined })
    const radius = ({ hyperparams }: ModelData) =>
      hyperparams?.architecture?.graph_construction_radius ?? null
    const keys = new Set(models.map(({ model_key }) => model_key))
    let exported_blob: Blob | undefined
    vi.spyOn(URL, `createObjectURL`).mockImplementation((blob) => {
      exported_blob = blob as Blob
      return `blob:table-export`
    })
    vi.spyOn(HTMLAnchorElement.prototype, `click`).mockImplementation(() => {})
    const copy = vi.spyOn(navigator.clipboard, `writeText`).mockResolvedValue()
    const copy_html = vi.spyOn(navigator.clipboard, `write`).mockResolvedValue()
    await mount_with_url(MetricsTable, `http://localhost/?sort=F1`, {
      props: {
        discovery_set,
        filters,
        model_filter: (model: ModelData) => keys.has(model.model_key),
        col_filter: col_keys_filter(`Model`, `F1`, `DAF`),
        column_order: [`Model`, `DAF`, `F1`],
        default_sort: [{ column: `DAF`, dir: `desc` }],
      },
    })
    await tick()
    const export_buttons = document.querySelectorAll<HTMLButtonElement>(
      `.control-buttons button[aria-haspopup="menu"]`,
    )
    expect(export_buttons).toHaveLength(1)
    expect(export_buttons[0].textContent?.trim()).toBe(`Export`)
    expect(
      doc_query(`.control-buttons`).lastElementChild?.contains(export_buttons[0]),
    ).toBe(true)
    expect(
      document.querySelector(
        `button[title^="Download visible results"], [aria-label="Copy link to this view"]`,
      ),
    ).toBeNull()
    const open_export_menu = async (): Promise<HTMLButtonElement[]> => {
      export_buttons[0].click()
      await tick()
      return [
        ...doc_query(`menu[aria-labelledby]`).querySelectorAll<HTMLButtonElement>(
          `[role="menuitem"]`,
        ),
      ]
    }
    const choose_export = async (label: string): Promise<void> => {
      const items = await open_export_menu()
      const item = items.find((candidate) => candidate.textContent?.trim() === label)
      if (!item) throw new Error(`Missing export option: ${label}`)
      item.click()
      await tick()
      expect(document.querySelector(`menu[aria-labelledby]`)).toBeNull()
    }
    const export_items = await open_export_menu()
    expect(export_items.map((item) => item.textContent?.trim())).toEqual([
      `CSV`,
      `JSON with provenance`,
      `Copy table`,
      `Copy table as HTML`,
    ])
    export_items[0].click() // CSV
    await tick()
    expect(exported_blob?.type).toBe(`text/csv`)
    const csv = await exported_blob?.text()
    const sorted = models.toSorted(
      (left, right) =>
        (left.metrics?.discovery?.[discovery_set]?.F1 ?? 0) -
        (right.metrics?.discovery?.[discovery_set]?.F1 ?? 0),
    )
    expect(csv?.split(`\n`)).toEqual([
      `Model,DAF,F1`,
      ...sorted.map((model) => {
        const metrics = model.metrics?.discovery?.[discovery_set]
        return `${model.model_name},${metrics?.DAF},${metrics?.F1}`
      }),
    ])
    await choose_export(`Copy table`)
    expect(copy).toHaveBeenLastCalledWith(csv?.replaceAll(`,`, `\t`))
    // copy_text confirms each write in a toast, and shows (not throws) a failed one
    const toast_text = (text: string) =>
      vi.waitFor(() =>
        expect(document.querySelector(`.copy-toast`)?.textContent).toBe(text),
      )
    await toast_text(`Copied!`)
    const log_error = vi.spyOn(console, `error`).mockImplementation(() => {})
    copy.mockRejectedValueOnce(new Error(`denied`))
    await choose_export(`Copy table`)
    await toast_text(`Copy failed`)
    expect(log_error).toHaveBeenCalledWith(expect.any(Error), expect.any(String))
    const copied_html_table = async () => {
      await choose_export(`Copy table as HTML`)
      const item = copy_html.mock.lastCall?.[0][0]
      if (!item) throw new Error(`No HTML clipboard item`)
      expect(item.types).toEqual([`text/html`, `text/plain`])
      const html = await (await item.getType(`text/html`)).text()
      const text = await (await item.getType(`text/plain`)).text()
      const table = new DOMParser().parseFromString(html, `text/html`)
      const table_rows = [...table.querySelectorAll(`tr`)].map((row) =>
        [...row.children].map((cell) => cell.textContent),
      )
      expect(table_rows.map((row) => row.join(`\t`)).join(`\n`)).toBe(text)
      expect(table.querySelector(`table`)?.style.borderCollapse).toBe(`collapse`)
      expect(table.querySelectorAll(`thead th`)).toHaveLength(table_rows[0].length)
      return table_rows
    }
    await expect(copied_html_table()).resolves.toEqual(
      csv?.split(`\n`).map((row) => row.split(`,`)),
    )
    await toast_text(`Copied!`)

    // Changing this view uses shallow URL writes: page.url intentionally stays stale.
    for (const name of [`Params`, `Training Set`, `Org`, `rcut`]) {
      await toggle_column(name)
      await tick()
    }
    await choose_export(`CSV`)
    const [csv_header, first_row, ...other_rows] =
      (await exported_blob?.text())?.split(`\n`) ?? []
    expect(csv_header).toContain(`Params`)
    // numbers without units, and blank cells rather than `n/a` where a value is missing
    const radius_idx = csv_header.split(`,`).indexOf(`r_cut`)
    expect(sorted.map(radius)).toContain(null)
    expect([first_row, ...other_rows].map((line) => line.split(`,`)[radius_idx])).toEqual(
      sorted.map((model) => `${radius(model) ?? ``}`),
    )
    // raw parameter count and organization names, not display markup
    const { model_params, org_logos } = sorted[0]
    expect(first_row).toContain(`,${model_params},`)
    for (const { name } of org_logos ?? []) expect(first_row).toContain(name)
    const shift_click = async (id: string): Promise<void> => {
      doc_query(`th[data-col-id="${id}"]`).dispatchEvent(
        new MouseEvent(`click`, { bubbles: true, shiftKey: true }),
      )
      await tick()
    }
    // Shift-click toggles sort keys: the URL's ascending F1 out, back in best-first, then Params
    await shift_click(`F1`)
    await shift_click(`F1`)
    await shift_click(`model_params`)
    expect(query_param(`sort`)).toBe(`-F1,-model_params`)
    const shared_url = location.href
    expect(page.url.href).not.toBe(shared_url)

    // Restore the shared view after clearing its custom columns and multiple sorts.
    const visible_ids = header_cells().map((header) => header.dataset.colId)
    const ordered_keys = row_models().map((model) => model.model_key)
    await navigate(``, `popstate`)
    expect(ranking_context()).toContain(`DAF (descending)`)
    expect(query_param(`sort`)).toBeNull()
    await navigate(new URL(shared_url).search, `popstate`)
    expect(header_cells().map((header) => header.dataset.colId)).toEqual(visible_ids)
    expect(row_models().map((model) => model.model_key)).toEqual(ordered_keys)
    expect(ranking_context()).toContain(`F1 (descending), then Params (descending)`)

    await choose_export(`JSON with provenance`)
    expect(exported_blob?.type).toBe(`application/json`)
    const exported_models = sorted.toSorted(
      (left, right) =>
        (right.metrics?.discovery?.[discovery_set]?.F1 ?? 0) -
          (left.metrics?.discovery?.[discovery_set]?.F1 ?? 0) ||
        (right.model_params ?? 0) - (left.model_params ?? 0),
    )
    expect(ordered_keys).toEqual(exported_models.map((model) => model.model_key))
    expect(JSON.parse((await exported_blob?.text()) ?? `null`)).toEqual({
      url: location.href,
      benchmark_revision: { ...BENCHMARK_REVISION, development: import.meta.env.DEV },
      exported_at: expect.any(String),
      discovery_set,
      cps_discovery_set: `unique_prototypes`,
      filters: { ...filters.config, selected_only: false },
      weights: score_weight_records(),
      sort: [
        { column: `F1`, dir: `desc` },
        { column: `model_params`, dir: `desc` },
      ],
      columns: visible_ids.map((id): unknown =>
        expect.objectContaining(
          id === `graph_construction_radius` ? { id, unit: `Å` } : { id },
        ),
      ),
      models: exported_models.map((model) => ({
        model_key: model.model_key,
        model_version: model.model_version,
        prediction_files: get_pred_file_urls(model),
      })),
      rows: exported_models.map((model) => ({
        Model: model.model_name,
        DAF: model.metrics?.discovery?.[discovery_set]?.DAF,
        F1: model.metrics?.discovery?.[discovery_set]?.F1,
        model_params: model.model_params,
        graph_construction_radius: radius(model),
        'Training Set': {
          datasets: model.training_sets,
          materials: model.n_training_materials,
          structures: model.n_training_structures,
        },
        Org: { logos: model.org_logos, authors: model.authors },
      })),
      references: Object.fromEntries(
        [
          `wbm_summary`,
          `wbm_initial_atoms`,
          `wbm_relaxed_atoms`,
          `wbm_symmetry`,
          `phonondb_pbe_103_structures`,
          `phonondb_pbe_103_kappa_no_nac`,
          `dynamat_v1_0_md_trajectories`,
          `diatomics_dft_reference`,
        ].map((key) => {
          const entry = data_files[key]
          if (typeof entry === `string`)
            throw new TypeError(`Invalid reference file: ${key}`)
          const { url, path, md5 } = entry
          return [key, { url, path, md5 }]
        }),
      ),
    })

    // Every format also honors selected-only filtering; with nothing selected (e.g. after
    // clearing it from a plot) the filter keeps every row instead of exporting none.
    filters.show_selected_only = true
    comparison.keys.add(exported_models[0].model_key)
    await tick()
    await choose_export(`Copy table`)
    expect(copy.mock.lastCall?.[0].split(`\n`)).toHaveLength(2)
    expect(copy.mock.lastCall?.[0]).toContain(exported_models[0].model_name)
    await expect(copied_html_table()).resolves.toHaveLength(2)
    comparison.keys.clear()
    await tick()
    await choose_export(`CSV`)
    expect((await exported_blob?.text())?.split(`\n`)).toHaveLength(
      exported_models.length + 1,
    )
    await choose_export(`JSON with provenance`)
    const exported = JSON.parse((await exported_blob?.text()) ?? `null`) as {
      filters: { selected_only: boolean }
      models: unknown[]
    }
    expect([exported.filters.selected_only, exported.models.length]).toEqual([
      true,
      exported_models.length,
    ])
  })

  describe(`Column Reordering`, () => {
    it.each([
      [`?columns=Model,F1&column_order=F1,Model`, [`F1`, `Model`]],
      [`?columns=Model,F1,F1&column_order=F1,F1,Model`, [`F1`, `Model`]],
      [
        `?columns=Model,missing&column_order=missing&sort=-missing`,
        [`Model`, `DAF`, `F1`],
      ],
      [`?columns=none`, []],
    ])(`restores and validates custom columns from %s`, async (query, expected) => {
      await mount_with_url(MetricsTable, `http://localhost/${query}`, {
        props: {
          model_filter: (model: ModelData) => model === ACTIVE_MODELS[0],
          col_filter: col_keys_filter(`Model`, `F1`, `DAF`),
          column_order: [`Model`, `DAF`, `F1`],
        },
      })
      expect(header_names()).toEqual(expected)
      expect(query_param(`sort`)).toBeNull()
      await navigate(``, `popstate`)
      expect(header_names()).toEqual([`Model`, `DAF`, `F1`])
      expect(query_param(`columns`)).toBeNull()
      expect(query_param(`column_order`)).toBeNull()
    })

    it.each([false, true])(
      `keeps labels and explicit columns consistent across mobile=%s and resizing`,
      async (initial_mobile) => {
        const resize = mock_mobile_media(initial_mobile)
        const diatomics_keys = Object.values(DIATOMICS_METRICS).map(({ key }) => key)
        mount_table({
          model_filter: (model: ModelData) => model === ACTIVE_MODELS[0],
          col_filter: col_keys_filter(`Model`, ...diatomics_keys, `model_params`),
          default_sort: [{ column: `diatomics_combined_score`, dir: `desc` }],
        })
        // The first client render must match server HTML before onMount compacts it.
        expect(header_cells().length).toBeGreaterThan(5)
        await tick()
        await resize(true)
        expect(header_names()).toEqual([`Model`, `τ`, `Eflips`, `CDS`, `Params`])
        expect(header_cells().map((header) => header.dataset.colId)).toEqual(
          query_param(`columns`)?.split(`,`),
        )
        const mobile_query = location.search
        await resize(false)
        expect(header_cells().length).toBeGreaterThan(5)
        expect(query_param(`columns`)).toBeNull()

        // The shared mobile view also restores those exact columns on desktop.
        await navigate(mobile_query, `popstate`)
        expect(header_names()).toEqual([`Model`, `τ`, `Eflips`, `CDS`, `Params`])
        await toggle_column(`Org`)
        await tick()
        const custom_headers = header_names()
        expect(custom_headers).toContain(`Org`)
        await resize(true)
        expect(header_names()).toEqual(custom_headers)
        await resize(false)
        expect(header_names()).toEqual(custom_headers)
      },
    )

    it(`initializes column_order with all columns and keeps it when visibility changes`, async () => {
      const state = $state({
        col_filter: col_keys_filter(`Model`, `F1`, `DAF`, `CPS`),
        column_order: [] as string[],
      })
      mount_table({
        get col_filter() {
          return state.col_filter
        },
        get column_order() {
          return state.column_order
        },
        set column_order(val) {
          state.column_order = val
        },
      })
      await tick()

      // ALL columns enter column_order (the visible filter is separate), and the
      // visible headers follow it
      const initial_order = [...state.column_order]
      expect(initial_order.length).toBeGreaterThan(10)
      const visible_ids = [`Model`, `CPS`, `F1`, `DAF`].toSorted(
        (id_a, id_b) => initial_order.indexOf(id_a) - initial_order.indexOf(id_b),
      )
      expect(header_names()).toStrictEqual(visible_ids)

      // hiding CPS keeps every column at its position
      state.col_filter = col_keys_filter(`Model`, `F1`, `DAF`)
      await tick()
      expect(header_names()).toStrictEqual(visible_ids.filter((id) => id !== `CPS`))
      expect(state.column_order).toStrictEqual(initial_order)
    })
  })
})
