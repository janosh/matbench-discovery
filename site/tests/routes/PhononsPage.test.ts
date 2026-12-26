import kappa_103_analysis from '#figs/kappa-103-analysis.jsonl'
import { ACTIVE_MODELS, make_table_filters } from '#lib/models.svelte.ts'
import type * as KappaParity from '#lib/parity/kappa-parity.ts'
import PhononsPage from '#routes/benchmarks/phonons/+page.svelte'
import { GET, entries } from '#routes/benchmarks/phonons/analysis/[key].json/+server.ts'
import PhononFreqParity from '#routes/benchmarks/phonons/PhononFreqParity.svelte'
import { tick } from 'svelte'
import { afterEach, describe, expect, it, vi } from 'vite-plus/test'
import {
  doc_query,
  expect_table_url_state,
  expect_task_page_layout,
  filter_summary_badge,
  header_name,
  heading_texts,
  mock_element_size,
  mount,
  mount_with_url,
  query_param,
  sorted_header,
  settle_imports,
} from '../index.ts'

const get_analysis = async (key: string) => {
  const response = await GET({ params: { key } } as Parameters<typeof GET>[0])
  return (await response.json()) as KappaParity.KappaModelAnalysis
}

const analysis_mock = vi.hoisted(() => ({ gate: Promise.resolve(0), error: `` }))
vi.mock(`#lib/parity/kappa-parity.ts`, async (import_original) => {
  const actual = await import_original<typeof KappaParity>()
  return {
    ...actual,
    load_kappa_analysis: async (key: string) => {
      if (analysis_mock.error) throw new Error(analysis_mock.error)
      await analysis_mock.gate
      return get_analysis(key)
    },
  }
})
afterEach(() => {
  analysis_mock.gate = Promise.resolve(0)
  analysis_mock.error = ``
})

const default_filters = make_table_filters()
// Mirrors the page's model_filter plus MetricsTable's default filters.
const phonon_leaderboard_models = ACTIVE_MODELS.filter(
  (model) => model.metrics?.phonons?.kappa_103 != null && default_filters.matches(model),
)
const phonon_leaderboard_count = phonon_leaderboard_models.length

const kappa_sort_select = (): HTMLSelectElement =>
  doc_query<HTMLSelectElement>(`.kappa-model-select select`)

// the model picker is a svelte-widgets MultiSelect; its selected chip lives in this ul
const kappa_selected_model = (): string | null =>
  doc_query(`.kappa-model-select ul[aria-label="selected options"]`).textContent

// Open the multiselect dropdown and return its options in listed order.
async function kappa_model_options(): Promise<HTMLElement[]> {
  doc_query<HTMLInputElement>(`.kappa-model-select input`).click()
  await tick()
  return [
    ...document.querySelectorAll<HTMLElement>(
      `.kappa-model-select ul[role="listbox"] > li`,
    ),
  ]
}

describe(`Phonons Task Page`, () => {
  it(`renders the task narrative, scatter, and diagnostics`, async () => {
    mount(PhononsPage, { target: document.body })
    await settle_imports()

    expect(doc_query(`h1`).textContent).toContain(`MLFF Phonon Modeling Metrics`)
    expect(document.body.textContent).toContain(`cancellation can hide errors`)
    expect(document.body.textContent).toMatch(/censored\s+to\s+2\s+because/)

    expect_task_page_layout([
      `Leaderboard`,
      `Model Comparison: κSRME vs κSRE`,
      `Model Inspector`,
      `ML vs DFT Lattice Thermal Conductivity`,
      `Test set: PhononDB PBE`,
      `Methodology`,
    ])
    const methodology = doc_query(`#methodology + p`)
    expect(methodology.textContent).toContain(`PhononDB PBE test set`)
    expect(methodology.closest(`details`)).toBeNull()

    const scatter = doc_query<HTMLDivElement>(`div.scatter`)
    expect(scatter.getAttribute(`style`)).toContain(`height: 800px`)

    // SRME-vs-kappa scatter and frequency parity plot side by side.
    await vi.waitFor(() =>
      expect(document.querySelector(`.diagnostics-grid`)).not.toBeNull(),
    )
    expect(doc_query(`.diagnostics-grid`).querySelectorAll(`div.scatter`)).toHaveLength(2)
  })

  it(`color bar title states the mean spectrum error`, async () => {
    mock_element_size(800, 600)
    const entry = { ...kappa_103_analysis.models[0], freq_w1_mean: 0.01912 }
    mount(PhononFreqParity, {
      target: document.body,
      props: { entry, base: kappa_103_analysis },
    })
    const title_row = await vi.waitFor(() => doc_query(`.colorbar .title-row`))
    expect(title_row.textContent.trim()).toBe(`W₁(ω) (THz), mean 0.0191`)
    // a hand-placed label here used to overlap the color bar
    expect(document.querySelector(`.metric-annotation`)).toBeNull()
  })

  it(`offers a page reload if the per-material diagnostics fail to load`, async () => {
    analysis_mock.error = `Failed to load /assets/analysis.js: HTTP 503`
    mount(PhononsPage, { target: document.body })
    await vi.waitFor(() =>
      expect(doc_query(`.diagnostics-error details`).textContent).toContain(
        analysis_mock.error,
      ),
    )
    const reload = vi.spyOn(location, `reload`).mockImplementation(() => {})
    doc_query<HTMLButtonElement>(`.diagnostics-error button`).click()
    expect(reload).toHaveBeenCalledTimes(1)
  })

  it(`shows only phonon leaderboard columns and rows with phonon metrics`, () => {
    mount(PhononsPage, { target: document.body })

    const leaderboard = doc_query(`section.full-bleed`)
    const headers = [...leaderboard.querySelectorAll(`th`)].map(header_name)
    for (const column of [
      `Model`,
      `Links`,
      `κSRME`,
      `κSRE`,
      `κSRD`,
      `κfailed`,
      `Im(ω)`,
      `W1(ω)`,
      `Δxκ`,
    ]) {
      expect(headers).toContain(column)
    }
    for (const column of [`F1`, `DAF`, `Acc`, `Prec`]) {
      expect(headers).not.toContain(column)
    }

    const kappa_col_indices = [`κSRME`, `κSRE`, `κSRD`, `κfailed`, `Im(ω)`].map(
      (header) => headers.indexOf(header),
    )
    const rows = [...leaderboard.querySelectorAll<HTMLTableRowElement>(`tbody tr`)]
    expect(rows).toHaveLength(phonon_leaderboard_count)
    for (const row of rows) {
      const cells = [...row.querySelectorAll(`td`)]
      for (const column_idx of kappa_col_indices) {
        expect(cells[column_idx].textContent?.trim()).not.toBe(`n/a`)
      }
    }
    expect(sorted_header()?.textContent).toContain(`κSRME`)
    expect(sorted_header()?.getAttribute(`aria-sort`)).toBe(`ascending`)

    // each row shows the κ finite-difference step recorded in its own model's YAML (n/a
    // when it records no kappa settings), whatever mix of 0.01 Å and 0.03 Å runs the
    // live roster contains
    const dx_idx = headers.indexOf(`Δxκ`)
    const model_by_key = new Map(
      phonon_leaderboard_models.map((model) => [model.model_key, model]),
    )
    for (const row of rows) {
      const href = doc_query(`a[href^="/models/"]`, row).getAttribute(`href`)
      const model = model_by_key.get(href?.slice(`/models/`.length) ?? ``)
      if (!model) throw new Error(`no leaderboard model for row link ${href}`)
      const dx = model.hyperparams?.evaluation?.phonons?.displacement_distance
      expect(
        row.querySelectorAll(`td`)[dx_idx].textContent?.trim(),
        model.model_key,
      ).toBe(dx === undefined ? `n/a` : `${dx} Å`)
    }
    // collapse whitespace so the assertion doesn't depend on source line wrapping
    const page_text = document.body.textContent?.replaceAll(/\s+/gu, ` `)
    expect(page_text).toContain(`Submissions must use 0.03 Å`)
  })

  it(`orders Compare models by κSRME and updates the model URL`, async () => {
    mock_element_size(800, 600)
    await mount_with_url(PhononsPage, `http://localhost/benchmarks/phonons`)

    // sort control offers alphabetical, κSRME, and date-added modes
    expect([...kappa_sort_select().options].map((option) => option.value)).toEqual([
      `kappa`,
      `name`,
      `date`,
    ])

    // default order is κSRME ascending (best phonon models first); option labels are
    // `<model_name> (<κSRME>)`, so strip the suffix to look up each model's metric
    const current_selection = kappa_selected_model() ?? ``
    const options = await kappa_model_options()
    const srme_values = options.map((option) => {
      const label = option.textContent?.trim() ?? ``
      const model_name = label.replace(/ \([^()]*\)$/, ``)
      const model = ACTIVE_MODELS.find((candidate) => candidate.model_name === model_name)
      return model?.metrics?.phonons?.kappa_103?.κ_SRME ?? Infinity
    })
    expect(srme_values.filter(Number.isFinite).length).toBeGreaterThan(1)
    expect(srme_values).toEqual(
      [...srme_values].toSorted((value_1, value_2) => value_1 - value_2),
    )

    const target_model = [`chgnet-0.3.0`, `mace-mp-0`]
      .map((model_key) => ACTIVE_MODELS.find((model) => model.model_key === model_key))
      .find((model) => model && !current_selection.includes(model.model_name))
    if (!target_model) throw new Error(`No alternate kappa model found`)
    const target_option = options.find((option) =>
      option.textContent?.includes(target_model.model_name),
    )
    if (!target_option)
      throw new Error(`No kappa option found for ${target_model.model_name}`)
    const grid_text = () => doc_query(`.diagnostics-grid`).textContent
    await vi.waitFor(() => expect(grid_text()).toContain(`phonon freq. (THz)`))
    const { promise, resolve } = Promise.withResolvers<number>()
    analysis_mock.gate = promise
    target_option.click()
    await tick()

    expect(kappa_selected_model()).toContain(target_model.model_name)
    expect(query_param(`model`)).toBe(target_model.model_key)
    // the previous model's plots are gone while the new ones load
    expect(grid_text()).not.toContain(`phonon freq. (THz)`)
    resolve(0)
    await vi.waitFor(() =>
      expect(grid_text()).toContain(`${target_model.model_name} phonon freq. (THz)`),
    )
  })

  it(`serves an analysis for every leaderboard model`, async () => {
    const keys = (await entries()).map(({ key }) => key)
    expect(new Set(keys)).toEqual(
      new Set(phonon_leaderboard_models.map(({ model_key }) => model_key)),
    )
    for (const key of keys) {
      const { model } = await get_analysis(key)
      expect(model.model_key).toBe(key)
    }
  })

  it.each([`name`, `constructor`])(
    `restores URL state with model_sort=%s`,
    async (mode) => {
      const url = `http://localhost/benchmarks/phonons?model=mace-mp-0&model_sort=${mode}&x=F1&y=κ_SRE&sort=κ_SRE&openness=W&heatmap=0`
      await mount_with_url(PhononsPage, url)

      expect(kappa_sort_select().value).toBe(mode === `name` ? `name` : `kappa`)
      const mace_name = ACTIVE_MODELS.find(
        (model) => model.model_key === `mace-mp-0`,
      )?.model_name
      if (!mace_name) throw new Error(`mace-mp-0 not found in ACTIVE_MODELS`)
      expect(kappa_selected_model()).toContain(mace_name)
      expect(heading_texts()).toContain(`Model Comparison: κSRE vs F1`)

      await expect_table_url_state(`κSRE`, `ascending`)
      expect(filter_summary_badge(`Openness`)).toContain(`(1)`)
    },
  )
})
