import { discovery_set_toggle_options } from '#lib/labels.ts'
import { ACTIVE_MODELS, make_table_filters } from '#lib/models.svelte.ts'
import DiscoveryPage from '#routes/benchmarks/discovery/+page.svelte'
import type { ScatterPlot } from 'matterviz/plot'
import { tick, type ComponentProps } from 'svelte'
import { beforeEach, describe, expect, it, vi } from 'vite-plus/test'
import {
  button_for,
  doc_query,
  expect_table_url_state,
  expect_task_page_layout,
  filter_summary_badge,
  get_scatter_plot_props,
  header_name,
  heading_texts,
  mount,
  mount_with_url,
  push_model,
  query_param,
  settle_imports,
  sorted_header,
} from '../index.ts'

const plot_mocks = vi.hoisted(() => ({ ScatterPlot: vi.fn() }))

vi.mock(`matterviz/plot`, async (import_original) => ({
  ...(await import_original<Record<string, unknown>>()),
  ScatterPlot: plot_mocks.ScatterPlot,
}))

const comparison_scatter_props = () =>
  get_scatter_plot_props(plot_mocks.ScatterPlot) as ComponentProps<typeof ScatterPlot>

const scatter_y_for = (model_key: string): number | undefined =>
  comparison_scatter_props().series?.find(
    ({ metadata }) => !Array.isArray(metadata) && metadata?.model_key === model_key,
  )?.y[0]

const active_toggle = (): string | undefined =>
  document.querySelector(`button[aria-checked="true"]`)?.textContent?.trim()

const toggle_labels = (): (string | undefined)[] =>
  [...document.querySelectorAll(`.button-group button`)].map((button) =>
    button.textContent?.trim(),
  )

describe(`Discovery Task Page`, () => {
  beforeEach(() => plot_mocks.ScatterPlot.mockClear())

  it(`renders page structure, discovery columns, and scatter`, async () => {
    mount(DiscoveryPage, { target: document.body })
    await settle_imports()

    expect(document.querySelector(`h1`)?.textContent).toContain(
      `Crystal Stability Prediction`,
    )
    expect(document.querySelector(`[aria-label="Discovery test set"]`)).not.toBeNull()

    const headers = [...doc_query(`section.full-bleed table`).querySelectorAll(`th`)].map(
      header_name,
    )
    for (const col of [`Model`, `F1`, `DAF`, `twall`, `Links`, `Added`]) {
      expect(headers).toContain(col)
    }
    expect(sorted_header()?.textContent).toContain(`F1`)
    expect(sorted_header()?.getAttribute(`aria-sort`)).toBe(`descending`)
    // energy-only models are fully scored here, so no default filter hides them
    expect(doc_query(`.ranking-context strong`).textContent).toMatch(
      /^(?<count>\d+) of \k<count> eligible models$/,
    )
    expect(doc_query(`.ranking-context`).textContent).not.toContain(`energy-only`)

    expect_task_page_layout([
      `Leaderboard`,
      `F1 vs twall`,
      `Cumulative Precision and Recall`,
      `Rolling MAE vs Hull Distance`,
      `Per-Element Model Error Heatmaps`,
      `More diagnostics`,
      `Test set: WBM`,
      `Methodology`,
    ])
    // every timed model is plotted, with the frontier from the fastest to the best on top
    const { series = [], x_axis, color_bar } = comparison_scatter_props()
    const timed = ACTIVE_MODELS.filter(
      ({ metrics }) => metrics?.discovery?.cost?.run_time_sec,
    )
    expect(series).toHaveLength(timed.length + 1)
    const frontier = series.find(({ label }) => label === `Pareto frontier`)
    const times = timed.map(({ metrics }) => metrics?.discovery?.cost?.run_time_sec ?? 0)
    const scores = timed.map(
      ({ metrics }) => metrics?.discovery?.unique_prototypes?.F1 ?? 0,
    )
    expect(frontier?.x[0]).toBe(Math.min(...times))
    expect([...(frontier?.y ?? [])].at(-1)).toBe(Math.max(...scores))
    expect(x_axis?.scale_type).toBe(`log`)
    expect(color_bar?.title).toContain(`VRAM`)
    expect(doc_query(`#methodology + h3`).closest(`details`)).toBeNull()
    expect(document.body.textContent).toContain(`Convex Hull Construction`)
  })

  it(`filters rows and resolves scatter values from the active discovery set`, async () => {
    const default_filters = make_table_filters({}) // as on the page
    const source_model = ACTIVE_MODELS.find((model) => {
      const discovery = model.metrics?.discovery
      return (
        discovery != null &&
        typeof discovery.unique_prototypes?.F1 === `number` &&
        typeof discovery.full_test_set?.F1 === `number` &&
        discovery.unique_prototypes?.F1 !== discovery.full_test_set?.F1 &&
        discovery.cost?.run_time_sec !== undefined &&
        default_filters.matches(model)
      )
    })
    const discovery = source_model?.metrics?.discovery
    if (!source_model || !discovery) {
      throw new Error(`No visible model with discovery metrics found`)
    }
    const model_key = source_model.model_key
    const partial_model = {
      ...source_model,
      model_key: `partial-discovery-test-model`,
      model_name: `Partial Discovery Test Model`,
      metrics: {
        ...source_model.metrics,
        discovery: { ...discovery, full_test_set: undefined },
      },
    }
    push_model(ACTIVE_MODELS, partial_model)
    mount(DiscoveryPage, { target: document.body })
    await tick()

    // exact match so a resurrected discovery set can't slip in unnoticed
    expect(toggle_labels()).toEqual([`Full Test Set`, `Unique Prototypes`])
    expect(active_toggle()).toBe(`Unique Prototypes`)
    // the pill's info icon shows the same tooltip as the option button beside it
    doc_query(`a[aria-label="About Unique Prototypes"]`).dispatchEvent(
      new PointerEvent(`pointerover`, { bubbles: true }),
    )
    const unique_tooltip = discovery_set_toggle_options.find(
      ({ value }) => value === `unique_prototypes`,
    )?.tooltip
    await vi.waitFor(() =>
      expect(doc_query(`.custom-tooltip .tooltip-content`).textContent).toBe(
        unique_tooltip,
      ),
    )
    expect(scatter_y_for(model_key)).toBe(discovery.unique_prototypes?.F1)

    const table_text = () =>
      document.querySelector(`section.full-bleed tbody`)?.textContent
    expect(table_text()).toContain(partial_model.model_name)

    button_for(`Full Test Set`).click()
    await tick()

    expect(active_toggle()).toBe(`Full Test Set`)
    expect(table_text()).not.toContain(partial_model.model_name)
    expect(scatter_y_for(model_key)).toBe(discovery.full_test_set?.F1)
  })

  it(`restores and syncs URL state`, async () => {
    const url = `http://localhost/benchmarks/discovery?set=full_test_set&targets=F,S,gradient&x=F1&y=rmsd_auc&sort=F1&train=MPtrj,-OMat24&heatmap=0`
    await mount_with_url(DiscoveryPage, url)

    expect(active_toggle()).toBe(`Full Test Set`)
    expect(filter_summary_badge(`Targets`)).toContain(`(F,S,gradient)`)
    expect(heading_texts()).toContainEqual(expect.stringContaining(`RMSD AUC vs F1`))
    expect(filter_summary_badge(`Training data`)).toContain(`(2)`)
    await expect_table_url_state(`F1`, `ascending`)

    // the default set is dropped from the URL, any other set is written back
    button_for(`Unique Prototypes`).click()
    await tick()
    expect(query_param(`set`)).toBeNull()

    button_for(`Full Test Set`).click()
    await tick()
    expect(query_param(`set`)).toBe(`full_test_set`)
  })
})
