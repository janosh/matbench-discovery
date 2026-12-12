import spg_sankeys from '#figs/spg-sankeys.jsonl'
import struct_rmsd_cdf from '#figs/struct-rmsd-cdf.jsonl'
import sym_ops_diff from '#figs/sym-ops-diff-bar.jsonl'
import { by_benchmark_added_desc } from '#lib'
import { ACTIVE_MODELS, make_table_filters, MODELS } from '#lib/models.svelte.ts'
import { GEO_OPT_SYMMETRY_METRICS, HYPERPARAMS } from '#lib/labels.ts'
import type { ModelData } from '#lib/types.ts'
import { tick } from 'svelte'
import GeoOptPage from '#routes/benchmarks/geo-opt/+page.svelte'
import { describe, expect, it } from 'vite-plus/test'
import {
  doc_query,
  expect_table_url_state,
  expect_task_page_layout,
  filter_summary_badge,
  heading_texts,
  mount_with_url,
  open_column_menu,
  push_model,
  query_param,
  selected_chips,
} from '../index.ts'

// Mirrors the page's geo-opt presence check and default table filters.
const geo_opt_row_count = (
  matches: (model: ModelData) => boolean = make_table_filters().matches,
) =>
  ACTIVE_MODELS.filter(
    (model) => Number.isFinite(model.metrics?.geo_opt?.rmsd_auc) && matches(model),
  ).length

const key_label_pairs = MODELS.flatMap((model) =>
  model.model_key ? [[model.model_key, model.model_name] as const] : [],
)
const label_by_model_key = new Map(key_label_pairs)

const selected_text = (): string | undefined =>
  document.querySelector(`.plot-controls .multiselect ul[aria-label="selected options"]`)
    ?.textContent

const cdf_labels = (): string[] =>
  (document.querySelector(`.rmsd-cdf`)?.getAttribute(`aria-label`) ?? ``)
    .replace(`RMSD CDF models: `, ``)
    .split(`, `)
    .filter(Boolean)

const histogram_labels = (): string[] =>
  [...document.querySelectorAll(`.sym-ops-list figcaption`)].map(
    (caption) => caption.textContent?.replace(/\s+\(σ=.*$/, ``) ?? ``,
  )

const sankey_labels = (): string[] =>
  [...document.querySelectorAll(`.spg-sankeys h3`)].map(
    (heading) => heading.textContent ?? ``,
  )

describe(`Geo Opt Task Page`, () => {
  // default selection = the 5 most recently added models among those with plot payloads
  it(`renders sections in order and preselects the newest plotted models`, async () => {
    await mount_with_url(GeoOptPage, `http://localhost/benchmarks/geo-opt`)

    expect(doc_query(`h1`).textContent).toContain(`MLFF Geometry Optimization`)
    expect(doc_query(`a[href="/benchmarks/geo-opt#test-set"]`).textContent).toBe(
      `WBM test set`,
    )
    expect(doc_query(`#test-set`).textContent).toContain(`WBM`)
    expect_task_page_layout([
      `Leaderboard`,
      `Model Comparison`,
      `Aggregate Diagnostics`,
      `Test set: WBM`,
      `Methodology`,
    ])
    expect(doc_query(`#methodology + p`).textContent).toContain(`RMSD`)
    expect(document.body.textContent).toContain(`RMSD is symprec-invariant`)
    doc_query(`.dynamic-scatter .scatter`)
    expect(cdf_labels().length).toBeGreaterThan(0)

    const payload_keys = new Set(
      [...struct_rmsd_cdf.models, ...sym_ops_diff.models, ...spg_sankeys.models].map(
        (model) => model.model_key,
      ),
    )
    // compare dates, not names: models added on the same day tie and may swap order
    const expected_dates = MODELS.filter((model) => payload_keys.has(model.model_key))
      .toSorted(by_benchmark_added_desc)
      .slice(0, 5)
      .map((model) => model.dates.benchmark_added)
    const selected_dates = selected_chips(`.plot-controls`).map((name) => {
      const model = MODELS.find((candidate) => candidate.model_name === name)
      if (!model) throw new Error(`unknown selected model ${name}`)
      return model.dates.benchmark_added
    })
    expect(selected_dates).toStrictEqual(expected_dates)
    expect(new Set(selected_dates).size).toBeGreaterThan(1)
  })

  it(`filters every aggregate plot from the models query param`, async () => {
    const shared_model = spg_sankeys.models.find(
      (model) =>
        struct_rmsd_cdf.models.some((entry) => entry.model_key === model.model_key) &&
        sym_ops_diff.models.some((entry) => entry.model_key === model.model_key),
    )
    if (!shared_model) throw new Error(`No model shared by all geo-opt payloads`)
    const { model_key, label } = shared_model
    await mount_with_url(
      GeoOptPage,
      `http://localhost/benchmarks/geo-opt?models=unknown,${model_key},${model_key}`,
    )

    expect(selected_text()).toContain(label_by_model_key.get(model_key) ?? label)
    expect(cdf_labels()).toStrictEqual([label])
    expect(histogram_labels()).toStrictEqual([label])
    expect(sankey_labels()).toStrictEqual([label])
    expect(query_param(`models`)).toBe(model_key)
  })

  it.each([``, `unknown`])(
    `keeps empty states for aggregate diagnostics with models=%s`,
    async (models) => {
      await mount_with_url(
        GeoOptPage,
        `http://localhost/benchmarks/geo-opt?models=${models}`,
      )

      expect(document.querySelectorAll(`.empty-note`)).toHaveLength(3)
      expect(document.querySelector(`.rmsd-cdf`)).toBeNull()
    },
  )

  it(`restores scatter, sort, and metrics-table filters from URL params`, async () => {
    await mount_with_url(
      GeoOptPage,
      `http://localhost/benchmarks/geo-opt?x=model_params&y=symmetry_match_1e-5&sort=-Model&train=MPtrj&openness=S,-W&heatmap=0`,
    )

    const scatter_heading = heading_texts(`h3`).find((text) => text?.includes(` vs `))
    expect(scatter_heading).toContain(`Params`)
    expect(scatter_heading).toContain(`Σ`)
    await expect_table_url_state(`Model`, `descending`)
    expect(filter_summary_badge(`Training data`)).toContain(`(1)`)
    expect(filter_summary_badge(`Openness`)).toContain(`(2)`)
  })

  it(`renders geo-opt columns, groups and units and excludes models without geo-opt metrics`, async () => {
    const model_key = `no-geo-opt-regression`
    push_model(ACTIVE_MODELS, {
      model_key,
      model_name: model_key,
      model_version: `test`,
      targets: `EFS_G`,
      training_sets: [],
      n_training_materials: 1,
      n_training_structures: 1,
      model_params: 1,
      dates: { benchmark_added: `2026-06-30` },
      metrics: {
        discovery: { full_test_set: { F1: 0.1 } },
        geo_opt: { status: `not_available`, reason: `no structures` },
      },
    } as unknown as ModelData)
    await mount_with_url(GeoOptPage, `http://localhost/benchmarks/geo-opt?models=`)

    const headers = [...document.querySelectorAll(`th`)]
    const header_texts = headers.map((header) => header.textContent?.trim())
    const header_html = headers.map((header) => header.innerHTML)

    expect(header_texts).toContain(`Model`)
    expect(header_texts).toContain(`#`) // row numbers, like every other task table

    // RMSD header omits the unit for a concise default column header
    const rmsd_header = headers.find((header) => header.innerHTML.includes(`RMSD`))
    if (!rmsd_header) throw new Error(`RMSD header not found`)
    expect(rmsd_header.innerHTML).not.toContain(`unitless`)
    expect(rmsd_header.innerHTML).not.toContain(`font-weight: 200`)
    // initial sort is RMSD AUC descending (higher is better)
    expect(rmsd_header.getAttribute(`aria-sort`)).toBe(`descending`)

    // f_max header includes unit
    const f_max_header = header_html.find((html) => html.includes(`f<sub>max</sub>`))
    expect(f_max_header).toContain(`(${HYPERPARAMS.max_force.unit})`)

    expect(header_texts).toContain(HYPERPARAMS.struct_optimizer.label)
    expect(header_texts).toContain(HYPERPARAMS.max_steps.label)
    expect(header_texts).toContain(HYPERPARAMS.cell_filter.label)
    // settings columns fade their heatmap to half the opacity of the metric columns
    for (const { label } of [HYPERPARAMS.max_steps, HYPERPARAMS.max_force]) {
      const cells = [
        ...document.querySelectorAll<HTMLElement>(`td[data-col^="${label}"]`),
      ]
      expect(cells.length).toBeGreaterThan(0)
      for (const cell of cells)
        expect(cell.style.getPropertyValue(`--table-fill-opacity`)).toBe(`50%`)
    }

    // Hidden-by-default columns absent
    expect(header_texts).not.toContain(HYPERPARAMS.n_layers.label)
    expect(
      header_html.some((html) =>
        html.includes(HYPERPARAMS.graph_construction_radius.label),
      ),
    ).toBe(false)

    for (const { label } of Object.values(GEO_OPT_SYMMETRY_METRICS))
      expect(header_html.some((html) => html.includes(label))).toBe(true)

    // Group headers for Symmetry and Hyperparams
    const group_texts = [...document.querySelectorAll(`tr.group-header th`)]
      .map((header) => header.textContent?.trim())
      .filter(Boolean)
    expect(group_texts).toContain(`Symmetry`)
    expect(group_texts).toContain(`Hyperparams`)

    expect(document.body.textContent).not.toContain(model_key)
    const rows = document.querySelectorAll(`tbody tr`)
    expect(rows).toHaveLength(geo_opt_row_count())
    const model_cells = [...document.querySelectorAll(`td[data-col="Model"]`)]
    expect(model_cells).toHaveLength(rows.length)
    expect(model_cells[0]?.querySelector(`a`)?.getAttribute(`href`)).toMatch(
      /^\/models\//,
    )
    const rmsd_values = [...document.querySelectorAll(`td[data-col*="RMSD"]`)].map(
      (cell) => cell.textContent?.trim(),
    )
    expect(rmsd_values.some((text) => text && Number.isFinite(Number(text)))).toBe(true)
  })

  it(`opens column visibility panel with checkboxes`, async () => {
    await mount_with_url(GeoOptPage, `http://localhost/benchmarks/geo-opt?models=`)

    const column_menu = await open_column_menu()
    expect(column_menu.className).toContain(`grouped`)
    expect(
      [...column_menu.querySelectorAll(`.section-header`)].map((button) =>
        button.textContent?.trim().replace(/^[▶▼]\s*/, ``),
      ),
    ).toStrictEqual([`Symmetry`, `Hyperparams`])
    expect(column_menu.querySelectorAll(`input[type="checkbox"]`).length).toBeGreaterThan(
      Object.keys(GEO_OPT_SYMMETRY_METRICS).length,
    )
  })

  it.each([`MPtrj`, `-OMat24`])(
    `filters rows with train=%s and clears them`,
    async (train) => {
      const filters = make_table_filters()
      filters.read(new URLSearchParams({ train }))
      await mount_with_url(
        GeoOptPage,
        `http://localhost/benchmarks/geo-opt?models=&train=${train}`,
      )

      const rows = document.querySelectorAll(`tbody tr[data-row-idx]`)
      expect(rows).toHaveLength(geo_opt_row_count(filters.matches))
      const [first_row] = rows
      const href = doc_query<HTMLAnchorElement>(
        `a[href^="/models/"]`,
        first_row,
      ).getAttribute(`href`)
      doc_query(`button.clear-filters`).click()
      await tick()
      expect(new URL(location.href).searchParams.has(`train`)).toBe(false)
      expect(doc_query(`a[href="${href}"]`, doc_query(`tbody`)).closest(`tr`)).toBe(
        first_row,
      )
    },
  )
})
