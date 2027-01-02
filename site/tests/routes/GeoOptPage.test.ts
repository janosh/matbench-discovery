import transitions from '#figs/relaxation-transitions.json.gz'
import sensitivity from '#figs/symmetry-sensitivity.jsonl'
import struct_rmsd_cdf from '#figs/struct-rmsd-cdf.jsonl'
import sym_ops_diff from '#figs/sym-ops-diff-bar.jsonl'
import {
  ACTIVE_MODELS,
  find_model,
  make_table_filters,
  MODELS,
} from '#lib/models.svelte.ts'
import { GEO_OPT_SYMMETRY_METRICS, HYPERPARAMS, spacegroup_text } from '#lib/labels.ts'
import type * as Relaxations from '#lib/relaxations.ts'
import type * as AssetLoader from '#lib/asset-loader.ts'
import {
  model_keys,
  split_votes,
  type SymmetryBase,
} from '#lib/parity/symmetry-parity.ts'
import type { ModelData } from '#lib/types.ts'
import { tick } from 'svelte'
import GeoOptPage from '#routes/benchmarks/geo-opt/+page.svelte'
import ExplorerPage from '#routes/materials/geo-opt/+page.svelte'
import * as matterviz_plot from 'matterviz/plot'
import * as symmetry from 'matterviz/symmetry'
import type * as MattervizStructure from 'matterviz/structure'
import type * as MattervizDiff from 'matterviz/structure-diff'
import { parse_xyz } from 'matterviz/structure/parse'
import { beforeAll, beforeEach, describe, expect, it, vi } from 'vite-plus/test'
import {
  button_for,
  doc_query,
  expect_table_url_state,
  expect_task_page_layout,
  filter_summary_badge,
  heading_texts,
  mount_with_url,
  navigate,
  open_column_menu,
  push_model,
  query_param,
  selected_chips,
} from '../index.ts'

// The explorer's viewers are WebGL and its data comes from HTTP ranges.
type ViewerProps = {
  structure: unknown
  scene_props: Record<string, unknown>
  on_camera_move: (camera: Record<string, number[]>) => void
}
const viewer = vi.hoisted(() => ({
  Structure: vi.fn<(anchor: Comment, props: ViewerProps) => void>(),
  Diff: vi.fn(),
  table: vi.fn<(url: string) => Promise<SymmetryBase>>(),
  wbm: vi.fn(),
  prediction: vi.fn<(id: string, model: ModelData) => Promise<unknown>>(),
}))
vi.mock(`matterviz/structure`, async (import_original) => ({
  ...(await import_original<typeof MattervizStructure>()),
  Structure: viewer.Structure,
}))
vi.mock(`matterviz/structure-diff`, async (import_original) => ({
  ...(await import_original<typeof MattervizDiff>()),
  StructureDiff: viewer.Diff,
}))
vi.mock(`#lib/relaxations.ts`, async (import_original) => ({
  ...(await import_original<typeof Relaxations>()),
  wbm_structure: viewer.wbm,
  model_structure: viewer.prediction,
}))
vi.mock(`#lib/asset-loader.ts`, async (import_original) => ({
  ...(await import_original<typeof AssetLoader>()),
  load_json_asset: viewer.table,
}))

const text_of = (node: Element) => node.textContent.replaceAll(/\s+/g, ` `).trim()
const count = (num: number) => num.toLocaleString(`en-US`)
const choose = async (select: HTMLSelectElement, idx: number) => {
  select.selectedIndex = idx
  select.dispatchEvent(new Event(`change`))
  await tick()
}
const type = async (input: HTMLInputElement, value: string) => {
  input.value = value
  input.dispatchEvent(new Event(`input`))
  input.dispatchEvent(new Event(`change`, { bubbles: true }))
  await tick()
}
const click = async (label: string) => {
  button_for(label).click()
  await tick()
}

// Mirrors the page's geo-opt presence check and default table filters.
const geo_opt_row_count = (
  matches: (model: ModelData) => boolean = make_table_filters().matches,
) =>
  ACTIVE_MODELS.filter(
    (model) => Number.isFinite(model.metrics?.geo_opt?.rmsd_auc) && matches(model),
  ).length

const name = (model_key: string) =>
  MODELS.find((model) => model.model_key === model_key)?.model_name

const cdf_labels = (): string[] =>
  (document.querySelector(`.rmsd-cdf`)?.getAttribute(`aria-label`) ?? ``)
    .replace(`RMSD CDF models: `, ``)
    .split(`, `)
    .filter(Boolean)

const histogram_labels = (): string[] =>
  [...document.querySelectorAll(`.sym-ops-list figcaption`)].map(
    (caption) => caption.textContent?.replace(/\s+\(σ=.*$/, ``) ?? ``,
  )

const transition_labels = (): string[] =>
  [...document.querySelectorAll(`table[aria-label="Space-group changes"] tbody th`)].map(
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
    // best RMSD AUC first
    const aucs = cdf_labels().map(
      (label) => struct_rmsd_cdf.models.find((model) => model.label === label)?.auc ?? 0,
    )
    expect(aucs.length).toBeGreaterThan(1)
    expect(aucs).toStrictEqual(aucs.toSorted((auc_1, auc_2) => auc_2 - auc_1))

    // compare dates, not names: models added on the same day tie and may swap order
    const date_by_label = new Map(
      [...struct_rmsd_cdf.models, ...sym_ops_diff.models].map(({ label, model_key }) => [
        label,
        find_model(model_key).dates.benchmark_added ?? ``,
      ]),
    )
    const newest_dates = [...date_by_label.values()]
      .toSorted((date_1, date_2) => date_2.localeCompare(date_1))
      .slice(0, 5)
    const selected_dates = selected_chips(`.plot-controls`).map((chip) =>
      date_by_label.get(chip),
    )
    expect(selected_dates).toStrictEqual(newest_dates)
    expect(new Set(selected_dates).size).toBeGreaterThan(1)
  })

  it(`filters every aggregate plot from the models query param`, async () => {
    // The last shared model: a mixed-up payload column would show another model's counts.
    const shared_model = sensitivity.models.findLast(
      (model) =>
        struct_rmsd_cdf.models.some((entry) => entry.model_key === model.model_key) &&
        sym_ops_diff.models.some((entry) => entry.model_key === model.model_key),
    )
    if (!shared_model) throw new Error(`No model shared by all geo-opt payloads`)
    const { model_key, label } = shared_model
    const model_idx = Object.keys(transitions.models).indexOf(model_key)
    expect(model_idx).toBeGreaterThan(0)
    await mount_with_url(
      GeoOptPage,
      `http://localhost/benchmarks/geo-opt?models=unknown,${model_key},${model_key}`,
    )

    expect(selected_chips(`.plot-controls`)).toStrictEqual([name(model_key)])
    expect(cdf_labels()).toStrictEqual([label])
    expect(histogram_labels()).toStrictEqual([label])
    expect(transition_labels()).toStrictEqual([label])
    const [precision, subset] = document.querySelectorAll<HTMLSelectElement>(
      `.symmetry-controls select`,
    )
    // Each outcome shows this model's own count, share and example for the subset.
    const expect_outcomes = (strict: number, subset_idx: number) => {
      const { key, total, outcomes } = transitions.transitions[strict][subset_idx]
      const cells = outcomes.map(({ counts, examples }) => ({
        id: examples[model_idx],
        num: counts[model_idx],
      }))
      const [bars, ...shares] = document.querySelectorAll(
        `table[aria-label="Space-group changes"] td`,
      )
      expect(
        [...bars.querySelectorAll<HTMLElement>(`span`)].map((bar) => [
          bar.getAttribute(`style`)?.split(`;`)[0],
          Number(bar.style.width.replace(`%`, ``)),
        ]),
        key,
      ).toEqual(
        [`#139783`, `#5884df`, `#dc8641`].map((color, idx): unknown[] => [
          `background: ${color}`,
          expect.closeTo((100 * cells[idx].num) / total, 10),
        ]),
      )
      expect(
        shares.map((share) => {
          const link = share.querySelector(`a`)
          return [text_of(share), link?.getAttribute(`href`), link?.title]
        }),
        key,
      ).toEqual(
        cells.map(({ id, num }) =>
          id
            ? [
                `${((100 * num) / total).toFixed(1)}%`,
                `/materials/geo-opt?id=${id}&model=${model_key}&symprec=${strict ? `1e-5` : `1e-2`}`,
                `${count(num)} of ${count(total)} · Inspect ${id}`,
              ]
            : [`0%`, undefined, undefined],
        ),
      )
    }
    expect_outcomes(0, 0)
    const [{ total }] = transitions.transitions[0]
    const { key, total: n_subset } = transitions.transitions[0][6]
    expect(text_of(doc_query(`.symmetry-controls + p`))).toBe(
      `DFT changed the starting space group for ${count(total)} of ${count(transitions.covered)} materials covered by all ${Object.keys(transitions.models).length} models at both tolerances. Keeping every starting group would score ${(100 * (1 - total / transitions.covered)).toFixed(1)}% overall.`,
    )
    const [initial, dft] = key.split(`-`).map(Number)
    expect(text_of(subset.options[6])).toBe(
      `${spacegroup_text(initial)} → ${spacegroup_text(dft)} · ${count(n_subset)}`,
    )
    // Hermann-Mauguin markup (P2_1/m, P-1) renders as Unicode, never raw
    expect(
      [...subset.options].map(text_of).filter((text) => /_\d|-\d/u.test(text)),
    ).toEqual([])
    await choose(subset, 6)
    expect_outcomes(0, 6)
    // Another tolerance has its own subsets, so the selection starts over.
    await choose(precision, 1)
    expect(subset.selectedIndex).toBe(0)
    expect_outcomes(1, 0)
    expect(query_param(`models`)).toBe(model_key)
  })

  it(`ranks models by recovered groups and plots agreement at each tolerance`, async () => {
    const scatter = vi.spyOn(matterviz_plot, `ScatterPlot`)
    const picks = sensitivity.models
    const recovered = (model_key: string) =>
      transitions.transitions[0][0].outcomes[0].counts[model_keys.indexOf(model_key)]
    const ranked = picks.toSorted(
      (left, right) => recovered(right.model_key) - recovered(left.model_key),
    )
    // The payload order is neither the ranking nor its reverse.
    expect(ranked).not.toEqual(picks)
    expect(ranked).not.toEqual(picks.toReversed())
    await mount_with_url(
      GeoOptPage,
      `http://localhost/benchmarks/geo-opt?models=${picks.map((model) => model.model_key).join(`,`)}`,
    )
    expect(transition_labels()).toEqual(ranked.map((model) => model.label))

    type Plot = {
      x_axis?: { label?: string }
      series: {
        x: number[]
        y: number[]
        label: string
        line_style: { color: string; dash?: string }
      }[]
    }
    const plot_of = (x_label: string) => {
      const plot = (scatter.mock.calls as unknown as [unknown, Plot][])
        .map(([, props]) => props)
        .find(({ x_axis }) => x_axis?.label?.startsWith(x_label))
      if (!plot) throw new Error(`No ${x_label} plot`)
      // each model keeps its own line style, in the color of its chip above
      for (const { label, line_style } of plot.series) {
        const model = picks.find((pick) => label.startsWith(`${pick.label} · `))
        expect([line_style.color, line_style.dash], label).toEqual([
          model?.color,
          model?.dash,
        ])
      }
      return plot
    }
    expect(plot_of(`RMSD (unitless)`).series).toHaveLength(picks.length)
    const plot = plot_of(`Requested MoyoPy tolerance`)
    expect(plot.series.map((series) => [series.x, series.y, series.label])).toEqual(
      ranked.map((model) => [
        sensitivity.tolerances,
        model.recovered.map((num, idx) => (num + model.preserved[idx]) / model.n),
        `${model.label} · n=${count(model.n)}${model.overlapping ? ` · ${model.overlapping} overlapping` : ``}`,
      ]),
    )
    // The tolerance and transition menus are the only ones left.
    expect(document.querySelectorAll(`.symmetry-controls select`)).toHaveLength(2)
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

  it(`renders geo-opt columns, groups, units and column menu and excludes models without geo-opt metrics`, async () => {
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
    const header_html = headers.map((header) => header.innerHTML)
    // `#` = row numbers, like every other task table
    expect(headers.map((header) => header.textContent?.trim())).toEqual(
      expect.arrayContaining([
        `Model`,
        `#`,
        HYPERPARAMS.struct_optimizer.label,
        HYPERPARAMS.max_steps.label,
        HYPERPARAMS.cell_filter.label,
      ]),
    )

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
    // settings columns fade their heatmap to half the opacity of the metric columns
    for (const { label } of [HYPERPARAMS.max_steps, HYPERPARAMS.max_force]) {
      const cells = [
        ...document.querySelectorAll<HTMLElement>(`td[data-col^="${label}"]`),
      ]
      expect(cells.length).toBeGreaterThan(0)
      for (const cell of cells)
        expect(cell.style.getPropertyValue(`--table-fill-opacity`)).toBe(`50%`)
    }

    // hidden-by-default columns are absent
    for (const { label } of [HYPERPARAMS.n_layers, HYPERPARAMS.graph_construction_radius])
      expect(
        header_html.some((html) => html.includes(label)),
        label,
      ).toBe(false)
    for (const { key, label } of Object.values(GEO_OPT_SYMMETRY_METRICS))
      expect(header_html.some((html) => html.includes(label))).toBe(
        !key.startsWith(`symmetry_increase`) && !key.startsWith(`symmetry_decrease`),
      )

    // Symmetry and Hyperparams group both the table headers and the column menu
    const group_texts = [...document.querySelectorAll(`tr.group-header th`)]
      .map((header) => header.textContent?.trim())
      .filter(Boolean)
    expect(group_texts).toStrictEqual([`Symmetry`, `Hyperparams`])
    const column_menu = await open_column_menu()
    expect(column_menu.className).toContain(`grouped`)
    expect(
      [...column_menu.querySelectorAll(`.section-header`)].map((button) =>
        button.textContent?.trim(),
      ),
    ).toStrictEqual([`Symmetry`, `Hyperparams`])
    expect(column_menu.querySelectorAll(`input[type="checkbox"]`).length).toBeGreaterThan(
      Object.keys(GEO_OPT_SYMMETRY_METRICS).length,
    )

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
      const href = first_row.querySelector(`a[href^="/models/"]`)?.getAttribute(`href`)
      expect(href).toMatch(/^\/models\//)
      doc_query(`button.clear-filters`).click()
      await tick()
      expect(new URL(location.href).searchParams.has(`train`)).toBe(false)
      expect(doc_query(`a[href="${href}"]`, doc_query(`tbody`)).closest(`tr`)).toBe(
        first_row,
      )
    },
  )
})

describe(`Relaxation explorer`, () => {
  // Model keys by space group, most common first, the smaller number on a tie.
  const votes = (groups: number[]) =>
    [...Map.groupBy(model_keys, (_, idx) => groups[idx])]
      .filter(([number]) => number)
      .toSorted(([low, left], [high, right]) => right.length - left.length || low - high)
  const cell = (shift: number) =>
    parse_xyz(
      `1\nLattice="3 0 0 0 3 0 0 0 3" Properties=species:S:1:pos:R:3\nSi 0 0 ${shift}\n`,
    )
  const cells = { initial: cell(0), relaxed: cell(1), predicted: cell(2) }
  const model_idx = model_keys.length - 1
  const model_key = model_keys[model_idx]
  // The first `n_first` models find `first`, the last model `last`, the others `rest`.
  const cast = (first: number, n_first: number, rest: number, last = rest) =>
    model_keys.map((_, idx) => (idx === model_idx ? last : idx < n_first ? first : rest))
  const all = model_keys.length
  const half = Math.floor(all / 2)
  const min_consensus = Math.ceil(0.9 * all)
  // Two equal halves. With an odd number of models, the last finds a third group.
  const tie = (first: number, rest: number) => cast(first, half, rest, all % 2 ? 3 : rest)
  // ID, formula, starting and DFT groups, then every model's group, each per tolerance
  type Row = [string, string, number[], number[], ...number[][]]
  const rows: Row[] = [
    // The last model's group and both reference groups depend on the tolerance and
    // its group differs from the first model's: reading another model's column or
    // the other tolerance shows.
    [`wbm-1-1`, `Ac6U2`, [221, 225], [47, 2], cast(47, all, 47, 10), cast(2, half, 1, 5)],
    // At least 90% agree on a group other than DFT's at both tolerances.
    [
      `wbm-1-2`,
      `Ac1Th3`,
      [221, 221],
      [221, 221],
      cast(225, min_consensus + 2, 221),
      cast(225, min_consensus, 221),
    ],
    [`wbm-1-3`, `Ag3Au1`, [12, 12], [12, 12], cast(225, all, 225), cast(225, all, 225)],
    // The largest group is led by another model at each tolerance, never the first.
    [`wbm-1-4`, `Ag2Ba1La1`, [1, 1], [12, 12], cast(12, 5, 13), cast(3, 10, 4)],
    // A tie goes to the smaller group number, here the one seen later.
    [`wbm-1-5`, `Ag2Ba1Na1`, [2, 2], [2, 2], tie(2, 1), tie(2, 1)],
    // Not covered: the last model has no result.
    [`wbm-1-6`, `Ag2Bi1K1`, [3, 3], [5, 5], cast(5, all, 5, 0), cast(5, all, 5, 0)],
    // No consensus against DFT: unanimous with DFT, against it at the loose tolerance
    // only, and one vote short of 90% at the loose tolerance.
    [`wbm-1-7`, `Ag2Br1Cs1`, [5, 5], [9, 9], cast(9, all, 9), cast(9, all, 9)],
    [`wbm-1-8`, `Ag2Br1K1`, [5, 5], [9, 9], cast(10, all - 1, 9), cast(9, all, 9)],
    [
      `wbm-1-9`,
      `Ag2Br1Na1`,
      [5, 5],
      [9, 9],
      cast(10, min_consensus - 1, 9),
      cast(10, min_consensus + 2, 9),
    ],
    // enough materials for a second page, some tied at the loose tolerance only
    ...Array.from({ length: 55 }, (_, idx): Row => {
      const extra = idx % 20
      const loose = extra ? cast(7, half + extra, 8) : tie(7, 8)
      const groups = [loose, cast(7, half + 2 + (idx % 19), 9)]
      return [`wbm-1-${idx + 10}`, `Li${idx + 2}O1`, [7, 7], [7, 8], ...groups]
    }),
  ]
  const examples = rows.map(([material_id, formula, initial, dft, ...groups]) => ({
    material_id,
    formula,
    initial,
    dft,
    groups,
  }))
  type Example = (typeof examples)[number]
  const covered = ({ groups }: Example) => groups.flat().every(Boolean)
  const consensus = (row: Example) =>
    covered(row) &&
    row.groups.every((groups, idx) => {
      const [[number, members]] = votes(groups)
      return number !== row.dft[idx] && members.length >= min_consensus
    })
  // The asset's rows follow its ID ranges. The last one, after a gap, has no result.
  const base: SymmetryBase = {
    id_ranges: [
      [1, 1, examples.length],
      [1, 67, 67],
    ],
    formulas: [...examples.map((row) => row.formula), `H1`],
    groups: [
      ...examples.map(({ initial, dft, groups }) =>
        String.fromCodePoint(...[initial, dft, ...groups].flat().map((num) => 48 + num)),
      ),
      `0`.repeat(4 + 2 * all),
    ],
  }
  const files = split_votes(base)
  const [example] = examples
  const { material_id } = example
  const detail_url = `http://localhost/materials/geo-opt?id=${material_id}&model=${model_key}&symprec=1e-5`
  // Import the comparison chunk up front: cold, it can outlast a viewer wait on CI.
  beforeAll(() => import(`#routes/materials/geo-opt/RelaxationComparison.svelte`), 60_000)
  const viewers = (num: number) =>
    vi.waitFor(() => expect(viewer.Structure).toHaveBeenCalledTimes(num), 5000)
  // Texts of matching elements, space groups by number alone
  const texts = (selector: string) =>
    [...document.querySelectorAll(selector)].map((node) =>
      text_of(node).replace(/^.* #/u, `#`),
    )
  const alerts = () => texts(`[role="alert"]`)

  beforeEach(() => {
    for (const mock of Object.values(viewer)) mock.mockReset()
    // Mark each viewer with the frame it shows.
    viewer.Structure.mockImplementation((anchor, { structure }) => {
      const [shown] = Object.entries(cells).find(([, entry]) => entry === structure) ?? []
      anchor.before(
        Object.assign(document.createElement(`output`), { textContent: shown }),
      )
    })
    // the whole asset or one of the small files cut from it
    viewer.table.mockImplementation((url) => {
      const [, file] = url.split(`/materials/geo-opt/`)
      const table = file ? files.get(file) : base
      return table ? Promise.resolve(table) : Promise.reject(new Error(`HTTP 404`))
    })
    viewer.wbm.mockImplementation((_id, kind: keyof typeof cells) =>
      Promise.resolve(cells[kind]),
    )
    viewer.prediction.mockResolvedValue(cells.predicted)
  })

  const ballot_shown = () => vi.waitFor(() => doc_query(`.controls + .controls`))
  const table = () => vi.waitFor(() => doc_query(`tbody`))
  const shown_ids = () => texts(`tbody a`)
  const top_votes = (precision: number) => (row: Example) =>
    votes(row.groups[precision])[0][1].length

  it.each([
    [`consensus`, `1e-2`, ``],
    [`split`, `1e-5`, `?cases=split&symprec=1e-5`],
  ] as const)(`lists %s cases at %s by vote share`, async (cases, symprec, search) => {
    await mount_with_url(ExplorerPage, `http://localhost/materials/geo-opt${search}`)
    await table()
    const precision = symprec === `1e-5` ? 1 : 0
    const listed = examples.filter(cases === `consensus` ? consensus : covered)
    const top = top_votes(precision)
    const ranked = listed.toSorted(
      (left, right) => (cases === `consensus` ? -1 : 1) * (top(left) - top(right)),
    )
    expect(ranked).not.toEqual(listed)
    expect(listed).toHaveLength(cases === `consensus` ? 2 : 63)
    expect(text_of(doc_query(`[aria-live]`))).toBe(
      `${listed.length} of ${listed.length} materials`,
    )
    expect(
      [...document.querySelectorAll(`tbody tr`)].map((row) => [
        row.querySelector(`a`)?.getAttribute(`href`),
        text_of(doc_query(`td span`, row)),
        ...[...row.querySelectorAll(`td`)]
          .slice(1)
          .map((column) => text_of(column).replace(/^.* #/u, `#`)),
      ]),
    ).toEqual(
      ranked.slice(0, 50).map((row) => {
        const ballot = votes(row.groups[precision])
        const [[number, { length }], runner_up] = ballot
        return [
          `?id=${row.material_id}&cases=${cases}&symprec=${symprec}`,
          row.formula,
          `#${row.dft[precision]}`,
          `#${number}${runner_up?.[1].length === length ? ` (tie)` : ``}`,
          `${length}/${model_keys.length}`,
          `${ballot.length}`,
        ]
      }),
    )
  })

  it(`pages through every covered material and sorts by a clicked column`, async () => {
    await mount_with_url(ExplorerPage, `http://localhost/materials/geo-opt?cases=split`)
    await table()
    const listed = examples.filter(covered).map((row) => row.material_id)
    const by_votes = examples
      .filter(covered)
      .toSorted((left, right) => top_votes(0)(left) - top_votes(0)(right))
      .map((row) => row.material_id)
    const pager = () => text_of(doc_query(`.controls:has([aria-live])`))
    const sorted = () =>
      [...document.querySelectorAll(`th`)].map((header) =>
        header.getAttribute(`aria-sort`),
      )
    const page = () => doc_query<HTMLInputElement>(`input[type="number"]`)
    expect(shown_ids()).toEqual(by_votes.slice(0, 50))
    expect(pager()).toBe(`63 of 63 materials ‹ Previous Page of 2 Next ›`)
    expect(sorted()).toEqual([null, null, null, `ascending`, null])
    expect(button_for(`‹ Previous`).disabled).toBe(true)
    await click(`Next ›`)
    expect(shown_ids()).toEqual(by_votes.slice(50))
    expect([page().value, button_for(`Next ›`).disabled]).toEqual([`2`, true])
    expect(query_param(`page`)).toBe(`2`)
    await click(`‹ Previous`)
    expect(shown_ids()).toEqual(by_votes.slice(0, 50))
    // A page past the end is the last one. Another tolerance or a search starts over.
    const tolerance = doc_query<HTMLSelectElement>(`.controls select`)
    const search = doc_query<HTMLInputElement>(`input[type="search"]`)
    for (const [typed, landed] of [
      [`9`, `2`],
      [`1.5`, `1`],
      [`2`, `2`],
      [``, `1`],
      [`-3`, `1`],
      [`9`, `2`],
    ]) {
      await type(page(), typed)
      expect([page().value, query_param(`page`) ?? `1`], typed).toEqual([landed, landed])
    }
    expect(shown_ids()).toHaveLength(13)
    await choose(tolerance, 1)
    expect(page().value).toBe(`1`)
    await type(page(), `2`)
    await type(search, `li`)
    expect([page().value, shown_ids().length]).toEqual([`1`, 50])
    await type(search, ``)
    await choose(tolerance, 0)
    // A column sorts ascending first, from the first page. Ties keep WBM order.
    await click(`Material`)
    expect(shown_ids()).toEqual(listed.slice(0, 50))
    expect(sorted()).toEqual([`ascending`, null, null, null, null])
    await click(`Material`)
    expect(shown_ids()).toEqual(listed.toReversed().slice(0, 50))
    expect([sorted()[0], query_param(`sort`)]).toEqual([`descending`, `material-desc`])
    await click(`Top vote`)
    // the tie's group 1, then the fillers' 7 in WBM order
    expect(shown_ids().slice(0, 3)).toEqual([`wbm-1-5`, `wbm-1-10`, `wbm-1-11`])
    await click(`Top vote`)
    expect(shown_ids().slice(0, 4)).toEqual([`wbm-1-2`, `wbm-1-3`, `wbm-1-1`, `wbm-1-4`])
    // The other view starts on its own ranking, and a search needs no pager.
    await click(`Consensus vs DFT`)
    expect(sorted()).toEqual([null, null, null, `descending`, null])
    expect(pager()).toBe(`2 of 2 materials`)
  })

  it(`restores the table's place from the URL and ignores invalid values`, async () => {
    const url = `http://localhost/materials/geo-opt?cases=split&symprec=1e-5`
    await mount_with_url(ExplorerPage, `${url}&q=li&sort=material-desc&page=2`)
    await table()
    const lithium = examples.filter((row) => row.formula.startsWith(`Li`))
    const ids = lithium.map((row) => row.material_id)
    expect(shown_ids()).toEqual(ids.toReversed().slice(50))
    await navigate(`${url}&q=li&sort=formula-asc&page=1.5`)
    expect(shown_ids()).toEqual(
      lithium
        .toSorted((left, right) => top_votes(1)(left) - top_votes(1)(right))
        .slice(0, 50)
        .map((row) => row.material_id),
    )
  })

  it(`lists where one model departs from a DFT group that the others find`, async () => {
    await mount_with_url(
      ExplorerPage,
      `http://localhost/materials/geo-opt?cases=outliers`,
    )
    const [model, tolerance] =
      document.querySelectorAll<HTMLSelectElement>(`.controls select`)
    await vi.waitFor(() => doc_query(`[aria-live]`))
    // The first model is the default, which the URL leaves out.
    expect([model.value, query_param(`model`), shown_ids()]).toEqual([
      model_keys[0],
      null,
      [],
    ])
    model.value = model_key
    model.dispatchEvent(new Event(`change`))
    await tick()
    expect(query_param(`model`)).toBe(model_key)
    expect(texts(`thead th`)[2]).toBe(name(model_key))
    expect(shown_ids()).toEqual([material_id])
    expect(doc_query(`tbody a`).getAttribute(`href`)).toBe(
      `?id=${material_id}&model=${model_key}&cases=outliers&symprec=1e-2`,
    )
    expect(texts(`tbody td:nth-child(3)`)).toEqual([`#10`])
    // A material's page links back to the same model's list.
    await navigate(
      `http://localhost/materials/geo-opt${doc_query(`tbody a`).getAttribute(`href`)}`,
    )
    const back = () => doc_query(`a[href^="/materials/geo-opt?"]`).getAttribute(`href`)
    expect(back()).toBe(
      `/materials/geo-opt?cases=outliers&symprec=1e-2&model=${model_key}`,
    )
    await navigate(`http://localhost${back()}`)
    expect(shown_ids()).toEqual([material_id])
    // At the stricter tolerance the others do not find DFT's group.
    await choose(tolerance, 1)
    expect(shown_ids()).toEqual([])
    // An old link to a since superseded model, which has no votes, shows the default one.
    const retired = MODELS.find(
      ({ model_key: key, metrics }) =>
        !model_keys.includes(key) && metrics?.geo_opt?.index_file?.url,
    )
    if (!retired) throw new Error(`no superseded model has structures`)
    await navigate(
      `http://localhost/materials/geo-opt?cases=outliers&model=${retired.model_key}`,
    )
    expect(doc_query<HTMLSelectElement>(`.controls select`).value).toBe(model_keys[0])
  })

  it(`downloads only the votes it shows, offers a retry and ignores late ones`, async () => {
    viewer.table.mockRejectedValueOnce(new Error(`HTTP 503`))
    await mount_with_url(ExplorerPage, `http://localhost/materials/geo-opt`)
    await vi.waitFor(() => expect(alerts()).toEqual([`No votes: HTTP 503 Retry`]))
    // the missing table's height is held, so the footer doesn't jump once it loads
    expect(doc_query(`[role="alert"]`).parentElement?.style.minHeight).toContain(`65vh`)
    await click(`Retry`)
    await table()
    expect(alerts()).toEqual([])
    await navigate(`/materials/geo-opt?id=${shown_ids()[0]}`) // has its votes already
    await ballot_shown()
    viewer.table.mockRejectedValueOnce(new Error(`HTTP 404`))
    await navigate(`/materials/geo-opt?id=wbm-2-70000`)
    await vi.waitFor(() => expect(alerts()[0]).toMatch(/^Unknown material/u))
    const late = Promise.withResolvers<SymmetryBase>()
    viewer.table.mockReturnValueOnce(late.promise)
    await navigate(`/materials/geo-opt?id=wbm-1-10`)
    await navigate(detail_url)
    await ballot_shown()
    late.resolve({ id_ranges: [], formulas: [], groups: [] })
    await tick()
    expect(text_of(doc_query(`h1`))).toBe(`${material_id} ${example.formula}`)
    // The whole asset, once there, serves every view.
    await navigate(`/materials/geo-opt?cases=split`)
    await table()
    await navigate(`/materials/geo-opt`)
    expect(shown_ids()).toHaveLength(2)
    expect(
      viewer.table.mock.calls.map(([url]) => url.split(/.*\/|-[\da-f]{16}/u)[1]),
    ).toEqual([
      `consensus`,
      `consensus`,
      `wbm-2-70`,
      `wbm-1`,
      `wbm-`,
      `symmetry-parity-wbm-v1-base`,
    ])
  })

  it(`finds materials by ID, formula or chemical system and links any WBM ID`, async () => {
    await mount_with_url(ExplorerPage, `http://localhost/materials/geo-opt?cases=split`)
    await table()
    const search = doc_query<HTMLInputElement>(`input[type="search"]`)
    for (const [query, ids, compare] of [
      [` AC1 TH3 `, [`wbm-1-2`]], // spaces and case are ignored
      [`UAc3`, [`wbm-1-1`]], // Ac6U2 in another order and multiple
      [`Th-Ac`, [`wbm-1-2`]],
      [`Ac-`, []], // still being typed
      [` WBM-1-6 `, [60, 61, 62, 63, 64].map((num) => `wbm-1-${num}`), `wbm-1-6`],
      [`wbm-1-67`, [], `wbm-1-67`], // a WBM ID without results
      [`wbm-6-1`, []], // WBM has five batches
    ] as [string, string[], string?][]) {
      await type(search, query)
      expect(shown_ids().toSorted(), query).toEqual(ids)
      expect(text_of(doc_query(`[aria-live]`))).toBe(`${ids.length} of 63 materials`)
      // no empty header row when nothing matches
      expect(document.querySelector(`table`) !== null, query).toBe(ids.length > 0)
      expect(document.querySelector(`.controls a`)?.getAttribute(`href`), query).toBe(
        compare && `?id=${compare}&cases=split&symprec=1e-2`,
      )
    }
  })

  it.each([
    [`with`, 3],
    [`without`, 2],
  ] as const)(`compares the structures %s a prediction`, async (having, n_cells) => {
    if (having === `without`) viewer.prediction.mockResolvedValue(undefined)
    await mount_with_url(ExplorerPage, detail_url)
    await viewers(n_cells)
    await ballot_shown()
    // A missing prediction is named where its panel would be, not left blank.
    expect(document.querySelector(`.structures > p`)?.textContent ?? null).toBe(
      having === `without`
        ? `${name(model_key)} has no prediction for ${material_id}.`
        : null,
    )
    expect(viewer.wbm.mock.calls).toEqual([
      [material_id, `initial`],
      [material_id, `relaxed`],
    ])
    expect(viewer.prediction.mock.calls).toEqual([
      [material_id, expect.objectContaining({ model_key })],
    ])
    // Each panel shows its own structure, name and scored group at this tolerance.
    const { initial, dft, groups } = example
    const panels = (
      [
        [`initial`, `Initial`, initial[1]],
        [`relaxed`, `DFT`, dft[1]],
        [`predicted`, name(model_key), groups[1][model_idx]],
      ] as const
    ).slice(0, n_cells)
    expect(
      [...document.querySelectorAll(`section`)].map((panel) => [
        text_of(doc_query(`strong`, panel)),
        text_of(doc_query(`div`, panel)).split(` `).at(-1),
        doc_query(`output`, panel).textContent,
      ]),
    ).toEqual(panels.map(([shown, title, number]) => [title, `#${number}`, shown]))
    expect(document.body.textContent).toContain(`MoyoPy benchmark analysis`)
    expect(text_of(doc_query(`.summary`)).includes(`Displacement RMSD 0 Å`)).toBe(
      n_cells === 3,
    )
    // The selector and the ballot name the same groups.
    const select = doc_query<HTMLSelectElement>(`.controls select`)
    expect([select.value, text_of(select.selectedOptions[0])]).toEqual([
      model_key,
      `${name(model_key)} · ${spacegroup_text(groups[1][model_idx])}`,
    ])
    const ballot = doc_query(`.controls + .controls`)
    expect(text_of(ballot)).toMatch(new RegExp(`^DFT \\S+ #${dft[1]} `, `u`))
    expect(
      [...ballot.querySelectorAll(`button`)].map((button) => [
        text_of(button).replace(/^.* #/u, `#`),
        button.getAttribute(`aria-pressed`),
        button.title,
      ]),
    ).toEqual(
      votes(groups[1]).map(([number, members]) => [
        `#${number} · ${members.length} ${members.length === 1 ? `model` : `models`}`,
        `${members.includes(model_key)}`,
        members.map(name).join(`, `),
      ]),
    )
    // Rotating one view orients the others, writing into each viewer's own settings: a new
    // object per move made every viewer rebuild its scene mid-drag.
    const settings = viewer.Structure.mock.calls.map(([, props]) => props.scene_props)
    const camera = { camera_position: [1, 2, 3], camera_target: [0, 0, 0] }
    viewer.Structure.mock.calls[0][1].on_camera_move(camera)
    await tick()
    for (const [idx, [, props]] of viewer.Structure.mock.calls.entries()) {
      expect(props.scene_props).toBe(settings[idx])
      expect(props.scene_props).toEqual({ ...camera, camera_projection: `perspective` })
    }
    // Another material must not start from this one's camera.
    await navigate(`/materials/geo-opt?id=${examples[4].material_id}`)
    await viewers(2 * n_cells)
    expect(viewer.Structure.mock.lastCall?.[1].scene_props).not.toHaveProperty(
      `camera_position`,
    )
    // Its tied vote defaults to the first model of the smaller group number.
    expect(doc_query<HTMLSelectElement>(`.controls select`).value).toBe(model_keys[half])
  })

  it(`defaults to the looser tolerance's top vote and swaps only the prediction on a model change`, async () => {
    const row = examples[3]
    const [[[, [leader]]], [[, [challenger]]]] = row.groups.map(votes)
    expect([leader, challenger]).toEqual([model_keys[5], model_keys[10]])
    await mount_with_url(
      ExplorerPage,
      `http://localhost/materials/geo-opt?id=${row.material_id}&symprec=1e-5`,
    )
    await viewers(3)
    const select = doc_query<HTMLSelectElement>(`.controls select`)
    const pressed = () =>
      [...document.querySelectorAll(`.controls + .controls button`)].map((button) =>
        button.getAttribute(`aria-pressed`),
      )
    // The default stays out of the URL and is the same at either tolerance.
    const tolerance = doc_query<HTMLSelectElement>(`.controls label + label select`)
    for (const option_idx of [1, 0, 1]) {
      await choose(tolerance, option_idx)
      expect([select.value, query_param(`model`)]).toEqual([leader, null])
    }
    expect(pressed().slice(0, 2)).toEqual([`false`, `true`])
    doc_query(`.controls + .controls button`).click()
    await viewers(4)
    expect([select.value, query_param(`model`)]).toEqual([challenger, challenger])
    expect(pressed().slice(0, 2)).toEqual([`true`, `false`])
    // The references stayed mounted and were not downloaded again.
    expect(viewer.wbm).toHaveBeenCalledTimes(2)
    expect(viewer.prediction.mock.calls.map(([, model]) => model.model_key)).toEqual([
      leader,
      challenger,
    ])
    expect(text_of(doc_query(`section:last-of-type strong`))).toBe(name(challenger))
  })

  it.each([
    [`prediction`, 2],
    [`wbm`, 1],
  ] as const)(
    `keeps the other views when %s fails and retries it alone`,
    async (failing, n_views) => {
      viewer[failing].mockRejectedValueOnce(new Error(`HTTP 503 from ${failing}`))
      await mount_with_url(ExplorerPage, detail_url)
      await viewers(n_views)
      await vi.waitFor(() =>
        expect(alerts().map((alert) => alert.replace(/ Retry$/u, ``))).toEqual([
          `HTTP 503 from ${failing}`,
        ]),
      )
      button_for(`Retry`).click()
      await vi.waitFor(() => expect(alerts()).toEqual([]))
      await viewers(3)
      expect(doc_query(`.summary strong`).textContent).toBe(`0 Å`)
      for (const [load, calls] of [
        [viewer.wbm, 2],
        [viewer.prediction, 1],
      ] as const)
        expect(load).toHaveBeenCalledTimes(load === viewer[failing] ? 2 * calls : calls)
    },
  )

  it(`overlays the references without a prediction`, async () => {
    viewer.prediction.mockRejectedValue(new Error(`offline`))
    await mount_with_url(ExplorerPage, detail_url)
    await viewers(2)
    const view = doc_query<HTMLSelectElement>(`.summary select`)
    expect([...view.options].map(text_of)).toEqual([
      `Side by side`,
      `Overlay DFT → model`,
      `Overlay Initial → model`,
      `Overlay Initial → DFT`,
    ])
    await choose(view, 3)
    await vi.waitFor(() => expect(viewer.Diff).toHaveBeenCalledTimes(1))
    expect(viewer.Diff.mock.lastCall?.[1]).toMatchObject({
      reference: cells.initial,
      target: cells.relaxed,
    })
    expect(alerts()).toEqual([])
    expect(document.querySelector(`.structures`)).toBeNull()
    await choose(view, 1)
    await vi.waitFor(() => expect(alerts()).toEqual([`offline Retry`]))
    viewer.prediction.mockResolvedValue(cells.predicted)
    button_for(`Retry`).click()
    await vi.waitFor(() => expect(viewer.Diff).toHaveBeenCalledTimes(2))
    expect(viewer.Diff.mock.lastCall?.[1]).toMatchObject({
      reference: cells.relaxed,
      target: cells.predicted,
    })
    // Another model without this material leaves nothing to overlay.
    viewer.prediction.mockResolvedValue(undefined)
    const model = doc_query<HTMLSelectElement>(`.controls select`)
    await choose(model, model.selectedIndex ? 0 : 1)
    await vi.waitFor(() =>
      expect(document.body.textContent).toContain(
        `${name(model.value)} has no prediction for ${material_id}.`,
      ),
    )
    expect(model.value).not.toBe(model_key)
    expect(viewer.Diff).toHaveBeenCalledTimes(2)
  })

  it(`shows a linked model's structures before the votes arrive`, async () => {
    const analyze = vi.spyOn(symmetry, `analyze_structure_symmetry`)
    const download = Promise.withResolvers<SymmetryBase>()
    viewer.table.mockReturnValue(download.promise)
    await mount_with_url(ExplorerPage, detail_url)
    await viewers(3)
    expect(texts(`section > div:first-of-type`)).toEqual([``, ``, ``])
    download.resolve(base)
    await ballot_shown()
    expect(texts(`section > div:first-of-type`)).toEqual([`#225`, `#2`, `#5`])
    expect(analyze).not.toHaveBeenCalled()
    expect(viewer.Structure).toHaveBeenCalledTimes(3)
  })

  it.each([
    [`a model without a result`, `1e-5`, 1e-5, 194, [`#3`, `#5`, `#194`]],
    [`a failed votes download`, `1e-2`, 1e-2, undefined, [`Symmetry unavailable`]],
  ] as const)(
    `computes the space groups missing after %s in the browser`,
    async (missing, symprec, tolerance, number, shown) => {
      const analyze = vi.spyOn(symmetry, `analyze_structure_symmetry`)
      if (number) analyze.mockResolvedValue({ number } as symmetry.SymmetryDataset)
      else analyze.mockRejectedValue(new Error(`no WASM`))
      const failed = missing === `a failed votes download`
      if (failed) viewer.table.mockRejectedValue(new Error(`HTTP 503`))
      const { material_id: skipped, formula } = examples[5]
      await mount_with_url(
        ExplorerPage,
        `http://localhost/materials/geo-opt?id=${skipped}&model=${model_key}&symprec=${symprec}`,
      )
      await viewers(3)
      await vi.waitFor(() =>
        expect(alerts()).toEqual(failed ? [`No votes: HTTP 503 Retry`] : []),
      )
      expect(text_of(doc_query(`h1`))).toBe(failed ? skipped : `${skipped} ${formula}`)
      // The ballot counts only the models with a result.
      expect(texts(`.controls + .controls button`)).toEqual(
        failed ? [] : [`#5 · ${model_keys.length - 1} models`],
      )
      const select = doc_query<HTMLSelectElement>(`.controls select`)
      expect(text_of(select.selectedOptions[0])).toBe(name(model_key))
      await vi.waitFor(() =>
        expect(document.body.textContent).toMatch(
          /computed in the browser with\s+Spglib/u,
        ),
      )
      await vi.waitFor(() =>
        expect(texts(`section > div:first-of-type`)).toEqual(
          failed ? [shown[0], shown[0], shown[0]] : shown,
        ),
      )
      expect(new Set(analyze.mock.calls.map(([structure]) => structure))).toEqual(
        new Set(failed ? Object.values(cells) : [cells.predicted]),
      )
      for (const [, settings] of analyze.mock.calls)
        expect(settings).toEqual({ symprec: tolerance, algo: `Spglib` })
    },
  )

  it.each([
    `id=wbm-1-66&model=${model_key}`, // in the gap between the WBM ID ranges
    `id=${material_id}&model=unknown`,
  ])(`offers no comparison for %s`, async (search) => {
    await mount_with_url(ExplorerPage, `http://localhost/materials/geo-opt?${search}`)
    await vi.waitFor(() =>
      expect(alerts()).toEqual([`Unknown material or model. Choose another comparison.`]),
    )
    expect(document.querySelector(`.summary`)).toBeNull()
    // An unknown model is not replaced by the first one.
    const { selectedIndex } = doc_query<HTMLSelectElement>(`.controls select`)
    expect(selectedIndex === -1).toBe(search.endsWith(`unknown`))
  })
})
