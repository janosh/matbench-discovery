import explorer from '#figs/relaxation-examples.json.gz'
import transitions from '#figs/relaxation-transitions.json.gz'
import sensitivity from '#figs/symmetry-sensitivity.jsonl'
import struct_rmsd_cdf from '#figs/struct-rmsd-cdf.jsonl'
import sym_ops_diff from '#figs/sym-ops-diff-bar.jsonl'
import { by_benchmark_added_desc } from '#lib'
import { ACTIVE_MODELS, make_table_filters, MODELS } from '#lib/models.svelte.ts'
import { GEO_OPT_SYMMETRY_METRICS, HYPERPARAMS, spacegroup_text } from '#lib/labels.ts'
import type * as Relaxations from '#lib/relaxations.ts'
import type { ModelData } from '#lib/types.ts'
import { tick } from 'svelte'
import * as browser from 'svelte-widgets/browser'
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

// The explorer's viewers are WebGL and its data comes from Figshare ranges.
const viewer = vi.hoisted(() => ({
  Structure: vi.fn(),
  Diff: vi.fn(),
  wbm: vi.fn(),
  prediction: vi.fn(),
  rmsd: vi.fn(),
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
  leaderboard_rmsd: viewer.rmsd,
}))

const text_of = (node: Element) => node.textContent.replaceAll(/\s+/g, ` `).trim()
const count = (num: number) => num.toLocaleString(`en-US`)
const choose = async (select: HTMLSelectElement, idx: number) => {
  select.selectedIndex = idx
  select.dispatchEvent(new Event(`change`))
  await tick()
}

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
    expect(cdf_labels().length).toBeGreaterThan(0)

    const payload_keys = new Set(
      [...struct_rmsd_cdf.models, ...sym_ops_diff.models, ...sensitivity.models].map(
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

    expect(selected_text()).toContain(label_by_model_key.get(model_key) ?? label)
    expect(cdf_labels()).toStrictEqual([label])
    expect(histogram_labels()).toStrictEqual([label])
    expect(transition_labels()).toStrictEqual([label])
    const [precision, subset, measure] = document.querySelectorAll<HTMLSelectElement>(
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
      const spans = [...bars.querySelectorAll<HTMLElement>(`span`)]
      expect(
        spans.map((bar) => bar.getAttribute(`style`)?.split(`;`)[0]),
        key,
      ).toEqual([`#139783`, `#5884df`, `#dc8641`].map((color) => `background: ${color}`))
      spans.forEach((bar, idx) =>
        expect(Number(bar.style.width.replace(`%`, ``)), key).toBeCloseTo(
          (100 * cells[idx].num) / total,
          10,
        ),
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
    const [{ total }, , , , , , { key, total: n_subset }] = transitions.transitions[0]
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
    measure.value = `first`
    measure.dispatchEvent(new Event(`change`))
    await tick()
    expect(document.body.textContent).toContain(`first tested tolerance`)
    expect(query_param(`models`)).toBe(model_key)
  })

  it(`ranks models by recovered groups and plots each tolerance measure`, async () => {
    const scatter = vi.spyOn(matterviz_plot, `ScatterPlot`)
    const keys = Object.keys(transitions.models)
    const picks = sensitivity.models.slice(0, 4)
    const recovered = (model_key: string) =>
      transitions.transitions[0][0].outcomes[0].counts[keys.indexOf(model_key)]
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
      series: { x: number[]; y: number[]; label: string }[]
    }
    const plot = (scatter.mock.calls as unknown as [unknown, Plot][])
      .map(([, props]) => props)
      .find(({ x_axis }) => x_axis?.label?.startsWith(`Requested MoyoPy tolerance`))
    if (!plot) throw new Error(`No tolerance plot`)
    const [model] = ranked
    const { n, n_stable, changed, recovered: recover, preserved } = model
    const { stable_matches, first_match } = model
    const never = 1 - first_match.reduce((sum, num) => sum + num, 0) / n
    const measure = [
      ...document.querySelectorAll<HTMLSelectElement>(`.symmetry-controls select`),
    ][2]
    for (const [option_idx, [metric, values, size, detail]] of (
      [
        [`match`, recover.map((num, idx) => (num + preserved[idx]) / n), n, ``],
        [`recover`, recover.map((num, idx) => num / changed[idx]), n, ``],
        [`preserve`, preserved.map((num, idx) => num / (n - changed[idx])), n, ``],
        [`stable`, stable_matches.map((num) => num / n_stable), n_stable, ``],
        [
          `first`,
          first_match.map((num) => num / n),
          n,
          ` · ${(100 * never).toFixed(1)}% never agree`,
        ],
      ] as const
    ).entries()) {
      await choose(measure, option_idx)
      const [series] = plot.series
      expect([measure.value, series.x, series.y, series.label]).toEqual([
        metric,
        sensitivity.tolerances,
        values,
        `${model.label} · n=${count(size)}${detail}`,
      ])
    }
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

    for (const { key, label } of Object.values(GEO_OPT_SYMMETRY_METRICS))
      expect(header_html.some((html) => html.includes(label))).toBe(
        !key.startsWith(`symmetry_increase`) && !key.startsWith(`symmetry_decrease`),
      )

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
        button.textContent?.trim(),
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

describe(`Relaxation explorer`, () => {
  const { examples, id_ranges } = explorer
  const keys = Object.keys(explorer.models)
  const name = (model_key: string) =>
    MODELS.find((model) => model.model_key === model_key)?.model_name
  // Model keys by predicted space group, most common first.
  const votes = (groups: number[]) =>
    [...Map.groupBy(keys, (_, idx) => groups[idx])].toSorted(
      ([, left], [, right]) => right.length - left.length,
    )
  const cell = (shift: number) => {
    const source = `1\nLattice="3 0 0 0 3 0 0 0 3" Properties=species:S:1:pos:R:3\nSi 0 0 ${shift}\n`
    return { structure: parse_xyz(source), source }
  }
  const cells = { initial: cell(0), relaxed: cell(1), predicted: cell(2) }
  // The last model on a material where its group and both reference groups depend on
  // the tolerance and its group differs from the first model's: reading another
  // model's column or the other tolerance shows.
  const model_idx = keys.length - 1
  const model_key = keys[model_idx]
  const example = examples.find(
    ({ initial, dft, groups }) =>
      initial[0] !== initial[1] &&
      dft[0] !== dft[1] &&
      groups[1][model_idx] !== groups[0][model_idx] &&
      groups[1][model_idx] !== groups[1][0],
  )
  if (!example) throw new Error(`No example separates the models and tolerances`)
  const { material_id } = example
  const detail_url = `http://localhost/materials/geo-opt?id=${material_id}&model=${model_key}&symprec=1e-5`
  const rmsd = 0.004640068191019949
  // Import the comparison chunk up front: cold, it can outlast a viewer wait on CI.
  beforeAll(() => import(`#routes/materials/geo-opt/RelaxationComparison.svelte`), 60_000)
  const viewers = (num: number) =>
    vi.waitFor(() => expect(viewer.Structure).toHaveBeenCalledTimes(num), 5000)
  const alerts = () => [...document.querySelectorAll(`[role="alert"]`)].map(text_of)

  beforeEach(() => {
    for (const mock of Object.values(viewer)) mock.mockReset()
    // Mark each viewer with the frame it shows.
    viewer.Structure.mockImplementation((anchor: Comment, { structure }) => {
      const shown = Object.values(cells).find((entry) => entry.structure === structure)
      anchor.before(
        Object.assign(document.createElement(`output`), {
          textContent: shown?.source,
        }),
      )
    })
    viewer.wbm.mockImplementation(async (_id, kind: keyof typeof cells) => cells[kind])
    viewer.prediction.mockResolvedValue(cells.predicted)
    viewer.rmsd.mockResolvedValue(rmsd)
  })

  it.each([
    [`consensus`, `1e-2`, ``],
    [`split`, `1e-5`, `?cases=split&symprec=1e-5`],
  ] as const)(`lists %s cases at %s by vote share`, async (cases, symprec, search) => {
    await mount_with_url(ExplorerPage, `http://localhost/materials/geo-opt${search}`)
    const precision = symprec === `1e-5` ? 1 : 0
    const listed = examples.filter((row) => row.consensus === (cases === `consensus`))
    const top = ({ groups }: (typeof examples)[number]) =>
      votes(groups[precision])[0][1].length
    const ranked = listed.toSorted(
      (left, right) => (cases === `consensus` ? -1 : 1) * (top(left) - top(right)),
    )
    expect(ranked).not.toEqual(listed)
    expect(
      [...document.querySelectorAll(`tbody tr`)].map((row) => [
        row.querySelector(`a`)?.getAttribute(`href`),
        ...[...row.querySelectorAll(`td`)]
          .slice(1)
          .map((column) => text_of(column).replace(/^.* #/u, `#`)),
      ]),
    ).toEqual(
      ranked.map((row) => {
        const ballot = votes(row.groups[precision])
        const [[number, { length }], runner_up] = ballot
        return [
          `?id=${row.material_id}&cases=${cases}&symprec=${symprec}`,
          `#${row.dft[precision]}`,
          `#${number}${runner_up?.[1].length === length ? ` (tie)` : ``}`,
          `${length}/${keys.length}`,
          `${ballot.length}`,
        ]
      }),
    )
  })

  it(`filters the list by formula or ID and links any valid WBM ID`, async () => {
    await mount_with_url(ExplorerPage, `http://localhost/materials/geo-opt`)
    const listed = examples.filter((row) => row.consensus)
    const [batch, , last] = id_ranges[0]
    expect(id_ranges[1].slice(0, 2)).toEqual([batch, last + 3]) // a gap of two IDs
    // The formula query only exercises space removal if the formula has one.
    expect(listed[3].formula).toContain(` `)
    const search = doc_query<HTMLInputElement>(`input[type="search"]`)
    for (const [query, compare] of [
      [` ${listed[3].formula.toUpperCase()} `, false],
      [` ${listed[3].material_id.toUpperCase()} `, true],
      [`wbm-${batch}-${last}`, true],
      [`wbm-${batch}-${last + 1}`, false], // in the gap
      [`wbm-${batch}-0${last}`, false],
      [`wbm-${batch}-${last}0000000`, false],
      [`wbm-9-${last}`, false],
    ] as const) {
      search.value = query
      search.dispatchEvent(new Event(`input`))
      await tick()
      const wanted = query.trim().toLowerCase().replaceAll(` `, ``)
      const matches = listed.filter(
        (row) =>
          row.material_id.includes(wanted) ||
          row.formula.replaceAll(` `, ``).toLowerCase().includes(wanted),
      )
      const shown = [...document.querySelectorAll(`tbody a`)].map(text_of)
      expect(shown.toSorted(), query).toEqual(
        matches.map((row) => row.material_id).toSorted(),
      )
      expect(text_of(doc_query(`[aria-live]`))).toBe(
        `${matches.length} of ${listed.length} materials`,
      )
      expect(document.querySelector(`.controls a`)?.getAttribute(`href`), query).toBe(
        compare ? `?id=${wanted}&cases=consensus&symprec=1e-2` : undefined,
      )
    }
  })

  it.each([
    [rmsd, `0.00464`, 3],
    [null, `Unmatched · 0 credit`, 3],
    [undefined, `Missing prediction · 0 credit`, 2],
  ])(`compares the structures for leaderboard RMSD %s`, async (score, text, n_cells) => {
    viewer.rmsd.mockResolvedValue(score)
    if (score === undefined) viewer.prediction.mockResolvedValue(undefined)
    await mount_with_url(ExplorerPage, detail_url)
    await viewers(n_cells)
    const strong = doc_query(`.summary strong`)
    expect([strong.textContent, strong.title]).toEqual([text, score ? `${score}` : ``])
    // A missing prediction is named where its panel would be, not left blank.
    expect(document.querySelector(`.structures > p`)?.textContent ?? null).toBe(
      score === undefined
        ? `${name(model_key)} has no prediction for ${material_id}.`
        : null,
    )
    expect(viewer.wbm.mock.calls).toEqual([
      [material_id, `initial`],
      [material_id, `relaxed`],
    ])
    for (const load of [viewer.prediction, viewer.rmsd])
      expect(load.mock.calls).toEqual([
        [material_id, expect.objectContaining({ model_key })],
      ])
    // Each panel shows its own structure, name and scored group at this tolerance.
    const { initial, dft, groups } = example
    const panels = (
      [
        [cells.initial, `Initial`, initial[1]],
        [cells.relaxed, `DFT`, dft[1]],
        [cells.predicted, name(model_key), groups[1][model_idx]],
      ] as const
    ).slice(0, n_cells)
    expect(
      [...document.querySelectorAll(`section`)].map((panel) => [
        text_of(doc_query(`strong`, panel)),
        text_of(doc_query(`div`, panel)).split(` `).at(-1),
        doc_query(`output`, panel).textContent,
      ]),
    ).toEqual(panels.map(([{ source }, title, number]) => [title, `#${number}`, source]))
    const download = vi.spyOn(browser, `download`).mockImplementation(() => {})
    for (const button of document.querySelectorAll<HTMLButtonElement>(
      `section button[aria-label*="original"]`,
    ))
      button.click()
    expect(download.mock.calls).toEqual(
      [
        [cells.initial.source, `${material_id}-Initial.extxyz`, `text/plain`],
        [cells.relaxed.source, `${material_id}-DFT.extxyz`, `text/plain`],
        [cells.predicted.source, `${material_id}-${model_key}.jsonl`, `text/plain`],
      ].slice(0, n_cells),
    )
    expect(document.body.textContent).toContain(`MoyoPy benchmark analysis`)
    expect(text_of(doc_query(`.summary + .summary`)).includes(`Displacement RMSD`)).toBe(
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
    // Rotating one view orients the others.
    const camera = { camera_position: [1, 2, 3], camera_target: [0, 0, 0] }
    viewer.Structure.mock.calls[0][1].on_camera_move(camera)
    await tick()
    for (const [, props] of viewer.Structure.mock.calls)
      expect(props.scene_props).toEqual({ ...camera, camera_projection: `perspective` })
    // Another material must not start from this one's camera.
    await navigate(`/materials/geo-opt?id=${examples[1].material_id}`)
    await viewers(2 * n_cells)
    expect(viewer.Structure.mock.lastCall?.[1].scene_props).not.toHaveProperty(
      `camera_position`,
    )
  })

  it(`defaults to the top vote and swaps only the prediction on a model change`, async () => {
    // The strict tolerance's largest group is led by neither the first model nor
    // the leader at the loose tolerance.
    const row = examples.find(({ groups }) => {
      const [leader] = votes(groups[1])[0][1]
      return leader !== keys[0] && leader !== votes(groups[0])[0][1][0]
    })
    if (!row) throw new Error(`No example separates the two tolerances' top votes`)
    const [[, [leader]], [, [challenger]]] = votes(row.groups[1])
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
    expect([select.value, query_param(`model`)]).toEqual([leader, leader])
    expect(pressed().slice(0, 2)).toEqual([`true`, `false`])
    doc_query(`.controls + .controls button:nth-of-type(2)`).click()
    await viewers(4)
    expect([select.value, query_param(`model`)]).toEqual([challenger, challenger])
    expect(pressed().slice(0, 2)).toEqual([`false`, `true`])
    // The references stayed mounted and were not downloaded again.
    expect(viewer.wbm).toHaveBeenCalledTimes(2)
    expect(viewer.prediction.mock.calls.map(([, model]) => model.model_key)).toEqual([
      leader,
      challenger,
    ])
    expect(text_of(doc_query(`section:last-of-type strong`))).toBe(name(challenger))
  })

  it.each([
    [`prediction`, 2, `Retry`],
    [`wbm`, 1, `Retry`],
    [`rmsd`, 3, `Retry RMSD`],
  ] as const)(
    `keeps the other views when %s fails and retries it alone`,
    async (failing, n_views, retry) => {
      viewer[failing].mockRejectedValueOnce(new Error(`HTTP 503 from ${failing}`))
      await mount_with_url(ExplorerPage, detail_url)
      await viewers(n_views)
      await vi.waitFor(() =>
        expect(alerts().map((alert) => alert.replace(/ Retry$/u, ``))).toEqual([
          `HTTP 503 from ${failing}`,
        ]),
      )
      button_for(retry).click()
      await vi.waitFor(() => expect(alerts()).toEqual([]))
      await viewers(3)
      expect(doc_query(`.summary strong`).textContent).toBe(`0.00464`)
      for (const [load, calls] of [
        [viewer.wbm, 2],
        [viewer.prediction, 1],
        [viewer.rmsd, 1],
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
      reference: cells.initial.structure,
      target: cells.relaxed.structure,
    })
    expect(alerts()).toEqual([])
    expect(document.querySelector(`.structures`)).toBeNull()
    await choose(view, 1)
    await vi.waitFor(() => expect(alerts()).toEqual([`offline Retry`]))
    viewer.prediction.mockResolvedValue(cells.predicted)
    button_for(`Retry`).click()
    await vi.waitFor(() => expect(viewer.Diff).toHaveBeenCalledTimes(2))
    expect(viewer.Diff.mock.lastCall?.[1]).toMatchObject({
      reference: cells.relaxed.structure,
      target: cells.predicted.structure,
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

  it.each([
    [`1e-5`, 1e-5, 194, `#194`],
    [`1e-2`, 1e-2, undefined, `Symmetry unavailable`],
  ])(
    `analyzes a material outside the examples in the browser at %s`,
    async (symprec, tolerance, number, shown) => {
      const analyze = vi.spyOn(symmetry, `analyze_structure_symmetry`)
      if (number) analyze.mockResolvedValue({ number } as symmetry.SymmetryDataset)
      else analyze.mockRejectedValue(new Error(`no WASM`))
      const [batch, , last] = id_ranges.at(-1) ?? []
      const unlisted = `wbm-${batch}-${last}`
      expect(examples.some((row) => row.material_id === unlisted)).toBe(false)
      await mount_with_url(
        ExplorerPage,
        `http://localhost/materials/geo-opt?id=${unlisted}&model=${model_key}&symprec=${symprec}`,
      )
      await viewers(3)
      expect(text_of(doc_query(`h1`))).toBe(unlisted)
      expect(document.querySelector(`.controls + .controls`)).toBeNull()
      const select = doc_query<HTMLSelectElement>(`.controls select`)
      expect(text_of(select.selectedOptions[0])).toBe(name(model_key))
      expect(document.body.textContent).toContain(`computed in the browser with Spglib`)
      await vi.waitFor(() =>
        expect(
          [...document.querySelectorAll(`section > div:first-of-type`)].map((group) =>
            text_of(group).replace(/^.* #/u, `#`),
          ),
        ).toEqual([shown, shown, shown]),
      )
      expect(new Set(analyze.mock.calls.map(([structure]) => structure))).toEqual(
        new Set(Object.values(cells).map((entry) => entry.structure)),
      )
      for (const [, settings] of analyze.mock.calls)
        expect(settings).toEqual({ symprec: tolerance, algo: `Spglib` })
    },
  )

  it.each([
    `id=wbm-1-472&model=${model_key}`, // in a gap between the WBM ID ranges
    `id=${material_id}&model=unknown`,
  ])(`offers no comparison for %s`, async (search) => {
    await mount_with_url(ExplorerPage, `http://localhost/materials/geo-opt?${search}`)
    expect(alerts()).toEqual([`Unknown material or model. Choose another comparison.`])
    expect(viewer.wbm).not.toHaveBeenCalled()
  })
})
