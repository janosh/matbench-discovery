import {
  build_energy_parity_series,
  energy_parity_manifest,
  energy_parity_asset_url,
  energy_parity_stats,
  get_energy_parity_point,
  has_energy_parity_model,
  load_energy_parity_base,
  load_energy_parity_model,
  load_wbm_structure,
  model_asset,
  structure_bundle_for_shard,
  structure_shard_idx,
  structure_popup_placement,
} from '#lib/parity/energy-parity.ts'
import type { EnergyParityBase, EnergyParityModel } from '#lib/parity/energy-parity.ts'
import * as energy_parity from '#lib/parity/energy-parity.ts'
import EnergyParityPlot from '#lib/plot/EnergyParityPlot.svelte'
import { MODELS } from '#lib/models.svelte.ts'
import * as matterviz_plot from 'matterviz/plot'
import { beforeEach, describe, expect, it, vi } from 'vite-plus/test'
import {
  doc_query,
  get_scatter_plot_props,
  gzipped_json_response,
  mount,
  stub_json_routes,
} from '../index.ts'

const popup_mock = vi.hoisted(() => vi.fn())
vi.mock(`matterviz/convex-hull`, () => ({ StructurePopup: popup_mock }))

const base: EnergyParityBase = {
  material_ids: [`wbm-1-1`, `wbm-1-2`, `wbm-1-3`],
  formulas: [`Ac6 U2`, `Ac1 Th3`, `Ac1 U3`],
  n_sites: [8, 4, 4],
  e_form_true: [0.5, 0.1, 0.7],
  each_true: [0.6, 0.2, 0.8],
  structure_shard_size: 2,
}

const model: EnergyParityModel = {
  model_key: `test-model`,
  e_form_pred: [0.4, null, 0.9],
}

const first_model_key = Object.keys(energy_parity_manifest.model_assets)[0]
if (!first_model_key) throw new Error(`energy parity manifest has no model assets`)

const first_structure_bundle = energy_parity_manifest.structure_bundles[0]
if (!first_structure_bundle) {
  throw new Error(`energy parity manifest has no structure bundles`)
}

it.each([
  [true, `&model=${first_model_key}`, `Compare relaxed structures →`],
  [false, ``, `Compare other models’ relaxations →`],
])(
  `renders parity statistics and links the selected material's relaxations (published: %s)`,
  async (published, model_param, link_text) => {
    // Render the popup's children, which hold the link to the relaxation explorer.
    popup_mock
      .mockReset()
      .mockImplementation((anchor: Node, props: { children: (anchor: Node) => void }) =>
        props.children(anchor),
      )
    const plotted = MODELS.find(
      (entry) => Boolean(entry.metrics?.geo_opt?.index_file?.url) === published,
    )
    if (!plotted) throw new Error(`No model with published=${published} relaxations`)
    const scatter = vi.spyOn(matterviz_plot, `BinnedScatterPlot`)
    const build_series = vi.spyOn(energy_parity, `build_energy_parity_series`)
    const structure = { sites: [] }
    const load_structure = vi
      .spyOn(energy_parity, `load_wbm_structure`)
      .mockRejectedValueOnce(new Error(`HTTP 503: structure asset`))
      .mockResolvedValue(structure)
    vi.spyOn(HTMLElement.prototype, `clientWidth`, `get`).mockReturnValue(800)
    vi.spyOn(HTMLElement.prototype, `clientHeight`, `get`).mockReturnValue(520)
    vi.spyOn(energy_parity, `load_energy_parity_base`).mockResolvedValue(base)
    vi.spyOn(energy_parity, `load_energy_parity_model`)
      .mockRejectedValueOnce(new Error(`HTTP 503: parity asset`))
      .mockResolvedValue({ ...model, model_key: first_model_key })
    mount(EnergyParityPlot, {
      target: document.body,
      props: { model: { ...plotted, model_key: first_model_key }, energy_kind: `e-form` },
    })
    await vi.waitFor(() =>
      expect(doc_query(`[role="alert"]`).textContent).toContain(`Could not load`),
    )
    expect(doc_query(`details`).textContent).toContain(`HTTP 503: parity asset`)
    doc_query<HTMLButtonElement>(`.plot-state button`).click()
    const badge = await vi.waitFor(() => doc_query(`.plot-annotation .metric-annotation`))
    expect(document.querySelector(`[role="alert"]`)).toBeNull()
    expect(badge.textContent).toContain(`MAE = 150`)
    expect(badge.textContent).toContain(`R2`)
    expect(badge.parentElement?.dataset.decorationLocation).toBeDefined()
    // Loaded arrays are immutable snapshots, not hundreds of thousands of reactive proxies.
    expect(build_series.mock.calls.at(-1)?.[0]).toBe(base)
    const props = get_scatter_plot_props(scatter) as {
      on_point_click: (event: { point: { point_id: number } }) => void
    }
    props.on_point_click({ point: { point_id: 0 } })
    await vi.waitFor(() =>
      expect(doc_query(`.structure-status[role="alert"] details`).textContent).toContain(
        `HTTP 503: structure asset`,
      ),
    )
    doc_query<HTMLButtonElement>(`.structure-status button`).click()
    await vi.waitFor(() => expect(popup_mock).toHaveBeenCalled())
    expect(load_structure).toHaveBeenCalledTimes(2)
    expect(popup_mock.mock.lastCall?.[1]).toMatchObject({ structure })
    expect(document.querySelector(`.structure-status`)).toBeNull()
    const link = doc_query(`a[href^="/materials/geo-opt"]`)
    expect([link.getAttribute(`href`), link.textContent.trim()]).toStrictEqual([
      `/materials/geo-opt?id=wbm-1-1${model_param}`,
      link_text,
    ])
  },
)

function manifest_sized_base(
  overrides: Partial<EnergyParityBase> = {},
): EnergyParityBase {
  const row_count = energy_parity_manifest.row_count
  return {
    material_ids: Array<string>(row_count).fill(`wbm-1-test`),
    formulas: Array<string>(row_count).fill(`Te2`),
    n_sites: Array<number | null>(row_count).fill(2),
    e_form_true: Array<number | null>(row_count).fill(0),
    each_true: Array<number | null>(row_count).fill(0),
    structure_shard_size: energy_parity_manifest.structure_shard_size,
    ...overrides,
  }
}

const manifest_sized_model = (
  model_key = first_model_key,
  overrides: Partial<EnergyParityModel> = {},
): EnergyParityModel => ({
  model_key,
  e_form_pred: Array<number | null>(energy_parity_manifest.row_count).fill(0),
  ...overrides,
})

describe(`energy parity data helpers`, () => {
  it(`only reports models present in the manifest`, () => {
    // superseded models keep detail pages but drop out of the manifest
    expect(has_energy_parity_model(`alchembert`)).toBe(true)
    expect(has_energy_parity_model(`dpa-3.1-3m-ft`)).toBe(false)
  })

  it(`builds typed scatter arrays and preserves source row ids`, () => {
    const series = build_energy_parity_series(base, model, `e-form`)

    expect([...series.x]).toStrictEqual([0.5, expect.closeTo(0.7)])
    expect([...series.y]).toStrictEqual([expect.closeTo(0.4), expect.closeTo(0.9)])
    expect([...series.point_ids]).toStrictEqual([0, 2])
    expect([...series.size_values]).toStrictEqual([8, 4])
  })

  it(`converts formation-energy predictions to convex-hull-distance predictions`, () => {
    const point = get_energy_parity_point(base, model, 2, `each`)

    expect(point).toMatchObject({
      row_idx: 2,
      material_id: `wbm-1-3`,
      formula: `Ac1 U3`,
      n_sites: 4,
      x: 0.8,
    })
    expect(point?.y).toBeCloseTo(1.0)
    expect(point?.error).toBeCloseTo(0.2)
    const tie = get_energy_parity_point(
      { ...base, each_true: [-0.001355], e_form_true: [-0.527055] },
      { ...model, e_form_pred: [-0.5257] },
      0,
      `each`,
    )
    expect(tie?.y).toBe(0)
  })

  describe(`manifest loaders`, () => {
    // validators read row_count at call time, so a tiny manifest keeps fixtures small
    const row_count = 4
    beforeEach(() => {
      const real_row_count = energy_parity_manifest.row_count
      energy_parity_manifest.row_count = row_count
      return () => {
        energy_parity_manifest.row_count = real_row_count
      }
    })

    it(`loads base and per-model assets through the manifest`, async () => {
      const valid_base = manifest_sized_base()
      const valid_model = manifest_sized_model()
      const fetch_mock = stub_json_routes({
        [energy_parity_asset_url(energy_parity_manifest.base.asset)]: valid_base,
        [energy_parity_asset_url(model_asset(first_model_key))]: { model: valid_model },
      })
      await expect(load_energy_parity_base()).resolves.toStrictEqual(valid_base)
      await expect(load_energy_parity_model(first_model_key)).resolves.toStrictEqual(
        valid_model,
      )
      expect(fetch_mock).toHaveBeenCalledTimes(2)
    })

    it.each([
      {
        case: `wrong row count`,
        kind: `base`,
        response: () => gzipped_json_response(manifest_sized_base({ formulas: [] })),
        load: () => load_energy_parity_base(),
        error: `Invalid energy parity formulas: expected ${row_count} rows, got 0`,
      },
      {
        // old-schema release asset that predates the n_sites column
        case: `stale schema missing a field`,
        kind: `base`,
        response: () => {
          const { n_sites: _omit, ...stale_base } = manifest_sized_base()
          return gzipped_json_response(stale_base)
        },
        load: () => load_energy_parity_base(),
        error: `Invalid energy parity n_sites: expected ${row_count} rows, got missing field`,
      },
      {
        case: `wrong row count`,
        kind: `model`,
        response: () =>
          gzipped_json_response({
            model: manifest_sized_model(first_model_key, { e_form_pred: [0] }),
          }),
        load: () => load_energy_parity_model(first_model_key),
        error:
          `Invalid energy parity ${first_model_key}.e_form_pred: ` +
          `expected ${row_count} rows, got 1`,
      },
    ])(
      `retries rejected $kind assets ($case)`,
      async ({ kind, response, load, error }) => {
        const valid = kind === `base` ? manifest_sized_base() : manifest_sized_model()
        const fetch_mock = vi
          .fn(() => gzipped_json_response(kind === `base` ? valid : { model: valid }))
          .mockImplementationOnce(response)
        vi.stubGlobal(`fetch`, fetch_mock)
        await expect(load()).rejects.toThrow(error)
        await expect(load()).resolves.toStrictEqual(valid)
        // the third load hits the cache of the validated retry
        await expect(load()).resolves.toStrictEqual(valid)
        expect(fetch_mock).toHaveBeenCalledTimes(2)
      },
    )
  })

  it(`maps row indices to bundled structure shard assets`, () => {
    expect(structure_shard_idx(base, 0)).toBe(0)
    expect(structure_shard_idx(base, 1)).toBe(0) // mid-shard row (distinguishes floor from ceil)
    expect(structure_shard_idx(base, 2)).toBe(1)
    expect(structure_bundle_for_shard(1)).toBe(first_structure_bundle)
    const n_shards = Math.ceil(
      energy_parity_manifest.row_count / energy_parity_manifest.structure_shard_size,
    )
    expect(() => structure_bundle_for_shard(n_shards)).toThrow(
      `No structure bundle for shard ${n_shards}`,
    )
  })

  it(`loads structures from the shard nested inside a bundle`, async () => {
    const structure = { sites: [], lattice: [] }
    const material_id = base.material_ids[2] ?? ``
    const fetch_mock = stub_json_routes({
      [energy_parity_asset_url(first_structure_bundle.asset)]: {
        shards: { 1: { [material_id]: structure } },
      },
    })
    await expect(load_wbm_structure(base, 2, material_id)).resolves.toStrictEqual(
      structure,
    )
    expect(fetch_mock).toHaveBeenCalledTimes(1)
  })

  it.each([
    [`wide left gutter`, 1600, 700, `left`, 64],
    [`wide right gutter`, 1600, 16, `right`, 776],
    // Clamp the popup's left edge to the 16px viewport margin: 100 + 432 - 16 - 500.
    [`tight gutters, overlapping on the left`, 900, 100, `left`, 432],
  ] as const)(
    `positions the structure popup with %s`,
    (_name, viewport_width, plot_left, side, left) => {
      expect(
        structure_popup_placement({
          plot_width: 800,
          plot_height: 520,
          popup_width: 500,
          viewport_width,
          plot_left,
        }),
      ).toStrictEqual({ side, left, top: 260 })
    },
  )

  it.each([
    { name: `perfect parity`, x: [1, 2, 3], y: [1, 2, 3], expected: { mae: 0, r2: 1 } },
    {
      name: `small residuals`,
      x: [1, 2, 3],
      y: [1.1, 2.1, 2.9],
      // mae = mean(0.1,0.1,0.1); ss_tot = 2, ss_res = 0.03 -> r2 = 1 - 0.015
      expected: { mae: 0.1, r2: 0.985 },
    },
    { name: `empty`, x: [], y: [], expected: { mae: NaN, r2: NaN } },
  ])(`energy_parity_stats: $name`, ({ x, y, expected }) => {
    const series = {
      x: Float32Array.from(x),
      y: Float32Array.from(y),
      point_ids: new Uint32Array(x.length),
      size_values: new Float32Array(x.length),
    }
    const stats = energy_parity_stats(series)
    for (const key of [`mae`, `r2`] as const) {
      if (Number.isNaN(expected[key])) expect(stats[key]).toBeNaN()
      else expect(stats[key]).toBeCloseTo(expected[key], 5)
    }
  })
})
