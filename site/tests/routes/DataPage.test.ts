import Page from '#routes/data/data-files-direct-download.md'
import { GET } from '#routes/data/+server.ts'
import WbmPage from '#routes/data/(details)/wbm/+page.svelte'
import data_files from '$pkg/data-files.yml'
import TestSet from '#lib/benchmark/TestSet.svelte'
import { benchmarks } from '#lib/benchmark/data.ts'
import clips from '#figs/md-reference-clips.json'
import { element_data } from 'matterviz/element'
import { tick } from 'svelte'
import { describe, expect, it, vi } from 'vite-plus/test'
import {
  doc_query,
  mock_element_size,
  mount,
  mount_with_url,
  query_param,
  settle_imports,
} from '../index.ts'

it(`marks only frames after the inclusive scoring cutoff and resets on selection`, async () => {
  const trajectory = vi.fn<(anchor: Node, props: { current_step_idx: number }) => void>()
  vi.doMock(`matterviz/trajectory`, () => ({ Trajectory: trajectory }))
  const fetch_spy = vi
    .spyOn(globalThis, `fetch`)
    .mockResolvedValueOnce(new Response(new ArrayBuffer(clips.bulkCu_1000K_Kapil.size)))
    .mockResolvedValueOnce(new Response(new ArrayBuffer(clips.bulkAg_600K_Kapil.size)))
  try {
    mount(TestSet, { target: document.body, props: { task: `md` } })
    doc_query(`td[title="bulkCu_1000K_Kapil"]`).click()
    await vi.waitFor(() => expect(trajectory).toHaveBeenCalledTimes(1))
    const [, viewer] = trajectory.mock.calls[0]
    viewer.current_step_idx = 950
    await tick()
    expect(doc_query(`figure.trajectory`).textContent).toContain(`Scored from 1 to 20 ps`)
    expect(document.querySelector(`figure.trajectory mark`)).toBeNull()
    viewer.current_step_idx = 951
    await tick()
    expect(doc_query(`figure.trajectory mark`).textContent).toBe(`Beyond scoring window`)
    doc_query(`td[title="bulkAg_600K_Kapil"]`).click()
    await vi.waitFor(() => expect(trajectory).toHaveBeenCalledTimes(2))
    expect(trajectory.mock.calls[1][1].current_step_idx).toBe(0)
    expect(document.querySelector(`figure.trajectory mark`)).toBeNull()
  } finally {
    vi.doUnmock(`matterviz/trajectory`)
    fetch_spy.mockRestore()
  }
})

it.each([
  [``, `/benchmarks`],
  [`#wbm`, `/benchmarks/discovery#test-set`],
  [`#wbm-title`, `/benchmarks/discovery#test-set`],
  [`#phonondb`, `/benchmarks/phonons#test-set`],
  [`#dynamat`, `/benchmarks/md#test-set`],
  [`#diatomics`, `/benchmarks/diatomics#test-set`],
  [`#training-data`, `/data/sets`],
  [`#downloading-data`, `/benchmarks#downloading-data`],
  [`#constructor`, `/benchmarks#constructor`],
  [`#toString`, `/benchmarks#toString`],
  [`#__proto__`, `/benchmarks#__proto__`],
])(`redirects the former data page %s to %s`, async (hash, destination) => {
  const response = GET()
  expect(response.headers.get(`Content-Type`)).toBe(`text/html`)
  const page = new DOMParser().parseFromString(await response.text(), `text/html`)
  const [origin, search, replace] = [`http://localhost`, `?cps_weights=1,0,0`, vi.fn()]
  // oxlint-disable-next-line typescript/no-implied-eval -- runs the page's inline script
  const redirect = new Function(`location`, doc_query(`script`, page).textContent)
  Reflect.apply(redirect, null, [{ hash, origin, search, replace }])
  const target = new URL(destination, origin)
  target.search = search
  expect(replace.mock.calls).toEqual([[target.href]])
  expect(doc_query(`link[rel="canonical"]`, page).getAttribute(`href`)).toBe(
    `https://matbench-discovery.materialsproject.org/benchmarks`,
  )
  // without JavaScript, a link leads on
  expect(doc_query(`a`, page).getAttribute(`href`)).toBe(`/benchmarks`)
})

it.each([
  [`discovery`, `O`, 27946, 85, `WBM reference hull-distance distribution`],
  [`geo-opt`, `O`, 27946, 85, `WBM structure sizes`],
  [`phonons`, `Te`, 11, 34, `PhononDB reference conductivity distribution`],
  [`md`, `Sn`, 3, 14, `DynaMat reference systems`],
  [`diatomics`, `H`, 1, 92, null],
] as const)(
  `shows %s test-set coverage, credits, downloads, and reference EDA`,
  async (task, symbol, count, n_elements, eda) => {
    mock_element_size(600, 300)
    mount(TestSet, { target: document.body, props: { task } })
    await settle_imports()
    const { dataset } = benchmarks[task]
    const section = doc_query(`section[aria-labelledby="test-set"]`)
    expect(doc_query(`h2`, section).textContent).toBe(`Test set: ${dataset.name}`)
    expect(doc_query(`.coverage`, section).textContent).toBe(dataset.coverage)
    expect(doc_query(`.availability`, section).textContent).toBe(dataset.availability)
    if (dataset.credit) {
      const credit = doc_query(`.credit a`, section)
      expect(credit.textContent).toBe(dataset.credit[0])
      expect(credit.getAttribute(`href`)).toBe(dataset.credit[1])
    }
    expect(
      [...section.querySelectorAll(`.links a`)].map((link) => link.getAttribute(`href`)),
    ).toEqual(dataset.links.map(([, href]) => href))
    if (eda) expect(section.querySelector(`[aria-label="${eda}"]`)).not.toBeNull()
    if (task === `geo-opt`) {
      const plots = section.querySelectorAll(`.distributions .bar-plot`)
      expect(plots).toHaveLength(2)
      const ticks = [...plots[0].querySelectorAll(`.y-axis .tick text`)].map(
        (label) => label.textContent,
      )
      expect(ticks).toEqual(expect.arrayContaining([`1`, `10`, `100`, `1k`, `10k`]))
      expect(ticks).not.toContain(`0`)
      expect(doc_query(`.y-axis .tick text`, plots[1]).textContent).toBe(`0`)
    }
    if (task === `md`) {
      // the table must list exactly the systems the coverage line counts
      const n_systems = section.querySelectorAll(`tbody tr`).length
      expect(dataset.coverage.startsWith(`${n_systems} systems`)).toBe(true)
      expect(n_systems).toBe(8)
      const headers = [...section.querySelectorAll(`thead th`)].map(
        (th) => th.textContent,
      )
      expect(headers[0]).toBe(`Composition`)
      expect(headers).not.toContain(`System`)
      const cs_sn_i3 = doc_query(`td[title="CsSnI3_500K_Ivor_VASP"]`, section)
      expect(cs_sn_i3.querySelector(`sub`)?.textContent).toBe(`3`)
      // clicking a row fetches its reference clip from Figshare into the trajectory
      // viewer (fetch stubbed: no network in tests), clicking again closes it
      const fetch_spy = vi
        .spyOn(globalThis, `fetch`)
        .mockResolvedValueOnce(new Response(new ArrayBuffer(0)))
        .mockResolvedValueOnce(
          new Response(new ArrayBuffer(clips.CsSnI3_500K_Ivor_VASP.size)),
        )
      const row = cs_sn_i3.closest(`tr`)
      row?.click()
      await tick()
      expect(row?.getAttribute(`aria-expanded`)).toBe(`true`)
      // The first click also imports the viewer, which can take longer than waitFor.
      await vi.dynamicImportSettled()
      await vi.waitFor(() =>
        expect(section.textContent).toContain(`Unexpected file size`),
      )
      row?.click()
      await tick()
      row?.click()
      await vi.waitFor(() =>
        doc_query(`[aria-label="CsSnI3_500K_Ivor_VASP reference trajectory"]`, section),
      )
      expect(section.textContent).toContain(`Scored from 1 to 14.757 ps`)
      row?.click()
      await tick()
      expect(row?.getAttribute(`aria-expanded`)).toBe(`false`)
      expect(section.querySelector(`figure.trajectory`)).toBeNull()
      expect(fetch_spy).toHaveBeenCalledWith(clips.CsSnI3_500K_Ivor_VASP.url)
      expect(clips.CsSnI3_500K_Ivor_VASP.url).toMatch(
        /^https:\/\/ndownloader\.figshare\.com\/files\/\d+$/,
      )
      fetch_spy.mockRestore()
      expect(section.textContent).toContain(`omit energies and forces`)
    }
    if (task === `phonons`) {
      const bars = [...section.querySelectorAll(`.histogram-series path`)]
      expect(bars.length).toBeGreaterThan(15)
      const total = bars.reduce(
        (sum, bar) => sum + Number(bar.getAttribute(`aria-label`)?.split(`, count `)[1]),
        0,
      )
      expect(total).toBe(103)
    }
    const table = doc_query(`.periodic-table`, section)
    expect(table.querySelector(`.element-tile:not([data-element-symbol])`)).toBeNull()
    const tiles = [...table.querySelectorAll<HTMLElement>(`[data-element-symbol]`)]
    expect(tiles.filter((tile) => tile.style.opacity !== `0.15`)).toHaveLength(n_elements)
    const ticks = [...table.querySelectorAll(`.tick-label`)].map(
      (label) => label.textContent,
    )
    expect(ticks[0]).toBe(`1`)
    // The upper label rounds outwards without adding a full decade.
    if (dataset.id === `wbm`) expect(ticks).toEqual([`1`, `100`, `28k`])
    else if (task === `md`) expect(ticks).toEqual([`1`, `2`, `3`])
    else
      expect(
        ticks.map(Number).every((value) => Number.isInteger(value) && value <= count),
      ).toBe(true)
    expect(new Set(ticks).size).toBe(ticks.length)
    if (task === `diatomics` || task === `md`)
      expect(doc_query(`.colorbar`, table).textContent).not.toContain(`log`)
    // Count occurrences per structure/system/pair, not atoms or trajectory frames.
    for (const [element, expected_count] of [
      [symbol, count],
      [`Og`, 0],
    ] as const) {
      const tile = doc_query(`[data-element-symbol="${element}"]`, table)
      tile.dispatchEvent(new MouseEvent(`mouseenter`))
      await tick()
      // diatomics disables the hover tooltip (one pair per element adds nothing)
      if (task === `diatomics`) {
        expect(table.querySelector(`.plot-tooltip`)).toBeNull()
        continue
      }
      const name = element_data.find(
        ({ symbol: elem_symbol }) => elem_symbol === element,
      )?.name
      // one line: count unit, full element name, count
      expect(doc_query(`.plot-tooltip`, table).textContent?.trim()).toBe(
        `${dataset.count_unit} containing ${name}: ${expected_count.toLocaleString(`en-US`)}`,
      )
      tile.dispatchEvent(new MouseEvent(`mouseleave`))
      await tick()
    }
  },
)

describe(`Public data downloads`, () => {
  it(`renders every public registry file with links and descriptions`, () => {
    mount(Page, { target: document.body })
    const data_files_list = doc_query(`ol.data-files-list`)
    const list_items = [...data_files_list.children]
    const list_text = data_files_list.textContent
    const public_files = Object.entries(data_files).filter(
      ([key]) => !key.startsWith(`_`),
    )

    expect(list_items).toHaveLength(public_files.length)
    for (const [idx, [key, file]] of public_files.entries()) {
      if (typeof file === `string`) throw new TypeError(`Expected a data file: ${key}`)
      expect(doc_query(`strong code`, list_items[idx]).textContent).toBe(key)
      expect(doc_query(`a`, list_items[idx]).getAttribute(`href`)).toBe(file.url)
      expect(doc_query(`p`, list_items[idx]).textContent).toMatch(/\S/)
    }
    expect(list_text).not.toContain(`_private_reference_data`)
    expect(list_text).not.toContain(`private_labeled_reference`)

    for (const link of data_files_list.querySelectorAll(`a`)) {
      const url = link.getAttribute(`href`)
      expect(url).toMatch(
        /^https:\/\/(?:figshare\.com|.*materialsproject\.(?:org|com)|github\.com)\/.*$/,
      )

      expect(link.textContent).toMatch(/\S/)
    }
  })
})

describe(`WBM details URL state`, () => {
  const count_mode_text = () =>
    doc_query(`.multiselect:has(#count-mode) ul.selected`).textContent

  it.each([
    [``, `occurrence`],
    [`?count_mode=composition&color_scale=interpolatePlasma&log=1`, `composition`],
    [`?count_mode=bogus`, `occurrence`], // invalid value falls back to default
  ])(
    `restores count mode, color scale and log toggle from URL %s`,
    async (query, expected_mode) => {
      await mount_with_url(WbmPage, `http://localhost/data/wbm${query}`)

      expect(document.querySelectorAll(`.sunburst`)).toHaveLength(2)
      expect(count_mode_text()).toContain(expected_mode)
      expect(document.querySelector(`.periodic-table .colorbar`)).not.toBeNull()
      expect(query_param(`color_scale`)).toBe(
        new URLSearchParams(query).get(`color_scale`),
      )
      const scale_picker = doc_query(`.multiselect:has(input[aria-label="Color scale"])`)
      const expected_scale = (
        new URLSearchParams(query).get(`color_scale`) ?? `interpolateViridis`
      ).replace(`interpolate`, ``)
      expect(doc_query(`ul.selected`, scale_picker).textContent).toContain(expected_scale)
      // the three element-count heatmaps share one log toggle
      const log_boxes = [
        ...document.querySelectorAll<HTMLInputElement>(
          `.table-inset input[type="checkbox"]`,
        ),
      ]
      const log = query.includes(`log=1`)
      expect(log_boxes.map((box) => box.checked)).toEqual([log, log, log])
      if (query) return // URL restore only; the interactions below run once

      log_boxes[1].click()
      await tick()
      expect(log_boxes.map((box) => box.checked)).toEqual([true, true, true])
      expect(query_param(`log`)).toBe(`1`)

      doc_query(`input[aria-label="Color scale"]`).focus()
      await tick()
      const cividis_option = [
        ...scale_picker.querySelectorAll<HTMLElement>(`ul.options li[aria-posinset]`),
      ].find((option) => option.textContent?.includes(`Cividis`))
      if (!cividis_option) throw new Error(`Missing Cividis option`)
      expect(cividis_option.querySelector(`.colorbar`)).not.toBeNull()
      cividis_option.click()
      await tick()
      expect(query_param(`color_scale`)).toBe(`interpolateCividis`)

      const picker = doc_query(`.multiselect:has(#count-mode)`)
      expect(picker.querySelector(`button[title^="Remove"]`)).toBeNull()
      doc_query(`#count-mode`).click()
      await tick()
      const option = [...picker.querySelectorAll<HTMLElement>(`li[role="option"]`)].find(
        (element) => element.textContent?.includes(`composition`),
      )
      if (!option) throw new Error(`Missing count mode composition`)
      option.click()
      await tick()
      expect(count_mode_text()).toContain(`composition`)
      expect(count_mode_text()).not.toContain(`occurrence`)
      expect(query_param(`count_mode`)).toBe(`composition`)
      expect(picker.querySelectorAll(`ul.selected > li`)).toHaveLength(1)
    },
  )
})
