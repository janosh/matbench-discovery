import { format_num } from 'svelte-widgets/format'
import PtableHeatmap from '#lib/PtableHeatmap.svelte'
import { element_data, type ElementSymbol } from 'matterviz/element'
import { tick } from 'svelte'
import { describe, expect, it } from 'vite-plus/test'
import { checkbox_for, doc_query, mount } from '../index.ts'

type ElemCounts = Record<ElementSymbol, number>
const sample_values = { H: 100, C: 250, O: 300, Fe: 150 } as ElemCounts

const colorbar_ticks = () =>
  [...document.querySelectorAll(`.colorbar .tick-label`)].map(
    (label) => label.textContent,
  )

describe(`PtableHeatmap.svelte`, () => {
  // /data mounts three heatmaps; a global id would be duplicated (and label[for] would
  // point every label at the first checkbox), so the checkbox nests in its label
  it(`log checkbox nests in its label, reflects the log prop and toggles on click`, async () => {
    mount(PtableHeatmap, {
      target: document.body,
      props: { heatmap_values: sample_values },
    })
    expect(document.querySelector(`input#log`)).toBeNull()
    expect(document.querySelector(`label[for]`)).toBeNull()
    const checkbox = checkbox_for(`Log color scale`)
    expect(checkbox.checked).toBe(false)

    checkbox.click()
    await tick()
    expect(checkbox.checked).toBe(true)

    checkbox.click()
    await tick()
    expect(checkbox.checked).toBe(false)

    document.body.innerHTML = ``
    mount(PtableHeatmap, {
      target: document.body,
      props: { heatmap_values: sample_values, log: true },
    })
    expect(checkbox_for(`Log color scale`).checked).toBe(true)
  })

  it.each([
    [`Fe`, sample_values, `Iron: 150 (18.8%)`],
    [`He`, sample_values, `Helium: 0 (0%)`], // missing from the counts
    [`He`, {} as ElemCounts, `Helium: 0 (0%)`], // no counts at all
  ] as const)(`shows count and share of %s in %o`, (symbol, heatmap_values, expected) => {
    const active_element = element_data.find((elem) => elem.symbol === symbol)
    mount(PtableHeatmap, {
      target: document.body,
      props: { heatmap_values, active_element },
    })
    expect(doc_query(`strong`).textContent.replaceAll(/\s+/g, ` `).trim()).toBe(expected)
  })

  // colorbar range spans the finite data extent; without the 0 fallback, empty → -Infinity
  it.each([
    { vals: {} as ElemCounts, min: 0, max: 0 },
    { vals: { Fe: 100 } as ElemCounts, min: 100, max: 100 },
    { vals: { Fe: 0, O: 0 } as ElemCounts, min: 0, max: 0 },
    { vals: sample_values, min: 100, max: 300 },
  ])(`colorbar ticks span [$min, $max]`, ({ vals, min, max }) => {
    mount(PtableHeatmap, { target: document.body, props: { heatmap_values: vals } })
    const ticks = colorbar_ticks().map(Number)
    expect(Math.min(...ticks)).toBe(min)
    expect(Math.max(...ticks)).toBe(max)
  })

  // in log mode the legend must be log-spaced (like the tiles) and skip non-positive values
  it(`log mode draws a log-spaced legend over the positive values`, async () => {
    const heatmap_values = { H: 0, C: 1, O: 10_000, Fe: -5 } as ElemCounts
    mount(PtableHeatmap, { target: document.body, props: { heatmap_values, log: true } })
    await tick()
    // 5 ticks evenly spaced in log space between 1 and 1e4 → decades (SI-formatted labels)
    expect(colorbar_ticks()).toEqual(
      [1, 10, 100, 1000, 10_000].map((val) => format_num(val)),
    )

    document.body.innerHTML = ``
    mount(PtableHeatmap, { target: document.body, props: { heatmap_values, log: false } })
    // linear ticks span the full finite extent, so the (niced) low end is negative
    expect(colorbar_ticks()[0]).toMatch(/^−/)
  })
})
