import DiatomicsTmiPage from '#routes/benchmarks/diatomics/tmi/+page.svelte'
import { tick } from 'svelte'
import { expect, it, vi } from 'vite-plus/test'
import {
  button_for,
  get_scatter_plot_props,
  mount_with_url,
  query_param,
} from '../index.ts'

const plot_mocks = vi.hoisted(() => ({ ScatterPlot: vi.fn() }))

vi.mock(`matterviz/plot`, () => ({ ScatterPlot: plot_mocks.ScatterPlot }))

type PlotSeries = {
  id: string
  x: number[]
  y: number[]
  line_style: { color: string; dash?: string }
}

const plotted_series = (): PlotSeries[] =>
  (get_scatter_plot_props(plot_mocks.ScatterPlot) as { series: PlotSeries[] }).series

it(`filters TMI elements and functionals while preserving curve gaps`, async () => {
  const magmom_curve = {
    distances: [1, 2],
    magmoms: [[1, -1] as [number, number], null],
    spin_candidates: [`afm`, null],
  }
  await mount_with_url(
    DiatomicsTmiPage,
    `http://localhost/benchmarks/diatomics/tmi?elements=halogen`,
    {
      props: {
        data: { magmom_curves: { 'F-F': { PBE: magmom_curve, r2SCAN: magmom_curve } } },
      },
    },
  )
  await vi.waitFor(() => expect(plot_mocks.ScatterPlot).toHaveBeenCalled())

  expect(button_for(`Halogens`).getAttribute(`aria-checked`)).toBe(`true`)
  const pbe = button_for(`PBE`, `.legend button`)
  expect(plotted_series()).toHaveLength(4)
  expect(get_scatter_plot_props(plot_mocks.ScatterPlot)).toMatchObject({
    x_axis: { label_shift: { y: 0 } },
    y_axis: { label_shift: { x: 12 } },
  })
  expect(plotted_series()[0]).toMatchObject({ x: [1, 2], y: [1, Number.NaN] })
  // atom 2 is dashed so overlapping FM branches stay legible
  expect(plotted_series().map(({ line_style }) => line_style.dash)).toEqual([
    undefined,
    `4 3`,
    undefined,
    `4 3`,
  ])

  pbe.click()
  await tick()
  expect(plotted_series().map((series) => series.id)).toEqual([
    `F-F-r2SCAN-atom1`,
    `F-F-r2SCAN-atom2`,
  ])

  button_for(`Lanthanides`).click()
  await tick()
  expect(query_param(`elements`)).toBe(`lanthanide`)
})
