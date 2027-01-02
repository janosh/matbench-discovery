import cum_pr from '#figs/cumulative-precision-recall.jsonl'
import rolling_mae from '#figs/rolling-mae-vs-hull-dist.jsonl'
import { find_model } from '#lib/models.svelte.ts'
import DiscoveryMetricFigs from '#routes/benchmarks/discovery/discovery-metric-figs.md'
import { tick } from 'svelte'
import { format_num } from 'svelte-widgets/format'
import { describe, expect, it, vi } from 'vite-plus/test'
import {
  doc_query,
  heading_texts,
  mock_element_size,
  mount_with_url,
  query_param,
} from '../index.ts'

const picked_chips = () =>
  [
    ...document.querySelectorAll(
      `.multiselect:has(#fig-models) ul.selected > li:has(> svg line)`,
    ),
  ].map((chip) => chip.textContent?.trim())

describe(`Discovery metric figures`, () => {
  it.each([
    [``, 10],
    [`?models=`, 0], // the select can be empty
    [`?models=bogus`, 0],
  ])(
    `selects the best models unless the URL names others: %s`,
    async (query, n_models) => {
      await mount_with_url(
        DiscoveryMetricFigs,
        `http://localhost/benchmarks/discovery${query}`,
      )
      expect(picked_chips()).toEqual(
        cum_pr.models.slice(0, n_models).map(({ label }) => label),
      )
      // their shading alone marks picked models in the dropdown
      const options = `.multiselect:has(#fig-models) ul.options > li`
      expect(document.querySelectorAll(`${options}.selected`)).toHaveLength(n_models)
      expect(document.querySelector(`${options} input`)).toBeNull()
    },
  )

  it(`draws the picked models in all plots, lines in the style of their chips`, async () => {
    mock_element_size(1200, 600)
    const models = cum_pr.models.slice(9, 14)
    const keys = models.map(({ model_key }) => model_key)
    await mount_with_url(
      DiscoveryMetricFigs,
      `http://localhost/benchmarks/discovery?models=${keys.join(`,`)}`,
    )
    const styles = (selector: string) =>
      [...document.querySelectorAll(selector)].map(
        (line) =>
          `${line.getAttribute(`stroke`)} ${line.getAttribute(`stroke-dasharray`)}`,
      )
    const expected = keys.map((key) => {
      const { color, dash } = find_model(key)
      return `${color} ${dash ?? null}`
    })
    expect(styles(`.multiselect ul.selected svg line`)).toEqual(expected)
    // one line per model in the precision plot, the recall plot and its inset (#000
    // outlines the end points)
    expect(styles(`.two-col .scatter path[stroke^='#']:not([stroke='#000'])`)).toEqual([
      ...expected,
      ...expected,
      ...expected,
    ])
    expect(styles(`.rolling-mae .scatter path[stroke^='#']`)).toEqual(expected)
    // an element tile holds 4 models at most
    expect(heading_texts(`.split-legend strong`)).toEqual(
      models.slice(0, 4).map(({ label }) => label),
    )
    expect(
      [...document.querySelectorAll(`.two-col .axis-label`)].map((node) =>
        node.textContent?.trim(),
      ),
    ).toEqual([
      `Number of materials screened`,
      `Precision`,
      `Number of materials screened`,
      `Recall`,
    ])
    const ref_line_names = (selector: string) =>
      [...document.querySelectorAll(`${selector} .reference-line`)].map((line) =>
        line.getAttribute(`aria-label`),
      )
    const stable = `${format_num(cum_pr.n_stable, `,`)} stable materials`
    expect(ref_line_names(`.two-col`)).toEqual([
      `Stable Materials: ${stable}`,
      `Reference line 1`, // a perfect model's recall
      `Stable Materials: ${stable}`,
      `Reference line 1: ${stable}`, // in the inset
    ])
    expect(ref_line_names(`.rolling-mae`)).toEqual([
      expect.stringMatching(/^Rolling window\s*0\.04 eV\/atom$/),
      expect.stringMatching(/^MAE >\s*hull distance$/),
    ])
    // the panel above the rolling MAE says what it counts, here in the bin nearest 0.1 eV/atom
    const { x: bin_centers, y: counts } = rolling_mae.density
    const n_structures = format_num(counts[bin_centers.indexOf(0.1015)], `,`)
    doc_query(`.rolling-mae svg[role=application]`).dispatchEvent(
      new MouseEvent(`mousemove`, { bubbles: true, clientX: 907, clientY: 267 }),
    )
    await vi.waitFor(() =>
      expect(
        doc_query(`.rolling-mae .plot-tooltip`)
          .textContent.replaceAll(/\s+/g, ` `)
          .trim(),
      ).toBe(
        `Hull distance: 0.1015 eV/atom Structures: ${n_structures} per 0.007 eV/atom 85% of the WBM test set is unstable (above 0)`,
      ),
    )
  })

  it(`states numbers from the data in the captions`, async () => {
    await mount_with_url(DiscoveryMetricFigs, `http://localhost/benchmarks/discovery`)
    // at the first data point past n_screened, null if a model predicts fewer stable materials
    const precisions_after = (n_screened: number) =>
      cum_pr.models.map(({ x, precision }) =>
        x.some((count) => count >= n_screened)
          ? precision[x.filter((count) => count < n_screened).length]
          : null,
      )
    const n_precise = precisions_after(1000).filter((val) => val && val > 0.99).length
    const after_20k = precisions_after(20_000).filter((val) => val !== null)
    const [worst, best] = [Math.min(...after_20k), Math.max(...after_20k)].map(
      (val) =>
        `${format_num(val, `.2f`)} for ${cum_pr.models[precisions_after(20_000).indexOf(val)].label}`,
    )
    const [cumulative, rolling] = heading_texts(`blockquote`)
    expect(cumulative).toContain(
      `${n_precise} of ${cum_pr.models.length} models keep more than 99% precision`,
    )
    expect(cumulative).toContain(`precision ranges from ${worst} to ${best})`)
    expect(rolling).toContain(
      `rolling window (0.04 eV/atom) over which prediction errors are averaged, stepped every 0.005 eV/atom`,
    )
  })

  it(`selects and deselects all models`, async () => {
    await mount_with_url(DiscoveryMetricFigs, `http://localhost/benchmarks/discovery`)
    doc_query<HTMLInputElement>(`#fig-models`).click()
    await tick()
    for (const n_models of [cum_pr.models.length, 0]) {
      doc_query(`.multiselect:has(#fig-models) li.select-all`).click()
      await tick()
      expect(picked_chips()).toHaveLength(n_models)
      // the inset goes once no curve ends in its range
      expect(document.querySelectorAll(`.inset`)).toHaveLength(Number(n_models > 0))
      expect(document.querySelector(`.periodic-table`) !== null).toBe(n_models > 0)
    }
    expect(query_param(`models`)).toBe(``)
  })
})
