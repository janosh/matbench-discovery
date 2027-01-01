import cum_pr from '#figs/cumulative-precision-recall.jsonl'
import elem_prev from '#figs/element-prevalence-vs-error.jsonl'
import hist_clf from '#figs/hist-clf-pred-hull-dist.jsonl'
import rolling_mae from '#figs/rolling-mae-vs-hull-dist.jsonl'
import { model_mae, order_models } from '#lib/fig-helpers.ts'
import { find_model } from '#lib/models.svelte.ts'
import DiscoveryTmiPage from '#routes/benchmarks/discovery/tmi/+page.svelte'
import { tick } from 'svelte'
import { format_num } from 'svelte-widgets/format'
import { describe, expect, it, vi } from 'vite-plus/test'
import { doc_query, mock_element_size, mount_with_url, query_param } from '../index.ts'

const ranked_histograms = hist_clf.models.toSorted((left, right) => right.f1 - left.f1)
const histogram_titles = () =>
  [...document.querySelectorAll(`.histogram-panels figcaption`)].map(
    (caption) => caption.textContent,
  )
const cumulative_chips = () =>
  [
    ...document.querySelectorAll(
      `.multiselect:has(#cumulative-models) ul.selected > li:has(> svg line)`,
    ),
  ].map((chip) => chip.textContent?.trim())
const histogram_title = (model: (typeof hist_clf.models)[number]) =>
  `${model.label} · F1=${model.f1}`

const prevalence_models = () =>
  doc_query(`.multiselect:has(#prevalence-models) ul.selected`).textContent

describe(`Discovery TMI Page`, () => {
  it.each([null, ``, `bogus`, `constructor`])(
    `defaults unknown model selections: %s`,
    async (value) => {
      const query =
        value === null ? `` : `?models=${value}&hist_models=${value}&cum_models=${value}`
      await mount_with_url(
        DiscoveryTmiPage,
        `http://localhost/benchmarks/discovery/tmi${query}`,
      )

      const elem_prev_text = prevalence_models()
      for (const model of elem_prev.models.slice(0, 3)) {
        expect(elem_prev_text).toContain(model.label)
      }
      expect(histogram_titles()).toEqual(
        ranked_histograms.slice(0, 4).map(histogram_title),
      )
      // unlike the other two selects, this one can be empty
      expect(cumulative_chips()).toEqual(
        cum_pr.models.slice(0, value === null ? 10 : 0).map(({ label }) => label),
      )
    },
  )

  it(`restores model selections from URL params`, async () => {
    const elem_model = elem_prev.models.at(-1)
    if (!elem_model) throw new Error(`missing element prevalence models`)
    const query = new URLSearchParams({
      models: `unknown,${elem_model.model_key},${elem_model.model_key}`,
      hist_models: [...ranked_histograms.slice(-2).toReversed(), ranked_histograms.at(-1)]
        .map((model) => model?.model_key)
        .join(`,`),
    })
    const url = `http://localhost/benchmarks/discovery/tmi?${query}`
    await mount_with_url(DiscoveryTmiPage, url)

    const elem_prev_text = prevalence_models()
    expect(elem_prev_text).toContain(elem_model.label)
    // multi-select restored to exactly one model, not the 3 defaults
    for (const model of elem_prev.models.slice(0, 3)) {
      if (model.model_key !== elem_model.model_key) {
        expect(elem_prev_text).not.toContain(model.label)
      }
    }
    expect(query_param(`models`)).toBe(elem_model.model_key)
    const [removed, kept] = ranked_histograms.slice(-2)
    expect(histogram_titles()).toEqual([removed, kept].map(histogram_title))
    doc_query<HTMLButtonElement>(
      `.multiselect:has(#histogram-models) ul.selected button.remove`,
    ).click()
    await tick()
    expect(histogram_titles()).toEqual([histogram_title(kept)])
    expect(query_param(`hist_models`)).toBe(kept.model_key)
    expect(query_param(`models`)).toBe(elem_model.model_key)
  })

  it(`draws the selected cumulative curves in the style of their chips`, async () => {
    mock_element_size(1200, 600)
    const keys = cum_pr.models.slice(9, 12).map(({ model_key }) => model_key)
    await mount_with_url(
      DiscoveryTmiPage,
      `http://localhost/benchmarks/discovery/tmi?cum_models=${keys.join(`,`)}`,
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

  it(`selects and deselects all models of the cumulative plots`, async () => {
    await mount_with_url(DiscoveryTmiPage, `http://localhost/benchmarks/discovery/tmi`)
    doc_query<HTMLInputElement>(`#cumulative-models`).click()
    await tick()
    for (const n_models of [cum_pr.models.length, 0]) {
      doc_query(`.multiselect:has(#cumulative-models) li.select-all`).click()
      await tick()
      expect(cumulative_chips()).toHaveLength(n_models)
      // the inset goes once no curve ends in its range
      expect(document.querySelectorAll(`.inset`)).toHaveLength(Number(n_models > 0))
    }
    expect(query_param(`cum_models`)).toBe(``)
  })

  it(`hides and shows a class in every histogram from the shared legend`, async () => {
    mock_element_size(600, 240)
    await mount_with_url(DiscoveryTmiPage, `http://localhost/benchmarks/discovery/tmi`)
    const n_drawn = () =>
      [...document.querySelectorAll(`.histogram-panels figure`)].map(
        (panel) => panel.querySelectorAll(`.bar-series`).length,
      )
    const entry = doc_query(`.clf-legend .legend-item:nth-child(2)`)
    expect(entry.textContent.trim()).toBe(`False Negative`)
    expect(n_drawn()).toEqual([4, 4, 4, 4])
    // square corners: rounded ones are drawn with arcs (A)
    const outlines = [
      ...document.querySelectorAll(`.histogram-panels .bar-series path`),
    ].map((bar) => bar.getAttribute(`d`))
    expect(outlines.length).toBeGreaterThan(0)
    expect(outlines.filter((outline) => outline?.includes(`A`))).toEqual([])
    for (const [pressed, n_series] of [
      [`false`, 3],
      [`true`, 4],
    ] as const) {
      entry.click()
      await tick()
      expect(entry.getAttribute(`aria-pressed`)).toBe(pressed)
      expect(n_drawn()).toEqual([n_series, n_series, n_series, n_series])
    }
  })

  it(`names the models with the lowest MAE below the box plot, or all of them`, async () => {
    mock_element_size(1200, 600)
    await mount_with_url(DiscoveryTmiPage, `http://localhost/benchmarks/discovery/tmi`)
    const labels = order_models(cum_pr.models, model_mae).map(({ label }) => label)
    const drawn = () =>
      [...document.querySelectorAll(`.box-plot text`)]
        .map((text) => text.textContent.trim())
        .filter((text) => labels.includes(text))
    expect(drawn()).toEqual(labels.slice(0, 25))
    doc_query<HTMLInputElement>(`#box-models`).click()
    await tick()
    doc_query(`.multiselect:has(#box-models) li.select-all`).click()
    await tick()
    expect(drawn()).toEqual(labels)
    expect(query_param(`box_models`)?.split(`,`)).toHaveLength(labels.length)
  })

  it(`restores more than four histograms, ordered by F1`, async () => {
    const models = ranked_histograms.slice(2, 8)
    await mount_with_url(
      DiscoveryTmiPage,
      `http://localhost/benchmarks/discovery/tmi?hist_models=${models
        .toReversed()
        .map(({ model_key }) => model_key)
        .join(`,`)}`,
    )
    expect(histogram_titles()).toEqual(models.map(histogram_title))
    // pills and titles carry their model's color, which must not fill the pill's background
    const styles = (selector: string) =>
      [...document.querySelectorAll(selector)].map((node) => node.getAttribute(`style`))
    const pill_styles = (select_id: string) =>
      styles(`.multiselect:has(#${select_id}) ul.selected > li`)
    const style_of = ({ model_key }: { model_key: string }) =>
      `--model-color: ${find_model(model_key).color};`
    expect(styles(`.histogram-panels figcaption`)).toEqual(models.map(style_of))
    expect(pill_styles(`histogram-models`)).toEqual(models.map(style_of))
    expect(pill_styles(`prevalence-models`)).toEqual(
      elem_prev.models.slice(0, 3).map(style_of),
    )
    expect(pill_styles(`box-models`)).toEqual(
      order_models(cum_pr.models, model_mae).slice(0, 25).map(style_of),
    )
  })
})
