import cum_pr from '#figs/cumulative-precision-recall.jsonl'
import elem_prev from '#figs/element-prevalence-vs-error.jsonl'
import hist_clf from '#figs/hist-clf-pred-hull-dist.jsonl'
import DiscoveryTmiPage from '#routes/benchmarks/discovery/tmi/+page.svelte'
import { tick } from 'svelte'
import { describe, expect, it } from 'vite-plus/test'
import { doc_query, mock_element_size, mount_with_url, query_param } from '../index.ts'

const ranked_histograms = hist_clf.models.toSorted((left, right) => right.f1 - left.f1)
const histogram_titles = () =>
  [...document.querySelectorAll(`.histogram-panels figcaption`)].map(
    (caption) => caption.textContent,
  )
const histogram_title = (model: (typeof hist_clf.models)[number]) =>
  `${model.label} · F1=${model.f1}`

// the page's per-figure model selects are wrapped in <label>s (the periodic-table
// heatmap's model select is not, which keeps it out of this list)
const selected_texts = (): string[] =>
  [
    ...document.querySelectorAll(`label .multiselect ul[aria-label="selected options"]`),
  ].map((list) => list.textContent ?? ``)

describe(`Discovery TMI Page`, () => {
  it.each([null, ``, `bogus`, `constructor`])(
    `defaults unknown model selections: %s`,
    async (value) => {
      const query = value === null ? `` : `?models=${value}&hist_models=${value}`
      await mount_with_url(
        DiscoveryTmiPage,
        `http://localhost/benchmarks/discovery/tmi${query}`,
      )

      const [elem_prev_text] = selected_texts()
      expect(selected_texts()).toHaveLength(1)
      for (const model of elem_prev.models.slice(0, 3)) {
        expect(elem_prev_text).toContain(model.label)
      }
      expect(histogram_titles()).toEqual(
        ranked_histograms.slice(0, 4).map(histogram_title),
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

    const [elem_prev_text] = selected_texts()
    expect(selected_texts()).toHaveLength(1)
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
    doc_query<HTMLButtonElement>(`.histogram-selector ul.selected button.remove`).click()
    await tick()
    expect(histogram_titles()).toEqual([histogram_title(kept)])
    expect(query_param(`hist_models`)).toBe(kept.model_key)
    expect(query_param(`models`)).toBe(elem_model.model_key)
  })

  it(`colors lines like their legend entries and names every model below the box plot`, async () => {
    mock_element_size(1200, 600)
    await mount_with_url(DiscoveryTmiPage, `http://localhost/benchmarks/discovery/tmi`)
    const strokes = [...document.querySelectorAll(`.two-col .scatter path`)].map((path) =>
      path.getAttribute(`stroke`),
    )
    const names = [...document.querySelectorAll(`.box-plot text`)].map((text) =>
      text.textContent?.trim(),
    )
    for (const { color, label } of cum_pr.models) {
      expect(strokes).toContain(color)
      expect(names).toContain(label)
    }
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
  })
})
