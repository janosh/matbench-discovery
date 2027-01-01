import { format_num } from 'svelte-widgets/format'
import { ACTIVE_MODELS, find_model } from '#lib/models.svelte.ts'
import { ALL_METRICS } from '#lib/labels.ts'
import { label_data_path, sort_models } from '#lib/metrics.ts'
import DiscoveryDiagnostics from '#lib/model/DiscoveryDiagnostics.svelte'
import ElementErrorsPtableHeatmap from '#routes/benchmarks/discovery/tmi/ElementErrorsPtableHeatmap.svelte'
import { per_element_each_errors as per_elem_each_errors } from '#lib/per-element-errors.ts'
import { describe, expect, it } from 'vite-plus/test'
import { tick } from 'svelte'
import {
  doc_query,
  heading_texts,
  mount_with_url,
  query_param,
  selected_chips,
} from '../index.ts'

// best discovery F1 first, matching the model picker's order
const models_with_errors = sort_models(
  ACTIVE_MODELS.filter(({ model_key }) => model_key in per_elem_each_errors),
  label_data_path(ALL_METRICS.F1),
  `desc`,
)
// the lowest-ranked ones without a helium error, so never the page's default model
const [key_1, key_2] = models_with_errors
  .map(({ model_key }) => model_key)
  .filter((model_key) => per_elem_each_errors[model_key].He === null)
  .toReversed()

describe(`ElementErrorsPtableHeatmap`, () => {
  it.each([
    [key_1, false],
    [key_1, true],
    [`${key_1},${key_2}`, false],
    [`${key_1},${key_2}`, true],
  ] as const)(
    `distinguishes missing errors and units for %s, normalized=%s`,
    async (keys, normalized) => {
      await mount_with_url(
        ElementErrorsPtableHeatmap,
        `http://localhost/benchmarks/discovery/tmi?element_models=${keys}&element_normalized=${Number(normalized)}`,
      )
      const helium = doc_query(`[data-element-symbol="He"]`)
      helium.dispatchEvent(new MouseEvent(`mouseenter`))
      await tick()
      const inset = doc_query(`.model-errors`)
      expect(inset.textContent).toContain(`Helium:`)
      expect([...inset.querySelectorAll(`b`)].map((value) => value.textContent)).toEqual(
        keys.split(`,`).map(() => `n/a`),
      )
      expect(helium.querySelector(`.value`)).toBeNull()
      expect(helium.style.backgroundColor).toBe(`var(--ptable-missing-bg)`)
      expect(doc_query(`small`, inset).textContent).toBe(
        normalized ? `normalized` : `eV/atom`,
      )

      doc_query(`[data-element-symbol="H"]`).dispatchEvent(new MouseEvent(`mouseenter`))
      await tick()
      const std = normalized
        ? (per_elem_each_errors[`Test set standard deviation`].H ?? Number.NaN)
        : 1
      expect([...inset.querySelectorAll(`b`)].map((value) => value.textContent)).toEqual(
        keys
          .split(`,`)
          .map((key) => format_num((per_elem_each_errors[key].H ?? Number.NaN) / std)),
      )
    },
  )

  it.each([2, 3, 4])(
    `lines split the tiles of elements with errors between %i models`,
    async (n_models) => {
      const keys = models_with_errors.slice(-n_models).map(({ model_key }) => model_key)
      await mount_with_url(
        ElementErrorsPtableHeatmap,
        `http://localhost/benchmarks/discovery/tmi?element_models=${keys.join(`,`)}`,
      )
      const [hydrogen, francium] = [`H`, `Fr`].map((symbol) =>
        doc_query(`[data-element-symbol="${symbol}"]`),
      )
      expect(hydrogen.querySelectorAll(`.multi-value`)).toHaveLength(n_models)
      expect(hydrogen.querySelector(`.split-lines`)).not.toBeNull()
      expect(francium.querySelector(`.multi-value, .split-lines`)).toBeNull()
    },
  )

  it(`the model page shows missing predictions and n/a for elements without an error`, async () => {
    const model = find_model(key_1)
    await mount_with_url(DiscoveryDiagnostics, `http://localhost/models/${key_1}`, {
      props: {
        model: {
          ...model,
          metrics: { discovery: { full_test_set: { missing_preds: 2570 } } },
        },
      },
    })
    expect(doc_query(`.missing-preds`).textContent.replaceAll(/\s+/g, ` `).trim()).toBe(
      `Missing preds: 2,570 (1%)`,
    )
    const hydrogen = format_num(per_elem_each_errors[key_1].H ?? Number.NaN)
    for (const [symbol, expected] of [
      [`He`, `Helium: n/a eV/atom`],
      [`H`, `Hydrogen: ${hydrogen} eV/atom`],
    ]) {
      const tile = doc_query(`[data-element-symbol="${symbol}"]`)
      tile.dispatchEvent(new MouseEvent(`mouseenter`))
      await tick()
      expect(heading_texts(`.table-inset strong`)).toEqual([expected])
    }
  })

  it.each([``, `?element_models=unknown&element_max=Infinity`])(
    `defaults to the top-F1 model with per-element error data: %s`,
    async (query) => {
      await mount_with_url(
        ElementErrorsPtableHeatmap,
        `http://localhost/benchmarks/discovery/tmi${query}`,
      )

      const [top_model] = models_with_errors
      // checked against raw F1 values, not the component's own sort_models call
      const f1_of = ({ metrics }: (typeof models_with_errors)[number]) =>
        metrics?.discovery?.unique_prototypes?.F1 ?? -Infinity
      const top_f1 = f1_of(top_model)
      expect(top_f1).toBeGreaterThan(0)
      for (const model of models_with_errors)
        expect(f1_of(model)).toBeLessThanOrEqual(top_f1)
      expect(selected_chips()).toEqual([top_model.model_name])
      expect(location.search).toBe(``)
    },
  )

  it(`restores ordered model selections and writes heatmap controls to the URL`, async () => {
    const models = models_with_errors.slice(-5).toReversed()
    const keys = models.map(({ model_key }) => model_key)
    await mount_with_url(
      ElementErrorsPtableHeatmap,
      `http://localhost/benchmarks/discovery/tmi?element_models=${keys[0]},unknown,${keys.join(`,`)}&element_normalized=0&element_manual_max=1&element_max=0.4`,
    )
    const chips = [...document.querySelectorAll(`ul[aria-label="selected options"] li`)]
    expect(selected_chips()).toEqual(
      models.slice(0, 4).map(({ model_name }) => model_name),
    )
    expect(query_param(`element_models`)).toBe(keys.slice(0, 4).join(`,`))
    const [manual, normalized] = document.querySelectorAll<HTMLInputElement>(
      `form input[type="checkbox"]`,
    )
    // the shared <label> names only its first control (the checkbox)
    const maximum = doc_query<HTMLInputElement>(
      `input[type="range"][aria-label="Color bar max"]`,
    )
    expect(manual.checked).toBe(true)
    expect(normalized.checked).toBe(false)
    expect(maximum.value).toBe(`0.4`)
    maximum.value = `0.5`
    maximum.dispatchEvent(new Event(`input`, { bubbles: true }))
    normalized.click()
    manual.click()
    doc_query<HTMLButtonElement>(`button`, chips[1]).click()
    await tick()
    const params = new URLSearchParams(location.search)
    expect(params.get(`element_max`)).toBe(`0.5`)
    expect(params.get(`element_models`)).toBe([keys[0], keys[2], keys[3]].join(`,`))
    expect(params.has(`element_manual_max`)).toBe(false)
    expect(params.has(`element_normalized`)).toBe(false)
  })
})
