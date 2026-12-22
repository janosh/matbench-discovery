import { format_num } from 'svelte-widgets/format'
import { ACTIVE_MODELS } from '#lib/models.svelte.ts'
import { ALL_METRICS } from '#lib/labels.ts'
import { label_data_path, sort_models } from '#lib/metrics.ts'
import ElementErrorsPtableHeatmap from '#routes/benchmarks/discovery/tmi/ElementErrorsPtableHeatmap.svelte'
import { per_element_each_errors as per_elem_each_errors } from '#lib/per-element-errors.ts'
import { describe, expect, it } from 'vite-plus/test'
import { tick } from 'svelte'
import { doc_query, mount_with_url, query_param, selected_chips } from '../index.ts'

// best discovery F1 first, matching the model picker's order
const models_with_errors = sort_models(
  ACTIVE_MODELS.filter(({ model_key }) => model_key in per_elem_each_errors),
  label_data_path(ALL_METRICS.F1),
  `desc`,
)

describe(`ElementErrorsPtableHeatmap`, () => {
  it.each([
    [`alchembert`, false],
    [`alchembert`, true],
    [`alchembert,chgnet-0.3.0`, false],
    [`alchembert,chgnet-0.3.0`, true],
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
      expect(
        [...inset.querySelectorAll(`b`)].map((value) => value.textContent),
      ).toStrictEqual(keys.split(`,`).map(() => `n/a`))
      expect(helium.querySelector(`.value`)).toBeNull()
      expect(helium.style.backgroundColor).toBe(`var(--ptable-missing-bg)`)
      expect(doc_query(`small`, inset).textContent).toBe(
        normalized ? `normalized` : `eV/atom`,
      )

      doc_query(`[data-element-symbol="H"]`).dispatchEvent(new MouseEvent(`mouseenter`))
      await tick()
      const std = normalized
        ? (per_elem_each_errors[`Test set standard deviation`].H ?? NaN)
        : 1
      expect(
        [...inset.querySelectorAll(`b`)].map((value) => value.textContent),
      ).toStrictEqual(
        keys
          .split(`,`)
          .map((key) => format_num((per_elem_each_errors[key].H ?? NaN) / std)),
      )
    },
  )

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
      expect(selected_chips()).toStrictEqual([top_model.model_name])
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
    expect(selected_chips()).toStrictEqual(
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
