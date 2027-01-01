import { format_num } from 'svelte-widgets/format'
import cum_pr from '#figs/cumulative-precision-recall.jsonl'
import { find_model } from '#lib/models.svelte.ts'
import DiscoveryDiagnostics from '#lib/model/DiscoveryDiagnostics.svelte'
import ElementErrorsPtableHeatmap from '#routes/benchmarks/discovery/ElementErrorsPtableHeatmap.svelte'
import { per_element_each_errors as per_elem_each_errors } from '#lib/per-element-errors.ts'
import { describe, expect, it } from 'vite-plus/test'
import { tick } from 'svelte'
import { doc_query, heading_texts, mount_with_url } from '../index.ts'

const [key_1, key_2] = cum_pr.models
  .map(({ model_key }) => model_key)
  .filter((model_key) => per_elem_each_errors[model_key].He === null)
const mount_heatmap = (keys: string[], query = ``) =>
  mount_with_url(
    ElementErrorsPtableHeatmap,
    `http://localhost/benchmarks/discovery${query}`,
    {
      props: {
        models: cum_pr.models.filter(({ model_key }) => keys.includes(model_key)),
      },
    },
  )

describe(`ElementErrorsPtableHeatmap`, () => {
  it.each([
    [[key_1], false],
    [[key_1], true],
    [[key_1, key_2], false],
    [[key_1, key_2], true],
  ])(
    `distinguishes missing errors and units for %s, normalized=%s`,
    async (keys, normalized) => {
      await mount_heatmap(keys, `?element_normalized=${Number(normalized)}`)
      const helium = doc_query(`[data-element-symbol="He"]`)
      helium.dispatchEvent(new MouseEvent(`mouseenter`))
      await tick()
      const inset = doc_query(`.model-errors`)
      expect(inset.textContent).toContain(`Helium:`)
      expect([...inset.querySelectorAll(`b`)].map((value) => value.textContent)).toEqual(
        keys.map(() => `n/a`),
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
        keys.map((key) => format_num((per_elem_each_errors[key].H ?? Number.NaN) / std)),
      )
    },
  )

  it.each([2, 3, 4])(
    `lines split the tiles of elements with errors between %i models`,
    async (n_models) => {
      await mount_heatmap(
        cum_pr.models.slice(-n_models).map(({ model_key }) => model_key),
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

  it(`reads the heatmap controls from the URL and writes them back`, async () => {
    await mount_heatmap(
      [key_1],
      `?element_normalized=0&element_manual_max=1&element_max=0.4`,
    )
    const [manual, normalized] = document.querySelectorAll<HTMLInputElement>(
      `form input[type="checkbox"]`,
    )
    // the shared <label> names only its first control (the checkbox)
    const maximum = doc_query<HTMLInputElement>(
      `input[type="range"][aria-label="Color bar max"]`,
    )
    expect([manual.checked, normalized.checked, maximum.value]).toEqual([
      true,
      false,
      `0.4`,
    ])
    maximum.value = `0.5`
    maximum.dispatchEvent(new Event(`input`, { bubbles: true }))
    normalized.click()
    manual.click()
    await tick()
    expect(location.search).toBe(`?element_max=0.5`)
  })

  it(`ignores a maximum outside the slider's range`, async () => {
    await mount_heatmap([key_1], `?element_max=Infinity`)
    expect(location.search).toBe(``)
  })
})
