import kappa_analysis from '#figs/kappa-103-analysis.jsonl'
import { kappa_material } from '#lib/materials.ts'
import { has_kappa_modes } from '#lib/parity/kappa-modes.ts'
import type * as KappaModes from '#lib/parity/kappa-modes.ts'
import type * as KappaParity from '#lib/parity/kappa-parity.ts'
import { has_kappa_parity_model } from '#lib/parity/kappa-parity.ts'
import MaterialPage from '#routes/materials/phonons/[material_id]/+page.svelte'
import { spacegroup_symbol_html } from 'matterviz/symmetry'
import { flushSync } from 'svelte'
import { describe, expect, it, vi } from 'vite-plus/test'
import {
  doc_query,
  heading_texts,
  mount,
  selected_chips,
  settle_imports,
} from '../index.ts'

// asset loads never settle: the test checks what the page requests, not the plots
const { loads, pending } = vi.hoisted(() => ({
  loads: { parity: [] as string[], modes: [] as string[] },
  pending: () => new Promise<never>(() => {}),
}))
vi.mock(`#lib/parity/kappa-parity.ts`, async (import_original) => ({
  ...(await import_original<typeof KappaParity>()),
  load_kappa_parity_base: pending,
  load_kappa_parity_model: (model_key: string) => {
    loads.parity.push(model_key)
    return pending()
  },
}))
vi.mock(`#lib/parity/kappa-modes.ts`, async (import_original) => ({
  ...(await import_original<typeof KappaModes>()),
  load_kappa_modes: (model_key: string) => {
    loads.modes.push(model_key)
    return pending()
  },
}))

describe(`material page`, () => {
  it(`compares all models and loads the DOS and band structure of the right ones`, () => {
    const material = kappa_material(kappa_analysis, `mp-1184046`)
    const { best, worst, rows } = material
    if (!best || !worst) throw new Error(`fixture material has no scored models`)
    mount(MaterialPage, {
      target: document.body,
      props: { data: { material, title: `` } },
    })

    expect(document.querySelectorAll(`tbody tr`)).toHaveLength(rows.length)
    // space group as HTML symbol plus number (spacegroup_symbol_html is null when unknown)
    const spg_html = spacegroup_symbol_html(material.spg_num)
    expect(spg_html).toMatch(/<sub>|<span/)
    expect(document.body.innerHTML).toContain(`${spg_html} (${material.spg_num}), `)
    expect(heading_texts()).not.toContain(`PBE reference structure`)
    // DOS defaults to the best and worst scored model that has a parity asset
    const dos_defaults = [best, worst]
      .filter(({ model_key }) => has_kappa_parity_model(model_key))
      .map(({ label }) => label)
    expect(selected_chips(`.dos-models`)).toEqual(dos_defaults)
    expect(loads.parity).toEqual([best, worst].map(({ model_key }) => model_key))
    // the band structure loads up front, for the best-ranked model with a modes asset
    const first_with_modes = rows.find(({ model_key }) => has_kappa_modes(model_key))
    expect(loads.modes).toEqual([first_with_modes?.model_key])
  })

  it.each([
    [`mp-1184046`, false],
    [`mp-24093`, true],
  ])(
    `%s: hollow-marker note shown only when a model failed (%s)`,
    async (material_id, has_failures) => {
      const material = kappa_material(kappa_analysis, material_id)
      mount(MaterialPage, {
        target: document.body,
        props: { data: { material, title: `` } },
      })
      expect(doc_query(`tbody`).textContent?.includes(`imaginary modes`)).toBe(
        has_failures,
      )
      // the censored-marker note only when such markers exist
      expect(document.body.textContent?.includes(`Hollow red markers`)).toBe(has_failures)
      // prev/next navigation sits below the content, not above the title
      expect(document.querySelector(`section ~ .material-nav`)).not.toBeNull()
      const nav_hrefs = [...document.querySelectorAll(`.material-nav a`)].map((link) =>
        link.getAttribute(`href`),
      )
      expect(nav_hrefs).toContain(`/materials/phonons`)
      expect(nav_hrefs.every((href) => href?.startsWith(`/materials/phonons`))).toBe(true)
      expect(
        document.querySelector(`.material-nav ~ section, .material-nav ~ h1`),
      ).toBeNull()
      expect(document.body.textContent).not.toContain(`Materials Project`)
      const facts = document.querySelector(`.facts`)?.textContent ?? ``
      expect(facts).toContain(`#${material.median_srme_rank}/${material.n_ranked}`)
      // the rank explains itself on an info icon, not on the rank text
      flushSync() // run the tooltip attachments
      const rank_icon = doc_query(`.facts dd [aria-label="About this rank"]`)
      expect(rank_icon).toBeInstanceOf(HTMLButtonElement)
      expect(rank_icon.previousElementSibling?.hasAttribute(`title`)).toBe(false)
      rank_icon.focus()
      await settle_imports() // tooltips load on first use
      const tooltip_id = rank_icon.getAttribute(`aria-describedby`)
      expect(doc_query(`[role="tooltip"]#${tooltip_id}`).textContent).toContain(
        `Rank among all materials`,
      )
      expect(facts).toMatch(/Within 2× · 30% · 10% of DFT κ\s*\d+ · \d+ · \d+/)
    },
  )
})
