import kappa_analysis from '#figs/kappa-103-analysis.jsonl'
import { kappa_material } from '#lib/materials.ts'
import { has_kappa_modes } from '#lib/parity/kappa-modes.ts'
import type * as KappaModes from '#lib/parity/kappa-modes.ts'
import MaterialPage from '#routes/materials/phonons/[material_id]/+page.svelte'
import { spacegroup_symbol_html } from 'matterviz/symmetry'
import { flushSync } from 'svelte'
import { format_num } from 'svelte-widgets/format'
import { describe, expect, it, vi } from 'vite-plus/test'
import { doc_query, mount, selected_chips, settle_imports } from '../index.ts'

// The plots draw on a canvas or WebGL: the test checks what the page passes them.
const plots = vi.hoisted(() => ({
  Dos: vi.fn<(anchor: Comment, props: { doses: object }) => void>(),
  PhononModeExplorer: vi.fn<(anchor: Comment, props: { phonons: object }) => void>(),
}))
vi.mock(`matterviz/spectral`, () => plots)
vi.mock(`#lib/parity/kappa-modes.ts`, async (import_original) => ({
  ...(await import_original<typeof KappaModes>()),
  build_phonon_mode_data: (modes: unknown) => modes,
  load_kappa_modes: (model_key: string) => Promise.reject(new Error(model_key)),
}))
const modes = {} as KappaModes.KappaModesMaterial

const mount_page = (material_id: string, issues?: string) => {
  const material = kappa_material(kappa_analysis, material_id)
  // Which models fail changes with their runs: set the best one's issues, clear the rest.
  if (issues !== undefined) {
    material.rows = material.rows.map((row, idx) => {
      const row_issues = idx === 0 ? issues : ``
      return { ...row, issues: row_issues, srme_censored: row_issues !== `` }
    })
  }
  const dos = { type: `phonon` as const, frequencies: [1, 2], densities: [0, 1] }
  // The last model has no DOS.
  const with_dos = material.rows.slice(0, -1).map(({ model_key }) => [model_key, dos])
  const doses = Object.fromEntries(with_dos)
  const data = { material, title: ``, description: ``, dft_dos: dos, doses, modes }
  mount(MaterialPage, { target: document.body, props: { data } })
  return material
}

describe(`material page`, () => {
  it(`compares all models and shows the DOS and band structure of the right ones`, async () => {
    const material = mount_page(`mp-1184046`)
    const { best, worst, rows } = material
    if (!best || !worst) throw new Error(`fixture material has no scored models`)
    expect(
      [...document.querySelectorAll(`tbody a`)].map((link) => link.getAttribute(`href`)),
    ).toEqual(rows.map(({ model_key }) => `/models/${model_key}`))
    // space group as HTML symbol plus number (spacegroup_symbol_html is null when unknown)
    const spg_html = spacegroup_symbol_html(material.spg_num)
    expect(spg_html).toMatch(/<sub>|<span/)
    expect(document.body.innerHTML).toContain(`${spg_html} (${material.spg_num}), `)
    // DOS defaults to the best and worst scored model, here one without a DOS
    expect(worst.model_key).toBe(rows.at(-1)?.model_key)
    expect(selected_chips(`.dos-models`)).toEqual([best.label])
    // the band structure to the best-ranked model with a modes asset, which the page holds
    const [first, second] = rows.filter(({ model_key }) => has_kappa_modes(model_key))
    await vi.waitFor(() => expect(plots.PhononModeExplorer).toHaveBeenCalled())
    expect(Object.keys(plots.Dos.mock.calls[0][1].doses)).toEqual([
      `DFT (PBE)`,
      best.label,
    ])
    expect(plots.PhononModeExplorer.mock.calls[0][1].phonons).toEqual({
      modes,
      filename: `mp-1184046-${first.model_key}`,
    })
    // Another model's modes are downloaded.
    doc_query(`section:last-of-type ul.options li:not(.selected)`).click()
    await vi.waitFor(() =>
      expect(doc_query(`[role="alert"]`).textContent).toContain(second.model_key),
    )
  })

  it.each([
    [``, false],
    [`imaginary modes`, true],
  ])(
    `hollow-marker note shown only when a model failed (%s)`,
    async (issues, has_failures) => {
      const material = mount_page(`mp-24093`, issues)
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
      const facts = doc_query(`.facts`).textContent.replaceAll(/\s+/g, ` `)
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
      const { rows, kappa_dft, n_censored, n_models } = material
      const n_within = (low: number, high: number) =>
        rows.filter(({ kappa_ratio: ratio }) => ratio && ratio >= low && ratio <= high)
          .length
      for (const fact of [
        `PBE κL (300 K) ${format_num(kappa_dft ?? Number.NaN, `.4~`)} W/mK`,
        `Within 2× · 30% · 10% of DFT κ ${n_within(0.5, 2)} · ${n_within(0.7, 1.3)} · ${n_within(0.9, 1.1)} of ${n_models} models`,
        `Failed predictions ${n_censored} of ${n_models} models`,
      ])
        expect(facts).toContain(fact)
    },
  )
})
