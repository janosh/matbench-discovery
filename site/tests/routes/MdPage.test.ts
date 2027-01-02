import { ACTIVE_MODELS } from '#lib/models.svelte.ts'
import { CMDS_CONFIG, DEFAULT_CMDS_CONFIG } from '#lib/combined-scores.svelte.ts'
import { is_finite_number } from 'matterviz/utils'
import MdPage from '#routes/benchmarks/md/+page.svelte'
import { flushSync } from 'svelte'
import { describe, expect, it, onTestFinished } from 'vite-plus/test'
import {
  doc_query,
  expect_table_url_state,
  expect_task_page_layout,
  filter_summary_badge,
  has_md_metrics,
  header_name,
  heading_texts,
  mount,
  mount_with_url,
  patch_model,
  REPRO_CASES,
  settle_imports,
} from '../index.ts'

describe(`MD Task Page`, () => {
  it(`renders page structure with filtered leaderboard and scatter`, async () => {
    mount(MdPage, { target: document.body })
    await settle_imports() // the scatter, on screen via the IntersectionObserver stub
    expect(document.querySelector(`h1`)?.textContent).toContain(
      `Molecular Dynamics Metrics`,
    )

    const table = doc_query(`section.full-bleed table`)
    expect(table.querySelectorAll(`tbody tr`)).toHaveLength(
      ACTIVE_MODELS.filter(has_md_metrics).length,
    )
    for (const { model_key, metrics } of ACTIVE_MODELS) {
      if (metrics?.md?.status === `not_available`)
        expect(table.querySelector(`a[href="/models/${model_key}"]`)).toBeNull()
    }
    const headers = [...table.querySelectorAll(`th`)].map(header_name)
    const expected = [`ΔERMSE`, `FRMSE`, `ΔADF`, `ΔvDOS`, `PMAE`, `PW1`, `CMDS`]
    for (const header of [...expected, `twall`, `t/tmin`]) {
      expect(headers, `missing column ${header}`).toContain(header)
    }
    // ΔRDF is hidden from the leaderboard (redundant with ΔvDOS/ΔADF, out of CMDS);
    // the diatomics wall-time columns must not leak onto the MD page despite
    // sharing labels with the MD ones (col visibility is keyed by unique col.key)
    expect(headers).not.toContain(`ΔRDF`)
    expect(headers).not.toContain(`Δxκ`) // κ displacement step is phonons-only
    expect(headers.filter((header) => header === `twall`)).toHaveLength(1)
    expect(headers.filter((header) => header === `t/tmin`)).toHaveLength(1)

    expect_task_page_layout(
      [`Leaderboard`, `CMDS vs twall`, `Test set: DynaMat v1.0`, `Methodology`],
      Object.keys(DEFAULT_CMDS_CONFIG).length,
    )
    expect(document.querySelector(`nav[aria-label="Task sections"]`)).toBeNull()
    const methodology = doc_query(`#methodology + p`)
    expect(table.compareDocumentPosition(methodology)).toBe(
      Node.DOCUMENT_POSITION_FOLLOWING,
    )
    expect(methodology.textContent).toContain(`same initial structures`)
    expect(doc_query(`a[href="#test-set"]`).compareDocumentPosition(table)).toBe(
      Node.DOCUMENT_POSITION_FOLLOWING,
    )

    const scatter = doc_query<HTMLDivElement>(`div.scatter`)
    expect(scatter.getAttribute(`style`)).toContain(`height: 800px`)
  })

  it(`restores URL state for scatter axes, table sort and filters`, async () => {
    await mount_with_url(
      MdPage,
      `http://localhost/benchmarks/md?x=combined_score&y=force_rmse&sort=vdos_error&train=-OMat24&heatmap=0`,
    )

    expect(heading_texts(`#model-comparison`)).toEqual([`FRMSE vs CMDS`])
    await expect_table_url_state(`ΔvDOS`, `ascending`)
    expect(filter_summary_badge(`Training data`)).toContain(`(1)`)
    // the scatter applies the table filters too (its size picker counts plotted models)
    const sized = ACTIVE_MODELS.filter(
      (model) => has_md_metrics(model) && is_finite_number(model.model_params),
    )
    const shown = sized.filter((model) => !model.training_sets.includes(`OMat24`))
    expect(shown.length).toBeLessThan(sized.length)
    expect(doc_query(`.property-picker .selected-label small`).textContent).toMatch(
      new RegExp(`\\b${shown.length}\\s+models`),
    )
  })

  it(`ranks models within run-to-run noise as tied, whatever the score weights`, () => {
    mount(MdPage, { target: document.body })
    const table = doc_query(`section.full-bleed table`)
    const headers = [...table.querySelectorAll(`th`)].map(header_name)
    const col_idx = headers.indexOf(`Rank`)
    // the heatmap columns end with the score, followed by its rank
    expect(headers.slice(col_idx - 3, col_idx + 2)).toEqual([
      `twall`,
      `t/tmin`,
      `CMDS`,
      `Rank`,
      `Params`,
    ])
    const ranks = () =>
      [...table.querySelectorAll(`tbody tr`)].map((row) => {
        const cell = doc_query(`td:nth-child(${col_idx + 1})`, row)
        const [low, high = low] = cell.textContent.trim().split(`–`).map(Number)
        return { low, high }
      })
    const default_ranks = ranks()
    for (const [idx, { low, high }] of default_ranks.entries()) {
      // rows are sorted by CMDS
      expect(low).toBeLessThanOrEqual(idx + 1)
      expect(high).toBeGreaterThanOrEqual(idx + 1)
    }
    expect(default_ranks.some(({ low, high }) => high > low)).toBe(true)

    // only the run time counts, which is the same for all runs of a model
    for (const key of [`vdos_error`, `adf_error`, `pressure_score`] as const) {
      const { weight } = CMDS_CONFIG[key]
      CMDS_CONFIG[key].weight = 0
      onTestFinished(() => {
        CMDS_CONFIG[key].weight = weight
      })
    }
    flushSync()
    const width = (rows: ReturnType<typeof ranks>) =>
      rows.reduce((total, { low, high }) => total + high - low, 0)
    expect(width(ranks())).toBeLessThan(width(default_ranks) / 10)
  })

  it(`shows a Reproducible status column last`, () => {
    const model = ACTIVE_MODELS.find(has_md_metrics)
    if (!model) throw new Error(`No model with MD metrics`)
    const md = { ...model.metrics?.md, reproducibility: REPRO_CASES.drifted }
    patch_model(model, { metrics: { ...model.metrics, md } })
    mount(MdPage, { target: document.body })

    const headers = [...document.querySelectorAll(`section.full-bleed thead th`)]
    expect(header_name(headers.at(-1) ?? document.body)).toBe(`Reproducible`)
    const row = doc_query(`section.full-bleed a[href="/models/${model.model_key}"]`)
    expect(row.closest(`tr`)?.querySelector(`td:last-child`)?.textContent?.trim()).toBe(
      `Drifted`,
    )
  })
})
