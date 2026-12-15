import MODELING_TASKS from '$pkg/modeling-tasks.yml'
import BenchmarksPage from '#routes/benchmarks/+page.svelte'
import { handle } from '#site/src/hooks.server.ts'
import { describe, expect, it, vi } from 'vite-plus/test'
import { doc_query, mount } from '../index.ts'

describe(`Benchmarks Page`, () => {
  it.each([``, `?cps_weights=1,0,0`])(
    `redirects /tasks%s in the server handler with HTTP 307`,
    async (suffix) => {
      const resolve = vi.fn()
      await expect(
        handle({
          event: {
            url: new URL(`http://localhost/tasks${suffix}`),
          } as Parameters<typeof handle>[0][`event`],
          resolve,
        }),
      ).rejects.toMatchObject({
        status: 307,
        location: `/benchmarks${suffix}`,
      })
      expect(resolve).not.toHaveBeenCalled()
    },
  )

  it(`merges tasks and datasets with distinct links to results and test sets`, () => {
    mount(BenchmarksPage, { target: document.body })

    expect(doc_query(`h1`).textContent).toBe(`Benchmarks`)
    const cards = [
      ...document.querySelectorAll<HTMLAnchorElement>(`.benchmark-grid h2 a`),
    ]
    // CPS has no dedicated page
    const expected = [`discovery`, `geo_opt`, `phonons`, `md`, `diatomics`] as const
    expect(cards.map((card) => card.getAttribute(`href`))).toEqual(
      expected.map((key) => `/benchmarks/${key.replaceAll(`_`, `-`)}`),
    )
    expect(cards.map((card) => card.textContent?.trim())).toEqual(
      expected.map((key) => MODELING_TASKS[key].label),
    )
    expect(document.querySelectorAll(`.benchmark-grid .periodic-table`)).toHaveLength(5)
    // the dataset's paper, or its provenance page if it has none
    expect(
      [...document.querySelectorAll(`.benchmark-grid strong + a`)].map((link) => [
        link.getAttribute(`aria-label`),
        link.getAttribute(`href`),
      ]),
    ).toEqual([
      [
        `WBM: Paper by Wang, Botti, and Marques`,
        `https://doi.org/10.1038/s41524-020-00481-6`,
      ],
      [
        `WBM: Paper by Wang, Botti, and Marques`,
        `https://doi.org/10.1038/s41524-020-00481-6`,
      ],
      [
        `PhononDB PBE: Paper by Togo, Chaput, and Tanaka`,
        `https://doi.org/10.1103/PhysRevB.91.094306`,
      ],
      [`DynaMat v1.0: Paper by Gawkowski et al.`, `https://arxiv.org/abs/2607.03433`],
      [
        `Diatomic curves: Reference provenance`,
        `https://github.com/janosh/matbench-discovery/blob/main/site/src/lib/diatomics-dft.readme.md`,
      ],
    ])
    expect(document.querySelector(`.data-files-list`)).not.toBeNull()
    expect(document.querySelector(`a[href="/data/sets"]`)).not.toBeNull()
    for (const [idx, key] of expected.entries()) {
      const card = doc_query(
        `article:nth-child(${idx + 1})`,
        doc_query(`.benchmark-grid`),
      )
      // tile counts, styling and color bars are covered by the TestSet tests in DataPage
      expect(card.querySelector(`h2 + figure .periodic-table`)).not.toBeNull()
      expect(card.textContent).toContain(MODELING_TASKS[key].description)
      expect(cards[idx].querySelector(`svg`)).not.toBeNull()
      expect(
        card.querySelector(`a[href="/benchmarks/${key.replaceAll(`_`, `-`)}#test-set"]`),
      ).not.toBeNull()
    }
  })
})
