import DATASETS from '$pkg/datasets.yml'
import type { Dataset } from '#lib/types.ts'
import { load } from '#routes/data/(details)/+layout.server.ts'
import Layout from '#routes/data/(details)/+layout.svelte'
import MPtrjPage from '#routes/data/(details)/mptrj/+page.svelte'
import WbmPage from '#routes/data/(details)/wbm/+page.svelte'
import pkg from '#site/package.json'
import { createRawSnippet } from 'svelte'
import { describe, expect, it } from 'vite-plus/test'
import { doc_query, mount, settle_imports } from '../index.ts'

const mount_layout = (dataset: Dataset) => {
  const children = createRawSnippet(() => ({ render: () => `<b>figures</b>` }))
  mount(Layout, {
    target: document.body,
    props: { data: { dataset, title: ``, description: `` }, params: {}, children },
  })
}

describe(`Dataset Detail Page`, () => {
  it.each([
    [`MDR Phonon PBE`, `/data/(details)/[slug]`], // its description has a link
    [`ELEMENTA`, `/data/(details)/[slug]`], // 1,400 characters
    [`MPtrj`, `/data/(details)/mptrj`],
  ] as const)(
    `loads the name and a short plain-text description of %s`,
    async (key, id) => {
      const dataset = DATASETS[key]
      const params = id.endsWith(`]`) ? { slug: dataset.slug } : {}
      await expect(
        (async () => load({ params, route: { id } } as Parameters<typeof load>[0]))(),
      ).resolves.toEqual({
        dataset,
        title: dataset.name,
        description: expect.stringMatching(/^[^<>[\]]{50,340}$/),
      })
    },
  )

  it(`ends page descriptions after the first sentence, even one that ends in a quote`, () => {
    const { slug } = DATASETS[`MDR-MP PBE ω_q`]
    const route = { id: `/data/(details)/[slug]` }
    const data = load({ params: { slug }, route } as Parameters<typeof load>[0])
    expect(data).toHaveProperty(`description`, expect.stringMatching(/Potentials"\.$/))
  })

  // Cover optional metadata, versioned datasets, and minimal entries.
  it.each([
    `MP 2022`,
    `NOMAD`,
    `ELEMENTA`,
    `MPtrj`,
    `SMAX`,
    `OMol25`,
    `OCx24`,
    `COSMOSDataset`,
    `MAD-1.5`,
    `WBM`,
  ])(`renders %s dataset correctly`, (dataset_key) => {
    const dataset = DATASETS[dataset_key]
    mount_layout(dataset)

    expect(document.querySelector(`h1`)?.textContent).toBe(dataset.name)
    expect(document.querySelectorAll(`h1`)).toHaveLength(1)

    const meta_info = doc_query(`.meta-info`)
    expect(meta_info.textContent).toContain(`structures`)
    expect(meta_info.textContent?.toLowerCase()).toContain(`${dataset.access} access`)
    expect(meta_info.textContent?.toLowerCase()).not.toContain(dataset.role)
    expect(meta_info.textContent).toContain(dataset.license)
    for (const item of meta_info.children) {
      expect(item.querySelectorAll(`svg`), item.textContent).toHaveLength(1)
    }
    if (dataset.n_structures === null) {
      expect(meta_info.textContent).toContain(`Unknown number of structures`)
      expect(doc_query(`details`).textContent).toContain(
        `Experimental samples and electrodes are not atomic configurations.`,
      )
    }

    expect(doc_query(`.links`).querySelectorAll(`a`).length).toBeGreaterThan(0)
    expect(doc_query(`.description`).textContent).toMatch(/\S/)
    expect(document.querySelector(`.description p p`)).toBeNull()
    expect(
      document.querySelectorAll(
        `a[href="${pkg.repository}/blob/main/matbench_discovery/datasets.yml"]`,
      ),
    ).toHaveLength(2)
    expect(doc_query(`.dataset-figs`).textContent).toBe(`figures`)
    if (dataset_key === `ELEMENTA`) {
      const description = doc_query(`.description`)
      expect(description.textContent).toContain(
        `The full 210M-frame corpus is not public`,
      )
      expect(description.textContent).toContain(`coefficients sum to at most four`)
      expect(description.querySelector(`a`)?.getAttribute(`href`)).toBe(
        dataset.download_url,
      )
    }
  })

  // values used to be re-split on `:` after joining, truncating anything past a colon
  it.each([true, false])(`renders method parameters when present: %s`, (has_params) => {
    const dataset = DATASETS.WBM
    const params: Dataset[`params`] = {
      code: `VASP`,
      energy_cutoff: `520 eV: hard`,
      pseudopotentials: [`PBE`],
    }
    mount_layout({ ...dataset, params: has_params ? params : undefined })

    const items = [...doc_query(`.method-info`).querySelectorAll(`li`)].map((item) =>
      item.textContent?.replaceAll(/\s+/g, ` `).trim(),
    )
    // strings render unquoted, arrays are comma-joined
    expect(items).toEqual([
      `Method: DFT`,
      ...(has_params
        ? [`Code: VASP`, `Energy Cutoff: 520 eV: hard`, `Pseudopotentials: PBE`]
        : []),
    ])
  })

  it.each([
    [
      `MPtrj`,
      MPtrjPage,
      [6, 0, 0, 1],
      [`Target Distributions`, `1,580,395`, `7,944,833`, `49,295,660`, `14,223,555`],
    ],
    [
      `WBM`,
      WbmPage,
      [5, 2, 1, 3],
      [`WBM Benchmark Details`, `Downloading WBM data`, `df_wbm.shape == (256_963, 18)`],
    ],
  ])(`%s page adds its own figures`, async (_name, Page, figure_counts, texts) => {
    mount(Page, { target: document.body })
    await settle_imports()
    expect(
      [`.bar-plot`, `.sunburst`, `.scatter`, `.periodic-table`].map(
        (selector) => document.querySelectorAll(selector).length,
      ),
    ).toEqual(figure_counts)
    for (const text of texts) expect(document.body.textContent).toContain(text)
  })
})
