import { goto } from '$app/navigation'
import DATASETS from '$pkg/datasets.yml'
import { MODELS, score_weight_records } from '#lib/models.svelte.ts'
import {
  calculate_cds,
  CDS_CONFIG,
  CMDS_CONFIG,
  CPS_CONFIG,
  DEFAULT_CPS_CONFIG,
} from '#lib/combined-scores.svelte.ts'
import { comparison } from '#lib/model-comparison.svelte.ts'
import { RANKED_METRICS } from '#lib/rankings.ts'
import Layout from '#routes/+layout.svelte'
import pkg from '#site/package.json'
import app_html from '#site/src/app.html?raw'
import { page } from '$app/state'
import { existsSync } from 'node:fs'
import { createRawSnippet, tick } from 'svelte'
import { theme_init_script } from 'svelte-widgets/theme'
import { expect, it, onTestFinished, vi } from 'vite-plus/test'
import {
  doc_query,
  mount_with_url,
  navigate,
  query_param,
  reset_comparison,
  settle_imports,
} from '../index.ts'

it(`titles and describes a page from its load data and previews it with an absolute image URL`, async () => {
  page.data = { title: `mp-1000 BaTe • Phonon materials`, description: `About BaTe` }
  onTestFinished(() => void (page.data = {}))
  await mount_with_url(Layout, `http://localhost/materials/phonons/mp-1000?model=chgnet`)
  expect(document.title).toBe(`mp-1000 BaTe • Phonon materials • Matbench Discovery`)
  for (const meta of [`name="description"`, `property="og:description"`])
    expect(doc_query(`meta[${meta}]`, document.head).getAttribute(`content`)).toBe(
      `About BaTe`,
    )
  // search engines fold all filter and selection URLs of a page into one
  expect(doc_query(`link[rel="canonical"]`, document.head).getAttribute(`href`)).toBe(
    `${pkg.homepage}/materials/phonons/mp-1000`,
  )
  // crawlers don't resolve relative image URLs and most don't render SVGs
  const image_url = /property="og:image"\s+content="(?<url>[^"]+)"/.exec(app_html)?.groups
    ?.url
  expect(image_url).toMatch(new RegExp(`^${pkg.homepage}/.+\\.png$`))
  const image_path = image_url?.replace(pkg.homepage, `${process.cwd()}/static`) ?? ``
  expect(existsSync(image_path), image_path).toBe(true)
})

// the dev server has no Pagefind index (vite.config.ts builds it), so search must cope
vi.mock(`$app/env`, () => ({ building: false, dev: true }))

it.each([false, true])(
  `reveals main hidden by app.html on query-param loads (ModelTools fails to load: %s)`,
  async (fails) => {
    if (fails)
      vi.doMock(`#lib/ModelTools.svelte`, () => Promise.reject(new Error(`offline`)))
    const root = document.documentElement
    root.classList.add(`url-pending`) // set by app.html's inline script
    onTestFinished(() => {
      vi.doUnmock(`#lib/ModelTools.svelte`)
      root.classList.remove(`url-pending`)
    })
    await mount_with_url(Layout, `http://localhost/?openness=S`) // fires the enter navigation
    await vi.waitFor(() => expect(root.classList.contains(`url-pending`)).toBe(false))
    const alert = document.querySelector(`[role="alert"]`)?.textContent ?? ``
    expect(alert.includes(`Could not load search and model comparison`)).toBe(fails)
  },
)

it.each([
  ...RANKED_METRICS.map(({ rank_href }) => rank_href),
  `/models?columns=F1`,
  `/models/${MODELS[0].model_key}`,
  `/contribute?cps_weights=1,0,0`,
  `/contribute`,
])(`loads model data on %s only if the page or its URL uses it`, async (route) => {
  onTestFinished(reset_comparison)
  onTestFinished(() => void Object.assign(CPS_CONFIG.RMSD, DEFAULT_CPS_CONFIG.RMSD))
  // changes made before the code has loaded last
  comparison.open_with(MODELS[0].model_key)
  CPS_CONFIG.RMSD.weight = 0
  await mount_with_url(Layout, `http://localhost${route}`)
  await settle_imports()
  expect(CPS_CONFIG.RMSD.weight).toBe(0)
  const dialog = document.querySelector(`dialog[aria-label="Model comparison"]`)
  expect(dialog !== null).toBe(route !== `/contribute`)
})

it(`restores and shares every score's weights on model, task and comparison routes`, async () => {
  onTestFinished(reset_comparison)
  const model = MODELS.find(
    ({ metrics }) =>
      metrics?.discovery?.unique_prototypes?.F1 != null &&
      metrics.md?.vdos_error != null &&
      metrics.diatomics?.cost?.run_time_sec != null,
  )
  if (!model?.metrics?.md || !model.metrics.diatomics)
    throw new Error(`No model covers the combined scores`)
  const custom_query = `cps_weights=1,0,0&cmds_weights=1,0,0,0&cds_weights=0,0,1,0`
  await mount_with_url(
    Layout,
    `http://localhost/models/${model.model_key}?${custom_query}`,
  )
  const expected_weights = {
    CPS: { F1: 1, κ_SRME: 0, RMSD: 0 },
    CMDS: { vdos_error: 1, adf_error: 0, run_time_sec: 0, pressure_score: 0 },
    CDS: { accuracy: 0, geometry: 0, speed: 1, physicality: 0 },
  }
  for (const route of [
    `/models/${model.model_key}`,
    `/benchmarks/md`,
    `/benchmarks/diatomics`,
    `/`,
  ]) {
    await navigate(`${route}?${custom_query}&compare=${model.model_key}`)
    expect(score_weight_records()).toEqual(expected_weights)
    expect(model.CPS).toBe(model.metrics.discovery?.unique_prototypes?.F1)
    expect(model.metrics.md.combined_score).toBe(
      Math.max(0, 1 - (model.metrics.md.vdos_error ?? Number.NaN) / 100),
    )
    const { diatomics } = model.metrics
    expect(diatomics.combined_score).toBe(
      calculate_cds(
        { ...diatomics, run_time_sec: diatomics.cost?.run_time_sec },
        CDS_CONFIG,
      ),
    )
    expect(query_param(`cps_weights`)).toBe(`1,0,0`)
    expect(query_param(`cmds_weights`)).toBe(`1,0,0,0`)
    expect(query_param(`cds_weights`)).toBe(`0,0,1,0`)
  }
  // Weight edits persist even when the active route has no weight-adjustment chart.
  await navigate(`/models/${model.model_key}?${custom_query}`)
  CPS_CONFIG.F1.weight = 0.12345678901234566
  CPS_CONFIG.RMSD.weight = 1 - CPS_CONFIG.F1.weight
  await tick()
  expect(query_param(`cps_weights`)).toBe(`0.12345678901234566,0,0.8765432109876543`)
  const copied_weights = score_weight_records()
  copied_weights.CMDS.vdos_error = 0
  expect(CMDS_CONFIG.vdos_error.weight).toBe(1)

  const DEFAULT_CPS = Object.fromEntries(
    Object.entries(DEFAULT_CPS_CONFIG).map(([key, { weight }]) => [key, weight]),
  )
  // A malformed param resets only its own score rather than interpreting it.
  await navigate(`/benchmarks/diatomics?cps_weights=invalid&cmds_weights=1,0,0,0`)
  expect(query_param(`cps_weights`)).toBeNull()
  expect(query_param(`cmds_weights`)).toBe(`1,0,0,0`)
  // In-app links omitting the params (nav bar: /models -> Home) keep the custom weights,
  // like `compare` (Kit's fresh page.state then re-runs the URL write-back).
  for (const route of [`/models`, `/`]) {
    await navigate(route)
    expect(score_weight_records()).toEqual({ ...expected_weights, CPS: DEFAULT_CPS })
  }
  // Back/forward (or entering) to a URL without params restores the defaults.
  await navigate(`/`, `popstate`)
  expect(location.search).toBe(``)
})

it(`loads comparison on demand and retains its controls between openings`, async () => {
  await reset_comparison()
  onTestFinished(reset_comparison)
  await mount_with_url(Layout, `http://localhost/`)
  expect(
    doc_query(`footer a[href="${pkg.repository}/blob/main/license"]`).textContent,
  ).toBe(`2022`)
  // the desktop ToC's hide_on_intersect targets this id so it never overlaps the footer
  expect(doc_query(`#site-footer`).tagName).toBe(`FOOTER`)
  expect(document.querySelector(`dialog[aria-label="Model comparison"]`)).toBeNull()
  comparison.open_with(MODELS[0].model_key)
  const dialog = await vi.waitFor(() =>
    doc_query<HTMLDialogElement>(`dialog[aria-label="Model comparison"]`),
  )
  const select = doc_query<HTMLSelectElement>(`select`, dialog)
  select.value = `added`
  select.dispatchEvent(new Event(`change`, { bubbles: true }))
  comparison.open = false
  await tick()
  comparison.open = true
  await tick()
  expect(
    doc_query<HTMLSelectElement>(`dialog[aria-label="Model comparison"] select`).value,
  ).toBe(`added`)
})

it.each([`/data`, `/benchmarks/diatomics`])(
  `shows the table of contents only with enough section headings on %s`,
  async (route) => {
    await mount_with_url(Layout, `http://localhost${route}`, {
      props: {
        children: createRawSnippet(() => ({
          render: () =>
            `<section><h1>Overview</h1><h2>First</h2><h2>Second</h2>${route === `/benchmarks/diatomics` ? `<h2>Third</h2>` : ``}</section>`,
        })),
      },
    })
    await vi.waitFor(() => {
      expect(document.querySelector(`.toc button`) !== null).toBe(route !== `/data`)
    })
    // the layout ships the pre-paint theme script (SSR places it in <head>)
    expect(document.head.innerHTML).toContain(theme_init_script)
    // /data has no command-menu entry, so its title is derived from the URL like the menu does
    expect(document.title).toBe(
      `${{ '/data': `Data`, '/benchmarks/diatomics': `Diatomics` }[route]} • Matbench Discovery`,
    )
    if (route === `/data`) return

    expect(doc_query(`.toc`).style.zIndex).toBe(`1`)
    doc_query<HTMLButtonElement>(`.toc button`).click()
    await tick()
    expect(
      [...document.querySelectorAll(`.toc nav a`)].map((link) => link.textContent),
    ).toEqual([`First`, `Second`, `Third`])
    // jsdom renders the mobile TOC: no title margin, nav raised above page content
    const { fontSize, zIndex } = doc_query(`.toc nav`).style
    expect([fontSize, zIndex]).toEqual([`7pt`, `10`])
    expect(doc_query(`.toc-title`).style.margin).toBe(``)
  },
)

const open_search = () =>
  doc_query(`button[aria-label="Search models, datasets, and pages"]`).click()

// open the ⌘K menu, type a query and return the option with this label
const menu_option = async (query: string, label: string, open = open_search) => {
  open()
  await settle_imports() // the menu loads on first use
  const menu = doc_query(`dialog[aria-label="Site search"]`)
  const input = doc_query<HTMLInputElement>(`input`, menu)
  input.value = query
  input.dispatchEvent(new Event(`input`, { bubbles: true }))
  await tick()
  const option = [...menu.querySelectorAll<HTMLElement>(`li[role="option"]`)].find(
    (element) => element.querySelector(`.cmd-label`)?.textContent?.trim() === label,
  )
  if (!option) throw new Error(`No command menu option ${label} for ${query}`)
  return option
}
const press_k = (modifier: KeyboardEventInit) => {
  window.dispatchEvent(
    new KeyboardEvent(`keydown`, { key: `k`, bubbles: true, ...modifier }),
  )
}

it.each([
  [`/`, [`/`], `Home`, `/`],
  [`/benchmarks`, [`/benchmarks`], `Benchmarks`, `Benchmarks`],
  [
    `/benchmarks/discovery/tmi`,
    [`/benchmarks/discovery`],
    `Discovery diagnostics`,
    `/benchmarks/discovery/tmi`,
  ],
  [
    `/benchmarks/diatomics/tmi`,
    [`/benchmarks/diatomics`],
    `Diatomic DFT reference spin states`,
    `spin states`,
  ],
  [`/data/sets`, [`/data/sets`], `Datasets`, `/data/sets`],
  [`/data/tmi`, [], `WBM chemical diversity`, `chemical diversity`],
  [
    `/models/${MODELS[0].model_key}`,
    [`/models`],
    MODELS[0].model_name,
    MODELS[0].model_key,
  ],
  [`/data/${DATASETS.WBM.slug}`, [], DATASETS.WBM.name, `WBM`],
] as const)(
  `labels the active navigation and opens %s from the command menu`,
  async (route, active_hrefs, label, query) => {
    // model and dataset pages are named by their load data
    if (route.startsWith(`/models/`) || label === DATASETS.WBM.name)
      page.data = { title: label }
    onTestFinished(() => void (page.data = {}))
    await mount_with_url(Layout, `http://localhost${route}`)
    // titles use the readable page label, not the raw URL path
    expect(document.title).toBe(
      route === `/` ? `Matbench Discovery` : `${label} • Matbench Discovery`,
    )
    // link previews name the page they point to
    const preview = (property: string) =>
      doc_query(`meta[property="og:${property}"]`, document.head).getAttribute(`content`)
    expect(preview(`title`)).toBe(document.title)
    expect(preview(`url`)).toBe(`${pkg.homepage}${route}`)
    expect(
      [...document.querySelectorAll(`nav[data-nav] a`)].map((link) =>
        link.getAttribute(`href`),
      ),
    ).toEqual([
      `/`,
      `/benchmarks`,
      ...[`diatomics`, `discovery`, `geo-opt`, `md`, `phonons`].map(
        (task) => `/benchmarks/${task}`,
      ),
      `/models`,
      `/contribute`,
      `/data/sets`,
      pkg.paper,
    ])
    // only page content enters the Pagefind full-text index, not nav or footer links
    expect(document.querySelectorAll(`[data-pagefind-body]`)).toHaveLength(1)
    expect(doc_query(`main[data-pagefind-body]`)).toBeInstanceOf(HTMLElement)
    expect(doc_query(`nav a[href="/benchmarks"]`).textContent).toContain(`Benchmarks`)
    expect(doc_query(`nav a[href="/data/sets"]`).textContent).toContain(`Datasets`)
    expect(
      [...document.querySelectorAll(`nav[data-nav] a[aria-current="page"]`)].map((link) =>
        link.getAttribute(`href`),
      ),
    ).toEqual(active_hrefs)
    const option = await menu_option(
      query,
      label,
      route === `/` ? () => press_k({ ctrlKey: true }) : open_search,
    )
    // dev has no Pagefind index: its search must come back empty, not as a load error
    await new Promise((resolve) => {
      setTimeout(resolve, 300)
    }) // past the 120 ms debounce
    expect(
      document.querySelector(`dialog[aria-label="Site search"] [role="alert"]`),
    ).toBeNull()
    option.click()
    await tick()
    expect(goto).toHaveBeenLastCalledWith(route)
  },
)

it.each([
  [`dark`, `Dark mode`, `dark`],
  [`light`, `Light mode`, `light`],
  [`auto`, `Auto mode (follow system)`, `system`],
  [`night`, `Dark mode`, `dark`],
])(
  `switches the color mode when the command menu query is %s`,
  async (query, label, mode) => {
    await mount_with_url(Layout, `http://localhost/`)
    ;(await menu_option(query, label)).click()
    await tick()
    expect(document.documentElement.dataset.themeMode).toBe(mode)
    expect(localStorage.getItem(`theme`)).toBe(mode)
  },
)

it.each([
  [`search button`, open_search],
  [`⌘K`, () => press_k({ metaKey: true })],
])(`closes the mobile nav menu when search opens via the %s`, async (_desc, open) => {
  await mount_with_url(Layout, `http://localhost/`)
  const burger = doc_query(`button.burger`)
  burger.click()
  await tick()
  expect(burger.getAttribute(`aria-expanded`)).toBe(`true`)
  open()
  await settle_imports()
  const search = doc_query<HTMLDialogElement>(`dialog[aria-label="Site search"]`)
  expect([burger.getAttribute(`aria-expanded`), search.open]).toEqual([`false`, true])
})

it(`offers selection commands in the command menu, disabled with nothing selected`, async () => {
  await mount_with_url(Layout, `http://localhost/`)
  const [compare, clear] = [`Compare selected models`, `Clear model selection`]
  expect((await menu_option(`compare`, compare)).className).toContain(`disabled`)
  expect((await menu_option(`deselect`, clear)).className).toContain(`disabled`)
  comparison.set([MODELS[0].model_key, MODELS[1].model_key])
  await tick()
  const compare_option = await menu_option(`compare`, compare)
  expect(compare_option.className).not.toContain(`disabled`)
  expect(compare_option.querySelector(`.cmd-badge`)?.textContent).toBe(`2`)
  ;(await menu_option(`deselect`, clear)).click()
  await tick()
  expect(comparison.keys.size).toBe(0)
})
