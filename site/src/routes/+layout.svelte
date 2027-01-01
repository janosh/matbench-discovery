<script lang="ts">
  import { afterNavigate } from '$app/navigation'
  import { page } from '$app/state'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { slug_to_title } from 'svelte-widgets/utils'
  import CopyButton from 'svelte-widgets/CopyButton.svelte'
  import Footer from 'svelte-widgets/Footer.svelte'
  import GitHubCorner from 'svelte-widgets/GitHubCorner.svelte'
  import Icon from 'svelte-widgets/Icon.svelte'
  import Nav from 'svelte-widgets/Nav.svelte'
  import ThemeScript from 'svelte-widgets/ThemeScript.svelte'
  import ThemeToggle from 'svelte-widgets/ThemeToggle.svelte'
  import Toc from 'svelte-widgets/Toc.svelte'
  import type { FooterLink } from 'svelte-widgets'
  import { run_hotkeys } from 'svelte-widgets/shortcuts'
  import { Email, GitHub, History, RSS, Search } from 'svelte-widgets/icons'
  import MODELING_TASKS from '$pkg/modeling-tasks.yml'
  import pkg from '#site/package.json'
  import { tick, type Snippet } from 'svelte'
  import { heading_anchors } from 'svelte-widgets/heading-anchors'
  // MathML from markdown math, styled with the system math font
  // oxlint-disable-next-line no-unassigned-import
  import 'temml/dist/Temml-Local.css'
  // oxlint-disable-next-line no-unassigned-import
  import '../app.css'

  let { children }: { children?: Snippet } = $props()
  let toc_desktop = $state(true)
  let search_open = $state(false)
  let nav_open = $state(false) // the mobile menu
  let tools = $state.raw<Promise<typeof import('#lib/ModelTools.svelte')>>()
  const load_tools = () => void (tools ??= import(`#lib/ModelTools.svelte`))
  // search (button or ⌘K) closes the mobile menu, else it stays open behind the dialog
  $effect(() => {
    if (!search_open) return
    nav_open = false
    load_tools()
  })
  // records navigations for components that bind URL params only after them, e.g. ModelTools
  bind_url_params(
    () => {},
    () => [],
  )
  const score_routes = /^\/(?:models(?:\/.+)?|benchmarks\/[^/]+)?$/
  afterNavigate(() => {
    if (location.search || score_routes.test(location.pathname)) load_tools()
    // Reveal the content hidden by app.html on loads with query params, once all URL reads
    // have rendered (tick), so no frame shows unfiltered content.
    void Promise.allSettled([tools])
      .then(tick)
      .then(() => document.documentElement.classList.remove(`url-pending`))
  })
  // `100vw` includes a classic (non-overlay) scrollbar, so app.css's full-bleed sections, sized to
  // `--page-width`, would overhang the page by it and scroll horizontally: measure it instead
  $effect(() => {
    const root = document.documentElement
    const measure = () =>
      root.style.setProperty(
        `--scrollbar-width`,
        `${window.innerWidth - root.clientWidth}px`,
      )
    measure()
    const observer = new ResizeObserver(measure)
    observer.observe(root)
    return () => observer.disconnect()
  })

  const footer_links: FooterLink[] = [
    { href: `${pkg.repository}/issues`, label: `Issues`, icon: GitHub },
    {
      href: `mailto:janosh.riebesell@gmail.com?subject=Matbench Discovery`,
      label: `Contact`,
      icon: Email,
    },
    { href: `/changelog`, label: `Changelog`, icon: History },
    {
      href: `/rss.xml`,
      label: `RSS`,
      icon: RSS,
      title: `Be notified of new model submissions`,
    },
  ]

  // show full task titles from modeling-tasks.yml instead of capitalized URL slugs
  const task_links = Object.entries(MODELING_TASKS)
    .filter(([key]) => key !== `cps`)
    .map(([key, task]) => ({
      href: `/benchmarks/${key.replaceAll(`_`, `-`)}`,
      label: task.label,
    }))
    .toSorted((first_link, second_link) =>
      first_link.href.localeCompare(second_link.href),
    )
  const nav_links = [
    { href: `/`, label: `Home` },
    { href: `/benchmarks`, label: `Benchmarks`, children: task_links },
    { href: `/models`, label: `Models` },
    { href: `/contribute`, label: `Contribute` },
    { href: `/data/sets`, label: `Datasets` },
    { href: pkg.paper, label: `Paper` },
  ]

  let url = $derived(page.url.pathname)
  const heading_selector = `main :is(h2, h3, h4)`
  const base_description = `Matbench Discovery - ${pkg.description}`
  const descriptions: Record<string, string> = {
    '/': base_description,
    '/data/sets': `Explore datasets, access terms, licenses, and model training data.`,
    '/data/tmi': `Additional chemical-diversity analysis of the WBM test set.`,
    '/contribute': `Steps for contributing a new model to the benchmark.`,
    '/models': `Details on each model sortable by metrics.`,
    '/materials/geo-opt': `Compare the relaxed structures of all active models with DFT, material by material.`,
    '/benchmarks': `Benchmark tasks, test sets, reference data, and model results for ML force fields.`,
    '/benchmarks/discovery': `Metrics and analysis of crystal stability prediction on the WBM test set.`,
    '/benchmarks/discovery/tmi': `Detailed diagnostics for the crystal discovery task.`,
    '/benchmarks/diatomics': `Metrics and analysis of predicting diatomic energies.`,
    '/benchmarks/phonons': `Metrics and analysis of predicting phonon modes and frequencies.`,
    '/benchmarks/geo-opt': `Metrics and analysis of predicting ground state geometries.`,
    '/benchmarks/md': `Metrics and analysis of molecular dynamics observables vs ab-initio reference trajectories.`,
  }
  let description = $derived(
    page.data.description ?? descriptions[url] ?? base_description,
  )

  const page_labels = Object.fromEntries(
    [
      ...nav_links,
      ...task_links,
      { href: `/data/tmi`, label: `WBM chemical diversity` },
      { href: `/benchmarks/discovery/tmi`, label: `Discovery diagnostics` },
      { href: `/benchmarks/diatomics/tmi`, label: `Diatomic DFT reference spin states` },
      { href: `/materials/phonons`, label: `Phonon materials` },
      { href: `/materials/geo-opt`, label: `Model disagreements` },
    ].map(({ href, label }) => [href, label]),
  )
  const page_routes = Object.keys(import.meta.glob(`./**/+page.svelte`))
    .map((path) => path.slice(1, -`/+page.svelte`.length) || `/`)
    .filter((route) => !/[[(]/.test(route)) // search lists model and dataset pages by name
  // readable label for routes without a hand-picked one, e.g. /models -> Models
  const route_label = (route: string): string =>
    page_labels[route] ?? route.split(`/`).filter(Boolean).map(slug_to_title).join(` · `)
  let title = $derived(url === `/` ? `` : `${page.data.title ?? route_label(url)} • `)
</script>

<!-- PageSearch only handles ⌘K itself once loaded -->
<svelte:window
  onkeydown={(event) => {
    const handler = () => (search_open = true)
    const bindings = [{ keys: [`meta+k`, `ctrl+k`], handler, disabled: search_open }]
    run_hotkeys(event, bindings, { modal_owner: document.body })
  }} />

{#await tools then module}
  {#if module}
    <module.default
      bind:search_open
      pages={page_routes.map((href) => ({ href, label: route_label(href) }))} />
  {/if}
{:catch}
  <p role="alert" style="text-align: center">
    Could not load search and model comparison.
    <button onclick={() => location.reload()}>Reload page</button>
  </p>
{/await}
<CopyButton global />

<ThemeScript />

<svelte:head>
  <title>{title}Matbench Discovery</title>
  <meta name="description" content={description} />
  <meta property="og:title" content="{title}Matbench Discovery" />
  <meta property="og:description" content={description} />
  <meta property="og:url" content="{pkg.homepage}{url}" />
  <link rel="canonical" href="{pkg.homepage}{url}" />
</svelte:head>

{#if ![`/`, `/models`, `/benchmarks/geo-opt`].includes(url)}
  <Toc
    {heading_selector}
    dynamic
    breakpoint={1350}
    min_items={3}
    hide_on_intersect="section.full-bleed .table-container, .bleed-1400, #site-footer"
    bind:desktop={toc_desktop}
    aside_props={{
      style: toc_desktop
        ? `max-width: 19em; position: fixed; left: calc(50vw + var(--main-max-width) / 2); top: 8em;`
        : `z-index: 1;`,
    }}
    nav_props={{
      style: toc_desktop ? `font-size: 7pt;` : `font-size: 7pt; z-index: 10;`,
    }}
    title_props={{ style: toc_desktop ? `margin: 3pt` : undefined }}
    --toc-title-font-weight="600"
    --toc-li-color="var(--text-color)"
    --toc-active-color="var(--link-color)"
    --toc-padding="1em 1em 0 1.5em"
    --toc-max-height="calc(100vh - 10rem)"
    --toc-mobile-width="min(80vw, 30em)"
    --toc-mobile-bg="var(--page-bg)"
    --toc-mobile-border="1px solid var(--border)"
    --toc-mobile-shadow="0 0 20px var(--shadow)" />
{/if}

<GitHubCorner href={pkg.repository} id="github-corner" />

<Nav
  bind:open={nav_open}
  pathname={url}
  routes={nav_links}
  style="margin-block: 1em 0"
  --nav-item-padding="0 3pt"
  --nav-dropdown-link-padding="2pt 4pt"
  --nav-link-active-color="var(--link-color)"
  --nav-mobile-z-index="50"
  --nav-toggle-btn-z-index="50">
  <!-- one menu item, so the 1.5em gap between nav links doesn't separate the two icons -->
  <span style="display: flex; align-items: center; gap: 0.3em">
    <button
      aria-label="Search models, datasets, and pages"
      class="search"
      onclick={() => (search_open = true)}
      onpointerenter={load_tools}
      title="Search (⌘K / Ctrl+K)"
      type="button">
      <Icon icon={Search} />
    </button>
    <!-- scaled 1.5x to 1em, its 22/24-unit artwork matches the 1.25em search icon's 17.5/24 -->
    <ThemeToggle style="font: inherit; --icon-size: calc(2em / 3)" />
  </span>
</Nav>

<main
  data-pagefind-body
  {@attach heading_anchors({ selector: `h1, h2, h3, h4, h5, h6` })}>
  {@render children?.()}
</main>

<Footer links={footer_links} id="site-footer" style="--footer-bg: var(--nav-bg)">
  <img src="/favicon.svg" alt="Logo" width="30" style="vertical-align: middle" />
  &ensp;{pkg.title} &ensp; | &ensp; ©
  <a href={pkg[`author-url`]}>{pkg.author.split(`<`)[0]}</a>
  (<a href="{pkg.repository}/blob/main/license">2022</a>)
</Footer>

<style>
  :global(aside.toc > nav > ol > li > a) {
    color: inherit;
  }
  :global(nav:not(.mobile) .menu) {
    gap: 1.5em;
  }
  /* On phones the fixed corner covers the top-right of the metrics table; the footer still
     links to the repo */
  @media (max-width: 600px) {
    :global(#github-corner) {
      display: none;
    }
  }
  button.search {
    --icon-size: 1.25em;
    display: inline-grid;
    place-items: center;
    width: 1.8em;
    height: 1.8em;
    font: inherit;
    padding: 0;
    border-radius: 50%;
    background: transparent;
    &:hover {
      background: light-dark(rgba(0, 0, 100, 0.1), rgba(200, 200, 255, 0.1));
    }
  }
</style>
