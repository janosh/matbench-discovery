<script lang="ts">
  import { dev } from '$app/env'
  import { afterNavigate, goto } from '$app/navigation'
  import { page } from '$app/state'
  import DATASETS from '$pkg/datasets.yml'
  import { title_case } from '#lib/labels.ts'
  import { bind_score_weights, MODELS } from '#lib/models.svelte.ts'
  import { bind_comparison_url, comparison } from '#lib/model-comparison.svelte.ts'
  import { to_error } from 'svelte-widgets/utils'
  import CopyButton from 'svelte-widgets/CopyButton.svelte'
  import Footer from 'svelte-widgets/Footer.svelte'
  import GitHubCorner from 'svelte-widgets/GitHubCorner.svelte'
  import Icon from 'svelte-widgets/Icon.svelte'
  import Nav from 'svelte-widgets/Nav.svelte'
  import PageSearch from 'svelte-widgets/PageSearch.svelte'
  import ThemeScript from 'svelte-widgets/ThemeScript.svelte'
  import ThemeToggle from 'svelte-widgets/ThemeToggle.svelte'
  import Toc from 'svelte-widgets/Toc.svelte'
  import type { CmdAction, FooterLink } from 'svelte-widgets'
  import { apply_theme_mode } from 'svelte-widgets'
  import { command_groups } from '#lib/commands.svelte.ts'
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
  // search (button or ⌘K) closes the mobile menu, else it stays open behind the dialog
  $effect(() => {
    if (search_open) nav_open = false
  })
  bind_comparison_url()
  bind_score_weights()
  // Reveal the leaderboard hidden by app.html on loads with query params, once the pages'
  // afterNavigate URL reads have rendered (tick), so no frame shows unfiltered content.
  afterNavigate(() => {
    void tick().then(() => document.documentElement.classList.remove(`url-pending`))
  })
  // Load on first use, then retain the dialog's axis/picker state across reopenings.
  let comparison_module =
    $state.raw<Promise<typeof import('#lib/model/ModelComparison.svelte')>>()
  $effect(() => {
    if (comparison.open) comparison_module ??= import(`#lib/model/ModelComparison.svelte`)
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
    '/data': `Benchmark test sets have moved to the benchmark task pages.`,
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
  let description = $derived(descriptions[url] ?? base_description)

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
  const page_routes = Object.keys(import.meta.glob(`./**/+page.{svelte,md}`))
    .filter((filename) => !filename.includes(`[`))
    .map((filename) => {
      const parts = filename.split(`/`).filter((part) => !part.startsWith(`(`))
      return `/${parts.slice(1, -1).join(`/`)}`
    })
    .filter((route) => route !== `/data`)
  // readable label for routes without a hand-picked one, e.g. /data -> Data
  const route_label = (route: string): string =>
    page_labels[route] ?? route.split(`/`).filter(Boolean).map(title_case).join(` · `)
  const link_action = (
    href: string,
    label: string,
    group: string,
    ...keywords: string[]
  ): CmdAction => ({
    id: href,
    label,
    group,
    keywords: [href, ...keywords],
    action: () => goto(href),
  })
  const actions: CmdAction[] = [
    ...page_routes.map((route) => link_action(route, route_label(route), `Pages`)),
    ...MODELS.map(({ model_key, model_name }) =>
      link_action(`/models/${model_key}`, model_name, `Models`),
    ),
    ...Object.entries(DATASETS).map(([key, { name, slug }]) =>
      link_action(`/data/${slug}`, name, `Datasets`, key),
    ),
    // color mode commands, same as ThemeToggle
    ...(
      [
        [`light`, `Light mode`, [`day`, `bright`]],
        [`dark`, `Dark mode`, [`night`]],
        [`system`, `Auto mode (follow system)`, [`os`, `default`]],
      ] as const
    ).map(([mode, label, keywords]) => ({
      id: `theme-${mode}`,
      label,
      group: `Color mode`,
      keywords: [...keywords, `theme`, `color scheme`, `appearance`],
      action: () => apply_theme_mode(mode),
    })),
  ]
  const n_selected = $derived(comparison.keys.size)
  const selection_actions: CmdAction[] = $derived([
    {
      id: `compare-selected`,
      label: `Compare selected models`,
      group: `Selection`,
      badge: n_selected ? `${n_selected}` : undefined,
      disabled: !n_selected,
      keywords: [`side by side`, `comparison`],
      action: () => (comparison.open = true),
    },
    {
      id: `clear-selection`,
      label: `Clear model selection`,
      group: `Selection`,
      disabled: !n_selected,
      keywords: [`deselect`, `reset`, `unselect`, `highlight`],
      action: () => comparison.set([]),
    },
  ])
  // command-menu actions are keyed by URL, so they double as readable page titles
  const page_titles = new Map(actions.map(({ id, label }) => [id, label]))
  let title = $derived(
    url === `/`
      ? ``
      : `${page.data.title ?? page_titles.get(url) ?? route_label(url)} • `,
  )
  const no_pagefind_index = async () => ({ search: async () => ({ results: [] }) })
</script>

<!-- models, datasets and pages match locally; full page text comes from the Pagefind index that
     vite.config.ts builds after prerendering. Dev has no index, so it searches an empty one
     instead of showing a load error under the local matches -->
<PageSearch
  fallback_actions={[
    ...actions,
    ...selection_actions,
    ...[...command_groups.values()].flat(),
  ]}
  load_pagefind={dev ? no_pagefind_index : undefined}
  bind:open={search_open}
  navigate={(url) => goto(url)}
  strip_html_suffix
  labels={{ search_placeholder: `Search models, datasets, and page text…` }}
  input_props={{ style: `padding: 0.3em 0.6em` }}
  style="overflow: hidden"
  li_option_props={{ style: `padding: 0.15em 0.6em` }}
  li_group_header_props={{ style: `padding: 0.2em 0.6em` }}
  dialog_props={{ style: `top: 15vh` }}
/>
<CopyButton global />

<ThemeScript />

<svelte:head>
  <title>{title}Matbench Discovery</title>
  <meta name="description" content={description} />
  <meta property="og:title" content="{title}Matbench Discovery" />
  <meta property="og:description" content={description} />
  <meta property="og:url" content="{pkg.homepage}{url}" />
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
    --toc-mobile-shadow="0 0 20px var(--shadow)"
  />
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
  --nav-toggle-btn-z-index="50"
>
  <!-- one menu item, so the 1.5em gap between nav links doesn't separate the two icons -->
  <span style="display: flex; align-items: center; gap: 0.3em">
    <button
      aria-label="Search models, datasets, and pages"
      class="search"
      onclick={() => (search_open = true)}
      title="Search (⌘K / Ctrl+K)"
      type="button"
    >
      <Icon icon={Search} />
    </button>
    <!-- scaled 1.5x to 1em, its 22/24-unit artwork matches the 1.25em search icon's 17.5/24 -->
    <ThemeToggle style="font: inherit; --icon-size: calc(2em / 3)" />
  </span>
</Nav>

<main
  data-pagefind-body
  {@attach heading_anchors({ selector: `h1, h2, h3, h4, h5, h6` })}
>
  {@render children?.()}
</main>

{#await comparison_module then module}
  {#if module}<module.default />{/if}
{:catch error}
  {#if comparison.open}
    <div style="padding: 1rem; text-align: center">
      <p role="alert">Could not load model comparison.</p>
      <button onclick={() => location.reload()}>Reload comparison</button>
      <button onclick={() => (comparison.open = false)}>Dismiss</button>
      <details><summary>Asset details</summary>{to_error(error).message}</details>
    </div>
  {/if}
{/await}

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
