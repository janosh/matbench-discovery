<script lang="ts">
  // The parts of the root layout that need every model's metadata: site search, score weights
  // and model comparison. Pages without scores only load them once search is used.
  import { dev } from '$app/env'
  import { goto } from '$app/navigation'
  import DATASETS from '$pkg/datasets.yml'
  import { command_groups } from '#lib/commands.svelte.ts'
  import { bind_comparison_url, comparison } from '#lib/model-comparison.svelte.ts'
  import { bind_score_weights, MODELS } from '#lib/models.svelte.ts'
  import type { CmdAction } from 'svelte-widgets'
  import { apply_theme_mode } from 'svelte-widgets'
  import PageSearch from 'svelte-widgets/PageSearch.svelte'
  import { to_error } from 'svelte-widgets/utils'

  type PageLink = { href: string; label: string }
  let { search_open = $bindable(), pages }: { search_open: boolean; pages: PageLink[] } =
    $props()

  bind_comparison_url()
  bind_score_weights()
  // Load on first use, then retain the dialog's axis/picker state across reopenings.
  let comparison_module =
    $state.raw<Promise<typeof import('#lib/model/ModelComparison.svelte')>>()
  $effect(() => {
    if (comparison.open) comparison_module ??= import(`#lib/model/ModelComparison.svelte`)
  })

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
  const n_selected = $derived(comparison.keys.size)
  const actions: CmdAction[] = $derived([
    ...pages.map(({ href, label }) => link_action(href, label, `Pages`)),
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
    ...[...command_groups.values()].flat(),
  ])
  const no_pagefind_index = async () => ({ search: async () => ({ results: [] }) })
</script>

<!-- models, datasets and pages match locally; full page text comes from the Pagefind index that
     vite.config.ts builds after prerendering. Dev has no index, so it searches an empty one
     instead of showing a load error under the local matches -->
<PageSearch
  fallback_actions={actions}
  load_pagefind={dev ? no_pagefind_index : undefined}
  bind:open={search_open}
  navigate={(url) => goto(url)}
  strip_html_suffix
  labels={{ search_placeholder: `Search models, datasets, and page text…` }}
  input_props={{ style: `padding: 0.3em 0.6em` }}
  style="overflow: hidden"
  li_option_props={{ style: `padding: 0.15em 0.6em` }}
  li_group_header_props={{ style: `padding: 0.2em 0.6em` }}
  dialog_props={{ style: `top: 15vh` }} />

{#await comparison_module then module}
  {#if module}<module.default />{/if}
{:catch error}
  {#if comparison.open}
    <div style="padding: 1rem; text-align: center">
      <p role="alert">Could not load model comparison.</p>
      <button onclick={() => location.reload()}>Reload comparison</button>
      <button onclick={() => (comparison.open = false)}>Dismiss</button>
      <details>
        <summary>Asset details</summary>
        {to_error(error).message}
      </details>
    </div>
  {/if}
{/await}
