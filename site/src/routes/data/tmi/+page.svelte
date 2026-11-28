<script lang="ts">
  import elem_counts_bar from '#figs/element-counts-mp-vs-wbm.json.gz'
  import PtableHeatmap from '#lib/PtableHeatmap.svelte'
  import { series_blue, series_red } from '#lib/fig-helpers.js'
  import type { ElementSymbol } from 'matterviz'
  import { ColorScaleSelect, BarPlot } from 'matterviz/plot'
  import type { D3InterpolateName } from 'matterviz/colors'
  import { bind_url_params, url_color_scale } from '#lib/url-state.svelte.js'
  import {
    bool_from_param,
    bool_url_entry,
    string_from_param,
  } from 'svelte-widgets/browser'

  const raw_counts = import.meta.glob(`../wbm-element-counts-*=*.json`, {
    eager: true,
    import: 'default',
  }) as Record<string, Record<ElementSymbol, number>>
  // key files by their `arity=N`/`batch=N` filename suffix
  const elem_counts: Record<string, Record<ElementSymbol, number>> = {}
  for (const [key, value] of Object.entries(raw_counts)) {
    const short_key = key.split(`-`).at(-1)?.split(`.`)[0]
    if (short_key) elem_counts[short_key] = value
  }

  const all_keys = Object.keys(elem_counts)
  const starts_with_arity = (key: string) => key.startsWith(`arity=`)
  const arity_keys = all_keys.filter(starts_with_arity)
  const batch_keys = all_keys.filter((key) => key.startsWith(`batch=`))
  const default_filter = all_keys.find(starts_with_arity) ?? all_keys[0] ?? ``
  let log = $state(false) // Log color scale
  let filter = $state(default_filter)
  let color_scale = $state<D3InterpolateName>(url_color_scale.default)
  let active_counts = $derived(elem_counts[filter])
  let normalized_bar_counts: boolean = $state(false)
  const elem_count_series = $derived(
    elem_counts_bar[normalized_bar_counts ? `normalized` : `raw`].map((series) => ({
      ...series,
      color: series.label === `WBM` ? series_blue : series_red,
    })),
  )

  const read_url_params = (params: URLSearchParams) => {
    filter = string_from_param(params, `filter`, default_filter, elem_counts)
    log = bool_from_param(params, `log`)
    normalized_bar_counts = bool_from_param(params, `normalized`)
    color_scale = url_color_scale.read(params)
  }
  bind_url_params(read_url_params, () => [
    [`filter`, filter, default_filter],
    bool_url_entry(`log`, log),
    bool_url_entry(`normalized`, normalized_bar_counts),
    url_color_scale.entry(color_scale),
  ])
</script>

<h1 id="too-much-information">Too Much Information</h1>

<p>Additional analysis of the <a href="/data/wbm">WBM test set</a>.</p>

<h2 id="wbm-element-counts-for">WBM Element Counts for <code>{filter}</code></h2>

<p>
  Filter WBM element counts by composition <strong>arity</strong> (how many elements in
  the formula) or <strong>batch index</strong> (which iteration of elemental substitution the
  structure was generated in).
</p>

<ColorScaleSelect bind:value={color_scale} aria-label="Color scale" />

<form>
  <span>
    number of elements
    {#each arity_keys as value (value)}
      <label>
        <input type="radio" name="filter" {value} bind:group={filter} />
        <strong class:active={filter === value}>{value.split(`=`).at(-1)}</strong>
      </label>
    {/each}
  </span>
  <span>
    batch index
    {#each batch_keys as value (value)}
      <label>
        <input type="radio" name="filter" {value} bind:group={filter} />
        <strong class:active={filter === value}>{value.split(`=`).at(-1)}</strong>
      </label>
    {/each}
  </span>
</form>

<PtableHeatmap
  heatmap_values={active_counts}
  bind:log
  {color_scale}
  colorbar={{
    title: `WBM element counts for ${filter}`,
    title_style: `font-size: 1.3em;`,
  }}
/>

<h2 id="element-counts">Element Counts</h2>

<label>
  Normalize by data set size
  <input type="checkbox" bind:checked={normalized_bar_counts} />
</label>

<BarPlot
  series={elem_count_series}
  mode="grouped"
  x_axis={{ label: `Element`, range: [0, null] }}
  y_axis={{
    label: normalized_bar_counts ? `Share of Structures (%)` : `Number of Structures`,
    format: `~s`,
  }}
  show_legend
  show_controls={false}
  style="height: 360px"
/>

<style>
  h2 {
    text-align: center;
  }
  span {
    display: flex;
    gap: 1ex;
    place-items: center;
  }
  form {
    display: flex;
    gap: 5cqw;
    place-content: center;
  }
  form > span strong.active {
    background-color: var(--btn-bg);
  }
  label {
    display: flex;
    gap: 4pt;
  }
</style>
