<script lang="ts">
  // MPtrj sites-per-structure histogram with cumulative-share line on a secondary
  // axis; shared by the WBM and MPtrj dataset pages
  import mp_trj_hists from '#figs/mp-trj-hists.json.gz'
  import { dashed, series_blue } from '#lib/fig-helpers.ts'
  import LazyBarPlot from '#lib/plot/LazyBarPlot.svelte'
  import { format_num } from 'svelte-widgets/format'

  let { style = `height: 320px` }: { style?: string } = $props()

  const n_sites = mp_trj_hists[`n-sites`]
  // index where the cumulative share of structures crosses 90%
  const n_sites_90th = n_sites.x[n_sites.cumulative.findIndex((share) => share >= 0.9)]
  // tail of large structures, invisible on the main linear axis, shown on a log axis
  const tail_start = 100
  const tail_idx = n_sites.x.findIndex((n_site) => n_site > tail_start)
  const tail_share = 1 - n_sites.cumulative[tail_idx - 1]
  // empty bins have no place on a log axis
  const tail_bins = n_sites.x
    .map((n_site, idx) => [n_site, n_sites.y[idx]])
    .filter(([n_site, count]) => n_site > tail_start && count > 0)
  const tail = {
    x: tail_bins.map(([n_site]) => n_site),
    y: tail_bins.map(([, count]) => count),
  }
</script>

<LazyBarPlot
  label="MPtrj sites per structure"
  height="320px"
  series={[
    { ...n_sites, label: `Number of Structures`, color: series_blue },
    {
      x: n_sites.x,
      y: n_sites.cumulative,
      label: `Cumulative (%)`,
      render_mode: `line`,
      markers: `line`,
      y_axis: `y2`,
    },
  ]}
  x_axis={{ label: `Number of Sites`, range: [0, null] }}
  y_axis={{ label: `Number of Structures`, format: `~s` }}
  y2_axis={{ format: `.0%` }}
  ref_lines={[
    { type: `vertical`, x: n_sites_90th, style: dashed },
    { type: `horizontal`, y: 0.9, y_axis: `y2`, style: dashed },
  ]}
  show_legend
  legend={{ style: `left: auto; top: auto; right: 58px; bottom: 50px` }}
  show_controls={false}
  class="n-sites-hist"
  {style}>
  {#await import(`#lib/plot/bar-plot.ts`) then { default: BarPlot }}
    <BarPlot
      series={[{ ...tail, label: `Structures`, color: series_blue }]}
      x_axis={{ label: `Sites (> ${tail_start}, ${format_num(tail_share, `.1%`)})` }}
      y_axis={{ scale_type: `log`, format: `~s` }}
      show_controls={false}
      class="n-sites-inset"
      style="--barplot-min-height: 0; position: absolute; top: 17%; right: 4.5em; width: 45%; height: 40%; background: var(--page-bg); border: 1px solid var(--border-color, rgba(128, 128, 128, 0.3)); border-radius: 4px" />
  {/await}
</LazyBarPlot>

<style>
  /* beats the dataset page's shared axis-title size */
  :global(.n-sites-hist .plot-frame.n-sites-inset .axis-label) {
    font-size: 0.75em;
  }
</style>
