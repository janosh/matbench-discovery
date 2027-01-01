<script lang="ts">
  import data_files from '$pkg/data-files.yml'
  import PtableHeatmap from '#lib/PtableHeatmap.svelte'
  import type { ElementSymbol } from 'matterviz'
  import type { D3InterpolateName } from 'matterviz/colors'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'

  let {
    dataset,
    count_mode = `occurrence`,
    log = $bindable(false),
    color_scale = `interpolateViridis`,
  }: {
    dataset: `mp` | `mp-trj` | `wbm`
    count_mode?: string
    log?: boolean
    color_scale?: D3InterpolateName
  } = $props()

  const elem_counts = import.meta.glob<Record<ElementSymbol, number>>(
    `/src/figs/element-counts/{mp,mp-trj,wbm}-element-counts-by-*.json`,
    { eager: true, import: 'default' },
  )
</script>

{#if dataset === `mp-trj`}
  <p>
    Element counts for
    <a href={data_files.mp_trj_original.figshare}>MPtrj training set</a> consisting of
    1,580,395 structures which are frames of the DFT relaxations performed on 145,923 MP
    materials.
  </p>
{/if}

<LazyHydrate>
  <PtableHeatmap
    heatmap_values={
      elem_counts[
        `/src/figs/element-counts/${dataset}-element-counts-by-${count_mode}.json`
      ]
    }
    bind:log
    {color_scale}
    colorbar={{
      title: `${{ mp: `MP`, 'mp-trj': `MPtrj`, wbm: `WBM` }[dataset]} element counts by ${count_mode}`,
      title_style: `font-size: 1.3em;`,
    }} />
</LazyHydrate>
