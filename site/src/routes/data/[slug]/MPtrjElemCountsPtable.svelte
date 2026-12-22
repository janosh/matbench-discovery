<script lang="ts">
  import data_files from '$pkg/data-files.yml'
  import PtableHeatmap from '#lib/PtableHeatmap.svelte'
  import type { ElementSymbol } from 'matterviz'
  import type { D3InterpolateName } from 'matterviz/colors'

  let {
    count_mode = `occurrence`,
    log = $bindable(false),
    color_scale = `interpolateViridis`,
  }: { count_mode?: string; log?: boolean; color_scale?: D3InterpolateName } = $props()

  const elem_counts = import.meta.glob<Record<ElementSymbol, number>>(
    `/src/figs/element-counts/mp-trj-element-counts-by-*.json`,
    { eager: true, import: 'default' },
  )
</script>

<p>
  Element counts for
  <a href={data_files.mp_trj_original.figshare}>MPtrj training set</a> consisting of 1,580,395
  structures which are frames of the DFT relaxations performed on 145,923 MP materials.
</p>

<PtableHeatmap
  heatmap_values={elem_counts[
    `/src/figs/element-counts/mp-trj-element-counts-by-${count_mode}.json`
  ]}
  bind:log
  {color_scale}
  colorbar={{
    title: `MPtrj element counts by ${count_mode}`,
    title_style: `font-size: 1.3em;`,
  }} />
