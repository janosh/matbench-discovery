<script lang="ts">
  import data_files from '$pkg/data-files.yml'
  import PtableHeatmap from '#lib/PtableHeatmap.svelte'
  import type { ElementSymbol } from 'matterviz'
  import type { D3InterpolateName } from 'matterviz/colors'

  let {
    count_mode = `occurrence`,
    log = $bindable(false),
    color_scale = `interpolateViridis`,
  }: {
    count_mode?: string
    log?: boolean
    color_scale?: D3InterpolateName
  } = $props()

  const elem_counts = import.meta.glob<Record<ElementSymbol, number>>(
    `/src/figs/element-counts/mp-trj-element-counts-by-*.json`,
    { eager: true, import: 'default' },
  )

  const elem_counts_key = $derived(
    `/src/figs/element-counts/mp-trj-element-counts-by-${count_mode}.json`,
  )
  let mp_trj_elem_counts = $derived(elem_counts[elem_counts_key] ?? {})

  // narrow instead of casting: the data-files.yml index signature is DataFile | string
  const mp_trj_data = data_files[`mp_trj_original`]
  if (!mp_trj_data || typeof mp_trj_data === `string`) {
    throw new Error(`mp_trj_original not found in data-files.yml`)
  }
</script>

<p>
  Element counts for
  <a href={mp_trj_data.figshare}>MPtrj training set</a> consisting of 1,580,395 structures which
  are frames of the DFT relaxations performed on 145,923 MP materials.
</p>

<PtableHeatmap
  heatmap_values={mp_trj_elem_counts}
  bind:log
  {color_scale}
  colorbar={{
    title: `MPtrj element counts by ${count_mode}`,
    title_style: `font-size: 1.3em;`,
  }}
/>
