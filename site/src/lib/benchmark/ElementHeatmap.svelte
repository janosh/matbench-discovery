<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import type { BenchmarkDataset } from './data.ts'
  import type { ChemicalElement } from 'matterviz/element'
  import { PeriodicTable } from 'matterviz/periodic-table'

  let { dataset }: { dataset: BenchmarkDataset } = $props()
  const counts = $derived([
    ...new Set(Object.values(dataset.element_counts).filter((count) => count !== null)),
  ])
  const log_scale = $derived(dataset.id === `wbm` || dataset.id === `phonondb`)
</script>

<PeriodicTable
  heatmap_values={dataset.element_counts}
  color_scale={{ type: log_scale ? `log` : `linear` }}
  lanth_act_tiles={[]}
  tile_props={{ show_name: false, show_number: false }}
  missing={{ color: `var(--text-color)`, style: `opacity: 0.15` }}
  color_bar={{
    title: `${dataset.count_unit}${log_scale ? ` (log)` : ``}`,
    tick_labels: counts.length === 1 ? counts : 3,
    snap_ticks: false,
  }}
  style="--ptable-min-tile-size: 0; --elem-symbol-font-size: 60cqw; --plot-tooltip-max-width: 100vw"
  tooltip={dataset.id === `diatomics` ? false : count_tooltip}
/>

{#snippet count_tooltip({ element, value }: { element: ChemicalElement; value: unknown })}
  {dataset.count_unit} containing {element.name}: {format_num(Number(value ?? 0), `,`)}
{/snippet}
