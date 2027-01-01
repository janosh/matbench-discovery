<script lang="ts">
  import { extent, sum } from 'd3-array'
  import type { ChemicalElement, ElementSymbol } from 'matterviz'
  import { ColorBar } from 'matterviz/plot'
  import { PeriodicTable, TableInset } from 'matterviz/periodic-table'
  import type { D3InterpolateName } from 'matterviz/colors'
  import type { ComponentProps } from 'svelte'
  import { format_num } from 'svelte-widgets/format'

  let {
    heatmap_values,
    color_scale = $bindable(`interpolateViridis`),
    active_element = $bindable(null),
    log = $bindable(false),
    colorbar = {},
    ...rest
  }: Omit<ComponentProps<typeof PeriodicTable>, `heatmap_values`> & {
    heatmap_values: Record<ElementSymbol, number>
    color_scale?: D3InterpolateName
    active_element?: ChemicalElement | null
    log?: boolean // Log color scale
    colorbar?: ComponentProps<typeof ColorBar>
  } = $props()

  // legend span mirrors the tile color ramp: PeriodicTable spans the finite data extent
  // and drops non-positive values in log mode (they have no log image)
  let colorbar_range = $derived.by((): [number, number] => {
    const finite_values = Object.values(heatmap_values).filter(
      (value) => Number.isFinite(value) && (!log || value > 0),
    )
    const [min, max] = extent(finite_values)
    return [min ?? 0, max ?? 0]
  })
  let scale = $derived({ scheme: color_scale, type: log ? `log` : `linear` } as const)
</script>

<PeriodicTable
  {heatmap_values}
  color_scale={scale}
  bind:active_element
  show_photo={false}
  missing={{ color: `var(--ptable-missing-bg)` }}
  {...rest}>
  {#snippet inset()}
    <TableInset>
      <label>Log color scale<input type="checkbox" bind:checked={log} /></label>
      <strong style="height: 1.5em; text-align: center">
        {#if active_element}
          {const value = $derived(heatmap_values[active_element.symbol] ?? 0)}
          {active_element.name}: {format_num(value)} ({format_num(
            value / (sum(Object.values(heatmap_values)) || 1),
            `.3~p`,
          )})
        {/if}
      </strong>
      <ColorBar
        title="Count"
        title_side="top"
        color_scale={{ ...scale, value_range: colorbar_range }}
        tick_labels={5}
        style="width: 85%; margin: 0 2em 2em"
        {...colorbar} />
    </TableInset>
  {/snippet}
</PeriodicTable>

<style>
  label {
    display: flex;
    font-size: 1.1em;
    gap: 1ex;
    place-content: center;
    place-items: center;
  }
</style>
