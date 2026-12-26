<script lang="ts">
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import { format_num } from 'svelte-widgets/format'
  import type { ChemicalElement } from 'matterviz/element'
  import { PeriodicTable } from 'matterviz/periodic-table'

  let {
    dataset,
  }: {
    dataset: {
      id: string
      count_unit: string
      element_counts: Record<string, number | null>
    }
  } = $props()
  const counts = $derived([
    ...new Set(Object.values(dataset.element_counts).filter((count) => count !== null)),
  ])
  const max = $derived(Math.max(...counts))
  const min_positive = $derived(Math.min(...counts.filter((count) => count > 0)))
  // log once counts span a decade, else nearly every tile sits at the colormap's bottom
  const log_scale = $derived(max >= 10 * min_positive)
  // round the log range out to the decade below the smallest count and up to 2 significant
  // digits above the largest: a full extra decade washes out most tiles
  const lower = $derived(10 ** Math.floor(Math.log10(min_positive)))
  const step = $derived(10 ** (Math.floor(Math.log10(max)) - 1))
  const upper = $derived(Math.ceil(max / step) * step)
</script>

<!-- the tiles do nothing before the first hover, but took a tenth of a task page's startup -->
<LazyHydrate on_hover>
  <PeriodicTable
    class="element-counts"
    heatmap_values={dataset.element_counts}
    color_scale={log_scale
      ? { type: `log`, value_range: [lower, upper] }
      : { type: `linear` }}
    lanth_act_tiles={[]}
    tile_props={{
      show_name: false,
      show_number: false,
      float_fmt: `.3~s`,
      style: `flex-direction: column;`,
    }}
    missing={{ color: `var(--text-color)`, style: `opacity: 0.15` }}
    color_bar={{
      title: `${dataset.count_unit}${log_scale ? ` (log)` : ``}`,
      tick_labels:
        counts.length <= 3
          ? counts.toSorted((left, right) => left - right)
          : log_scale && upper >= 100 * lower
            ? [lower, 10 ** Math.round(Math.log10(lower * upper) / 2), upper]
            : 3,
      extend_range: !log_scale,
    }}
    style="--ptable-min-tile-size: 0; --elem-symbol-font-size: 43cqw; --elem-value-font-size: 25cqw; --plot-tooltip-max-width: 100vw"
    tooltip={dataset.id === `diatomics` ? false : count_tooltip} />
</LazyHydrate>

{#snippet count_tooltip({ element, value }: { element: ChemicalElement; value: unknown })}
  {dataset.count_unit} containing {element.name}: {format_num(Number(value ?? 0), `,`)}
{/snippet}

<style>
  :global(.element-counts .element-tile span.value:not(.multi-value)) {
    display: block;
    position: static;
  }
</style>
