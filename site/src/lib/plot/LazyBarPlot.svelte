<script lang="ts">
  import type { BarPlot } from 'matterviz/plot'
  import type { ComponentProps } from 'svelte'
  import { LazyMount } from 'svelte-widgets'

  let {
    label,
    height,
    ...props
  }: ComponentProps<typeof BarPlot> & { label: string; height: string } = $props()
</script>

<LazyMount
  {label}
  {height}
  load={() => import(`#lib/plot/bar-plot.ts`)}
  props={{ show_controls: false, ...props }} />
