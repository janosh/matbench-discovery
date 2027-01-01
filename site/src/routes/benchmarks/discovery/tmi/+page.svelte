<script lang="ts">
  import elem_prev from '#figs/element-prevalence-vs-error.jsonl'
  import ModelSelect from '#lib/ModelSelect.svelte'
  import { static_legend } from '#lib/fig-helpers.ts'
  import { UrlModelSelection } from '#lib/model-selection.svelte.ts'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { ScatterPlot } from 'matterviz/plot'
  import DiscoveryMetricFigs from './discovery-metric-figs.md'
  import ElementErrorsPtableHeatmap from './ElementErrorsPtableHeatmap.svelte'

  const elem_prev_options = elem_prev.models.map(({ model_key, label, color }) => ({
    label,
    value: model_key,
    style: { selected: `--model-color: ${color}` },
  }))
  const elem_prev_selection = new UrlModelSelection(() => ({
    options: elem_prev_options,
    defaults: elem_prev_options.slice(0, 3).map(({ value }) => value),
    required: true,
  }))
  bind_url_params(elem_prev_selection.read, () => [elem_prev_selection.url_entry])

  const elem_prev_series = $derived(
    elem_prev.models
      .filter(({ model_key }) => elem_prev_selection.values.includes(model_key))
      .map(({ label, color, y: errors }) => {
        const points = elem_prev.elements.flatMap((elem, idx) => {
          const [x, y] = [elem_prev.occurrences[idx], errors[idx]]
          return x === null || y === null ? [] : [{ x, y, elem }]
        })
        return {
          x: points.map((point) => point.x),
          y: points.map((point) => point.y),
          metadata: points,
          label,
          markers: `points` as const,
          point_style: { fill: color },
        }
      }),
  )
</script>

<h1 id="discovery-too-much-information">Discovery: Too Much Information</h1>

Discovery diagnostics that didn't make the cut into the
<a href="/benchmarks/discovery">task page</a>.

<h2 id="per-element-model-error-heatmaps" style="text-align: center">
  Per-Element Model Error Heatmaps
</h2>

<ElementErrorsPtableHeatmap />

<br />

<DiscoveryMetricFigs />

<h2
  id="does-error-correlate-with-element-prevalence-in-training-set"
  style="text-align: center">
  Does error correlate with element prevalence in training set?
</h2>

Answer: not much. You might expect the more examples of structures containing a certain
element models have seen in the training set, the smaller their average error on test set
structures containing that element. That's not what we see in this plot. E<sub>
  above hull
</sub>
is all over the place as a function of elemental training set prevalence. Could be because
the error is dominated by the least abundant element in composition or the model errors
are more dependent on geometry than chemistry.

<LazyHydrate>
  <ModelSelect
    id="prevalence-models"
    options={elem_prev_options}
    bind:value={elem_prev_selection.selected}
    min_select={1} />
  <ScatterPlot
    series={elem_prev_series}
    x_axis={{ label: `MP Occurrences`, range: [0, null], format: `~s` }}
    y_axis={{ label: `Error (eV/atom)` }}
    legend={static_legend}>
    {#snippet tooltip({ x_formatted, y_formatted, metadata, label })}
      <strong>{metadata?.elem}</strong> ({label})<br />
      {x_formatted} MP occurrences<br />
      error: {y_formatted} eV/atom
    {/snippet}
  </ScatterPlot>
</LazyHydrate>

<style>
  /* text in the model's color, darkened or lightened where it would be hard to read */
  :global([style*='--model-color']) {
    color: light-dark(
      oklch(from var(--model-color) min(l, 0.56) c h),
      oklch(from var(--model-color) max(l, 0.66) c h)
    );
  }
</style>
