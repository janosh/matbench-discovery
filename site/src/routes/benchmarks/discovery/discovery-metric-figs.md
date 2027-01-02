<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import cum_pr from '#figs/cumulative-precision-recall.jsonl'
  import rolling_mae from '#figs/rolling-mae-vs-hull-dist.jsonl'
  import ModelSelect from '#lib/ModelSelect.svelte'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import { UrlModelSelection } from '#lib/model-selection.svelte.ts'
  import DATASETS from '$pkg/datasets.yml'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { dashed, labeled_vline } from '#lib/fig-helpers.ts'
  import { ScatterPlot } from 'matterviz/plot'
  import type { DataSeries, FillRegion, RefLine } from 'matterviz/plot'
  import ElementErrorsPtableHeatmap from './ElementErrorsPtableHeatmap.svelte'

  // payload models arrive pre-styled (fixed MODELS colors and dashes + discovery-F1-desc leaderboard
  // order) from the json_payload plugin
  const options = cum_pr.models.map(({ model_key, label, color, dash }) => ({
    value: model_key, label, color, dash
  }))
  const selection = new UrlModelSelection(() => ({
    options,
    defaults: options.slice(0, 10).map(({ value }) => value),
  }))
  const is_selected = ({ model_key }: { model_key: string }) =>
    selection.values.includes(model_key)
  const cum_models = $derived(cum_pr.models.filter(is_selected))
  // the best models' recall curves overlap except near their ends, which an inset enlarges
  const inset_x: [number, number] = [0.955 * cum_pr.n_stable, 1.02 * cum_pr.n_stable]
  const inset_y: [number, number] = [0.89, 0.955]
  const show_inset = $derived(cum_models.some(({ end: [x, , recall] }) =>
    x < inset_x[1] && recall > inset_y[0]
  ))
  bind_url_params(selection.read, () => [selection.url_entry])

  // each model's cumulative precision/recall line plus a dot marking the end of its
  // stable-prediction ranking (= its total count of predicted-stable materials)
  const cumulative_series = (key: `precision` | `recall`): DataSeries[] =>
    cum_models.flatMap(({ label, color, dash, x, precision, recall, end }) => [
      {
        x,
        y: key === `precision` ? precision : recall,
        label,
        markers: `line` as const,
        line_style: { color, dash },
      },
      {
        x: [end[0]],
        y: [end[key === `precision` ? 1 : 2]],
        markers: `points` as const,
        point_style: { fill: color, radius: 2.5 },
      },
    ])
  const cum_x_axis = { label: `Number of materials screened` }
  // models by precision of their first ~`n_screened` materials, best first
  const precision_after = (n_screened: number) =>
    cum_pr.models
      .filter(({ x }) => x[x.length - 1] >= n_screened)
      .map(({ label, x, precision }) => ({
        label, precision: precision[x.findIndex((n_materials) => n_materials >= n_screened)]
      }))
      .toSorted((row_a, row_b) => row_b.precision - row_a.precision)
  const after_20k = precision_after(20_000)
  const [best, worst] = [after_20k[0], after_20k[after_20k.length - 1]].map(
    ({ label, precision }) => `${format_num(precision, `.2f`)} for ${label}`,
  )
  const stable_count_ref = labeled_vline(
    cum_pr.n_stable,
    `Stable Materials`,
    `${format_num(cum_pr.n_stable, `,`)} stable materials`,
  )

  // densify the 3-vertex triangle outline (y = |x|) so spline interpolation of the
  // line and fill region renders straight edges instead of a parabola
  const triangle_x = Array.from({ length: 201 }, (_, idx) => (idx - 100) / 100)
  const triangle = { x: triangle_x, y: triangle_x.map(Math.abs) }

  const rolling_mae_series: DataSeries[] = $derived([
    // 'triangle of peril' outline; the fill region below shades its inside
    {
      ...triangle,
      id: `triangle`,
      label: `MAE > |E<sub>hull dist</sub>|`,
      markers: `line` as const,
      line_style: { color: `red`, width: 1.5 },
    },
    ...rolling_mae.models.filter(is_selected).map(({ label, color, dash, y }) => ({
      x: rolling_mae.x,
      y,
      label,
      markers: `line` as const,
      line_style: { color, dash },
    })),
  ])

  // rolling count of test-set structures per hull-dist bin, drawn as a filled area in a
  // marginal panel above the main plot (sharing its x-axis) rather than overlaid on it
  const density_series: DataSeries[] = [
    {
      ...rolling_mae.density,
      id: `density`,
      label: `Density`,
      markers: `line` as const,
      line_style: { color: `rgba(0, 150, 200, 1)` },
    },
  ]
  const density_fill: FillRegion[] = [{
    lower: { type: `constant`, value: 0 },
    upper: { type: `series`, series_id: `density` },
    fill: `rgba(0, 150, 200, 0.15)`,
    curve: `linear`,
  }]
  const { density_bins, density_range: [density_min, density_max] } =
    rolling_mae.identity.parameters
  const density_bin_width = (density_max - density_min) / density_bins
  const unstable_share = 1 - cum_pr.n_stable / DATASETS.WBM.n_materials
  // shared l/r padding keeps the marginal's x-axis aligned with the main plot's
  const mae_pad = { l: 66, r: 18 }

  // shade the 'triangle of peril': everything above y = |x| (clipped to the y range)
  const peril_region: FillRegion[] = [{
    lower: { type: `series`, series_id: `triangle` },
    upper: { type: `constant`, value: 1 },
    fill: `red`,
    fill_opacity: 0.1,
    curve: `linear`,
  }]

  // bar as wide as the window each rolling MAE point averages over, drawn top left
  // where the plot is empty (inside y < |x|, outside the triangle of peril)
  const { rolling_window, rolling_step } = rolling_mae.identity.parameters
  const window_bar: RefLine = {
    type: `segment`,
    p1: [-0.19, 0.095],
    p2: [-0.19 + rolling_window, 0.095],
    style: { color: `gray`, width: 6 },
    annotation: {
      text: `Rolling window\n${rolling_window} eV/atom`,
      position: `start`,
      side: `below`,
      edge_padding: 0,
      color: `var(--text-color)`,
    },
  }
  const peril_label: RefLine = {
    type: `segment`,
    p1: [-0.05, 0.084],
    p2: [0.05, 0.084],
    style: { width: 0 },
    annotation: {
      text: `MAE >\nhull distance`,
      position: `center`,
      side: `below`,
      color: `red`,
      // the plot's background with the region's tint, hides the zero line behind the text
      background: `color-mix(in srgb, red 10%, var(--page-bg))`,
    },
  }
</script>

<section>

<div class="picker">
  <ModelSelect id="fig-models" {options} bind:value={selection.selected} select_all_option keep_selected_in_dropdown="plain">
    {#snippet children({ option: { label, color, dash } })}
      <!-- the chips double as the legend of the line plots -->
      <svg width="24" height="4" style="margin-right: 5px; vertical-align: calc(0.5cap - 2px)"><line x2="24" y1="2" y2="2" stroke={color} stroke-width="2" stroke-dasharray={dash} /></svg>
      {label}
    {/snippet}
  </ModelSelect>
</div>

## Cumulative Precision and Recall

<LazyHydrate>
<div class="two-col">
  <ScatterPlot
    series={cumulative_series(`precision`)}
    x_axis={cum_x_axis}
    y_axis={{ label: `Precision`, range: [null, 1] }}
    ref_lines={[stable_count_ref]}
    legend={null}
    style="height: 360px"
  />
  <ScatterPlot
    series={cumulative_series(`recall`)}
    x_axis={cum_x_axis}
    y_axis={{ label: `Recall`, range: [0, 1] }}
    ref_lines={[
      { type: `segment`, p1: [0, 0], p2: [cum_pr.n_stable, 1], style: dashed },
      stable_count_ref,
    ]}
    fill_regions={show_inset ? [{
      lower: { type: `constant`, value: inset_y[0] },
      upper: { type: `constant`, value: inset_y[1] },
      x_range: inset_x,
      fill: `rgba(128, 128, 128, 0.4)`,
    }] : []}
    legend={null}
    style="height: 360px"
  >
    {#snippet children({ width, height, pad })}
      {#if show_inset}
      <!-- as large as fits below the curves -->
      <div
        class="inset"
        style:right="{pad.r}px"
        style:bottom="{pad.b}px"
        style:width="{0.5 * (width - pad.l - pad.r)}px"
        style:height="{0.46 * (height - pad.t - pad.b)}px"
      >
        <ScatterPlot
          series={cumulative_series(`recall`)}
          x_axis={{ range: inset_x, ticks: 3, format: `.3~s` }}
          y_axis={{ range: inset_y, ticks: 3 }}
          ref_lines={[{ ...stable_count_ref, annotation: undefined }]}
          legend={null}
          show_controls={false}
          padding={{ t: 6, r: 8, b: 24, l: 32 }}
          style="height: 100%"
        />
      </div>
      {/if}
    {/snippet}
  </ScatterPlot>
</div>
</LazyHydrate>

> @label:fig:cumulative-precision-recall Model precision and recall for thermodynamic stability classification as a function of the number of materials ranked from most to least stable by each model. The ten highest-F1 models are shown by default. The inset enlarges the gray box in the top right corner of the recall plot. {precision_after(1000).filter(({ precision }) => precision > 0.99).length} of {cum_pr.models.length} models keep more than 99% precision over their first 1k materials. This simulates discovery campaigns of different sizes, since a typical campaign ranks hypothetical materials by model-predicted hull distance from most to least stable and validates the most stable predictions first. A higher fraction of correct stable predictions means higher precision; fewer overlooked stable materials mean higher recall. Models perform better or worse depending on campaign length. UIPs offer significantly higher precision on shorter campaigns of ~20k or fewer validated materials (after about 20k, precision ranges from {worst} to {best}) as they are less prone to false positive predictions among highly stable materials.

## Rolling MAE vs Hull Distance

<LazyHydrate>
<div class="rolling-mae">
  <ScatterPlot
    series={density_series}
    fill_regions={density_fill}
    legend={null}
    x_axis={{ range: [-0.2, 0.2], ticks: [] }}
    y_axis={{ range: [0, 8000], format: `~s` }}
    padding={{ ...mae_pad, t: 5, b: 0 }}
    point_tween={{ duration: 0 }}
    line_tween={{ duration: 0 }}
    style="height: 90px; min-height: 90px"
  >
    {#snippet tooltip({ x, y })}
      Hull distance: <strong>{format_num(x, `.4~f`)}</strong> eV/atom<br />
      Structures: <strong>{format_num(y, `,`)}</strong>
      <small>per {format_num(density_bin_width, `.3~f`)} eV/atom</small><br />
      <small>{format_num(unstable_share, `.0%`)} of the WBM test set is unstable (above 0)</small>
    {/snippet}
  </ScatterPlot>
  <ScatterPlot
    series={rolling_mae_series}
    fill_regions={peril_region}
    ref_lines={[window_bar, peril_label]}
    legend={null}
    x_axis={{ label: `E<sub>above MP hull</sub> (eV/atom)`, range: [-0.2, 0.2] }}
    y_axis={{ label: `Rolling MAE (eV/atom)`, range: [0, 0.1] }}
    padding={mae_pad}
    point_tween={{ duration: 0 }}
    line_tween={{ duration: 0 }}
    style="height: 420px"
  />
</div>
</LazyHydrate>

> @label:fig:rolling-mae-vs-hull-dist-models Universal potentials are more reliable classifiers because they exit the red triangle earliest. Lines show the rolling MAE on the WBM test set as a function of the energy to the convex hull of the MP training set (lower is better). Inside the large red 'triangle of peril', models are most likely to misclassify structures: while a model's rolling MAE stays inside the triangle, its mean error exceeds the distance to the convex hull, so if its error for a given prediction points towards the stability threshold at $E$<sub>above MP hull</sub> = 0, the average error flips the stability classification from true positive/negative to false negative/positive. The gray bar at the top left shows the width of the rolling window ({rolling_window} eV/atom) over which prediction errors are averaged, stepped every {rolling_step} eV/atom.

## Per-Element Model Error Heatmaps

<LazyHydrate>
{#if cum_models.length}<ElementErrorsPtableHeatmap models={cum_models.slice(0, 4)} />{/if}
</LazyHydrate>

</section>

<style>
  h2 {
    text-align: center;
  }
  /* stays in reach while scrolling through the plots it controls */
  .picker {
    position: sticky;
    top: 0;
    z-index: 6;
    padding: 4pt 0;
    background: var(--page-bg);
    /* room for the menu button */
    @media (max-width: 900px) {
      padding-left: 42px;
    }
  }
  section :is(h2, strong) {
    scroll-margin-top: 8em;
  }
  .two-col {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(min(100%, 320px), 1fr));
  }
  .inset {
    position: absolute;
    font-size: 0.75em;
    background: var(--page-bg);
    border: 1px solid var(--border);
  }
  /* grid, not a flex column: the plot frames' flex: 1 would override their fixed
  heights */
  .rolling-mae {
    display: grid;
    gap: 4px;
  }
</style>
