<script lang="ts">
import { format_num } from 'svelte-widgets/format'
  import box_data from '#figs/box-hull-dist-errors.jsonl'
  import cum_pr from '#figs/cumulative-precision-recall.jsonl'
  import hist_clf from '#figs/hist-clf-pred-hull-dist.jsonl'
  import roc from '#figs/roc-models.jsonl'
  import rolling_mae from '#figs/rolling-mae-vs-hull-dist.jsonl'
  import ModelSelect from '#lib/ModelSelect.svelte'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import { UrlModelSelection } from '#lib/model-selection.svelte.ts'
  import DATASETS from '$pkg/datasets.yml'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { dashed, labeled_vline, model_mae, order_models, static_legend } from '#lib/fig-helpers.ts'
  import { BarPlot, BoxPlot, PlotLegend, ScatterPlot } from 'matterviz/plot'
  import type { DataSeries, FillRegion, LegendItem, RefLine } from 'matterviz/plot'

  // payload models arrive pre-styled (fixed MODELS colors and dashes + discovery-F1-desc leaderboard
  // order) from the json_payload plugin. cumulative P/R keeps that default order; the rest
  // re-rank for their figure: box + rolling by discovery MAE (best first, rolling shows the 6
  // best by default), roc by AUC, hist-clf by each model's own payload F1.
  const cum_options = cum_pr.models.map(({ model_key, label, color, dash }) => ({
    value: model_key, label, color, dash
  }))
  const cum_selection = new UrlModelSelection(() => ({
    options: cum_options,
    defaults: cum_options.slice(0, 10).map(({ value }) => value),
    param: `cum_models`,
  }))
  const cum_models = $derived(
    cum_pr.models.filter(({ model_key }) => cum_selection.values.includes(model_key)),
  )
  // the best models' recall curves overlap except near their ends, which an inset enlarges
  const inset_x: [number, number] = [0.955 * cum_pr.n_stable, 1.02 * cum_pr.n_stable]
  const inset_y: [number, number] = [0.89, 0.955]
  const show_inset = $derived(cum_models.some(({ end: [x, , recall] }) =>
    x < inset_x[1] && recall > inset_y[0]
  ))
  const box_styled = order_models(box_data.models, model_mae)
  const box_options = box_styled.map(({ model_key, label, color }) => ({
    value: model_key, label, style: { selected: `--model-color: ${color}` }
  }))
  const box_selection = new UrlModelSelection(() => ({
    options: box_options,
    defaults: box_options.slice(0, 25).map(({ value }) => value),
    param: `box_models`,
  }))
  const box_series = $derived(
    box_styled
      .filter(({ model_key }) => box_selection.values.includes(model_key))
      .map(({ label, color, quantiles }) => ({ label, color, y: quantiles })),
  )
  const roc_styled = order_models(roc.models, (mdl) => -mdl.auc)
  const hist_clf_styled = order_models(hist_clf.models, (mdl) => -mdl.f1)
  const hist_options = hist_clf_styled.map(({ model_key, label, color }) => ({
    value: model_key, label, style: { selected: `--model-color: ${color}` }
  }))
  const hist_selection = new UrlModelSelection(() => ({
    options: hist_options,
    defaults: hist_options.slice(0, 4).map(({ value }) => value),
    param: `hist_models`,
    required: true,
  }))
  const hist_models = $derived(
    hist_clf_styled.filter(({ model_key }) => hist_selection.values.includes(model_key)),
  )
  bind_url_params((params) => {
    box_selection.read(params)
    cum_selection.read(params)
    hist_selection.read(params)
  }, () => [box_selection.url_entry, cum_selection.url_entry, hist_selection.url_entry])
  const rolling_styled = order_models(rolling_mae.models, model_mae).map(
    (mdl, idx) => ({ ...mdl, visible: idx < 6 }),
  )

  const legend_row = `display: flex; flex-wrap: wrap; justify-content: center; gap: 2px; margin: 0 auto 1em; user-select: none; --plot-legend-bg-color: none; --plot-legend-marker-width: 20px; --plot-legend-marker-margin: 0`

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
  const stable_count_ref = labeled_vline(
    cum_pr.n_stable,
    `Stable Materials`,
    `${format_num(cum_pr.n_stable, `,`)} stable materials`,
  )

  const roc_series: DataSeries[] = roc_styled.map(({ label, color, dash, auc, fpr, tpr }) => ({
    x: fpr,
    y: tpr,
    label: `${label} · AUC=${format_num(auc, `.2f`)}`,
    markers: `line` as const,
    line_style: { color, dash },
  }))

  // densify the 3-vertex triangle outline (y = |x|) so spline interpolation of the
  // line and fill region renders straight edges instead of a parabola
  const triangle_x = Array.from({ length: 201 }, (_, idx) => (idx - 100) / 100)
  const triangle = { x: triangle_x, y: triangle_x.map(Math.abs) }

  const rolling_mae_series: DataSeries[] = [
    // 'triangle of peril' outline; the fill region below shades its inside
    {
      ...triangle,
      id: `triangle`,
      label: `MAE > |E<sub>hull dist</sub>|`,
      markers: `line` as const,
      line_style: { color: `red`, width: 1.5 },
    },
    ...rolling_styled.map(({ label, color, dash, y, visible }) => ({
      x: rolling_mae.x,
      y,
      label,
      markers: `line` as const,
      line_style: { color, dash },
      visible: visible ?? true,
    })),
  ]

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
    // alpha in the color itself; fill_opacity doesn't reliably apply to plain colors
    fill: `rgba(255, 0, 0, 0.1)`,
    curve: `linear`,
  }]

  // bar as wide as the window each rolling MAE point averages over, drawn top left
  // where the plot is empty (inside y < |x|, outside the triangle of peril)
  const { rolling_window } = rolling_mae.identity.parameters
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

  const clf_classes = [
    { key: `tp`, label: `True Positive`, color: `lightseagreen` },
    { key: `fn`, label: `False Negative`, color: `orange` },
    { key: `fp`, label: `False Positive`, color: `lightsalmon` },
    { key: `tn`, label: `True Negative`, color: `dodgerblue` },
  ] as const

  // bars must be one bin wide: matterviz defaults bar_width to 0.5 data units, which for
  // ~0.011-wide hull-dist bins overlaps every bar into a solid block (and z-fights the
  // stacked colors). pin it to the bin spacing so adjacent bars touch without overlap.
  const hist_bin_width = hist_clf.bin_centers[1] - hist_clf.bin_centers[0]

  // one shared legend above all histograms, toggling a class in every panel;
  // square swatches match how BarPlot renders bar-series legend entries
  let clf_visible = $state(clf_classes.map(() => true))
  const clf_legend: LegendItem[] = $derived(
    clf_classes.map(({ label, color }, idx) => ({
      label,
      visible: clf_visible[idx],
      series_idx: idx,
      display_style: { symbol_type: `Square` as const, symbol_color: color },
    })),
  )
</script>

## Box Plot of Hull Distance Errors

<LazyHydrate>
<ModelSelect id="box-models" options={box_options} bind:value={box_selection.selected} select_all_option keep_selected_in_dropdown="checkboxes" />
<BoxPlot
series={box_series}
whisker_mode="minmax"
y_axis={{ label: `Error in E<sub>hull dist</sub> (eV/atom)`, format: `.3` }}
x_axis={{ tick_label: { rotation: 90 } }}
padding={{ b: 164 }}
show_controls={false}
style="height: 600px"
/>
</LazyHydrate>

> @label:fig:box-hull-dist-errors Box plot of interquartile ranges (IQR) of hull distance errors for each model. The 25 models with the lowest MAE are shown by default, in order of increasing MAE. Whiskers extend to the 5th and 95th percentiles; the horizontal line inside each box marks the median. Across all models, AlchemBERT has the largest median error (-0.053 eV/atom), Voronoi RF the highest IQR. Most medians are negative, i.e. biased towards predicting stability. The largest positive medians are those of MEGNet (0.017), ESNet (0.011) and CGCNN (0.007): their errors are biased towards predicting thermodynamic instability, so they predict fewer stable materials (see cumulative precision/recall in @fig:cumulative-precision-recall).

## Cumulative Precision and Recall

<LazyHydrate>
<div>
  <ModelSelect id="cumulative-models" options={cum_options} bind:value={cum_selection.selected} select_all_option keep_selected_in_dropdown="checkboxes">
    {#snippet children({ option: { label, color, dash } })}
      <!-- the chips double as the legend of both plots -->
      <svg width="24" height="4" style="margin-right: 5px"><line x2="24" y1="2" y2="2" stroke={color} stroke-width="2" stroke-dasharray={dash} /></svg>
      {label}
    {/snippet}
  </ModelSelect>
</div>
<div class="fig-grid two-col">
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

> @label:fig:cumulative-precision-recall Model precision and recall for thermodynamic stability classification as a function of the number of materials ranked from most to least stable by each model. The ten highest-F1 models are shown by default. The inset enlarges the gray box in the top right corner of the recall plot. The best current UIPs exceed 99% precision over their first 1k materials. This simulates discovery campaigns of different sizes, since a typical campaign ranks hypothetical materials by model-predicted hull distance from most to least stable and validates the most stable predictions first. A higher fraction of correct stable predictions means higher precision; fewer overlooked stable materials mean higher recall. Models perform better or worse depending on campaign length. UIPs offer significantly higher precision on shorter campaigns of ~20k or fewer validated materials (about 0.97 for the best after ~22k vs 0.33–0.41 for Voronoi RF and AlchemBERT) as they are less prone to false positive predictions among highly stable materials.

## Receiver Operating Characteristic (ROC) Curve

<LazyHydrate>
<ScatterPlot
series={roc_series}
legend={static_legend}
x_axis={{ label: `False Positive Rate`, range: [0, 1.05] }}
y_axis={{ label: `True Positive Rate`, range: [0, 1.05] }}
ref_lines={[{ type: `diagonal`, slope: 1, intercept: 0, style: { ...dashed, color: `gray` } }]}
point_tween={{ duration: 0 }}
line_tween={{ duration: 0 }}
style="height: 700px"
/>
</LazyHydrate>

> @label:fig:roc-models Receiver operating characteristic (ROC) curve for each model. TPR/FPR = true/false positive rate. FPR ($x$ axis) is the fraction of unstable structures classified as stable; TPR ($y$ axis) the fraction of stable structures classified as stable. The dashed diagonal is a random classifier. Materials a model made no prediction for rank last.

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
    ref_lines={[window_bar]}
    legend={{ ...static_legend, style: `--plot-legend-max-height: 60%` }}
    x_axis={{ label: `E<sub>above MP hull</sub> (eV/atom)`, range: [-0.2, 0.2] }}
    y_axis={{ label: `Rolling MAE (eV/atom)`, range: [0, 0.1] }}
    padding={mae_pad}
    point_tween={{ duration: 0 }}
    line_tween={{ duration: 0 }}
    style="height: 420px"
  />
</div>
</LazyHydrate>

> @label:fig:rolling-mae-vs-hull-dist-models Universal potentials are more reliable classifiers because they exit the red triangle earliest. Lines show the rolling MAE on the WBM test set as a function of the energy to the convex hull of the MP training set (lower is better). Inside the large red 'triangle of peril', models are most likely to misclassify structures: while a model's rolling MAE stays inside the triangle, its mean error exceeds the distance to the convex hull, so if its error for a given prediction points towards the stability threshold at $E$<sub>above MP hull</sub> = 0, the average error flips the stability classification from true positive/negative to false negative/positive. The gray bar at the top left shows the width of the rolling window (0.04 eV/atom) over which prediction errors are averaged, stepped every 0.005 eV/atom.

## Distribution of Model-Predicted Hull Distance

<LazyHydrate>
<ModelSelect id="histogram-models" options={hist_options} bind:value={hist_selection.selected} min_select={1} />
<PlotLegend
  class="clf-legend"
  series_data={clf_legend}
  on_toggle={(idx) => (clf_visible[idx] = !clf_visible[idx])}
  collapse_hidden={false}
  draggable={false}
  filterable={false}
  style={legend_row}
/>
<div class="fig-grid histogram-panels">
  {#each hist_models as model (model.model_key)}
  <figure>
    <figcaption style:--model-color={model.color}>{model.label} · F1={model.f1}</figcaption>
    <BarPlot
      series={clf_classes.map(({ key, label, color }, idx) => ({
        x: hist_clf.bin_centers,
        y: model[key],
        bar_width: hist_bin_width,
        label,
        color,
        visible: clf_visible[idx],
      }))}
      mode="stacked"
      x_axis={{ range: [-0.4, 0.4] }}
      y_axis={{ range: [0, 15_000], ticks: [0, 5000, 10_000, 15_000], format: `~s` }}
      bar={{ border_radius: 0 }}
      padding={{ t: 6 }}
      show_legend={false}
      show_controls={false}
      style="height: 240px"
    />
  </figure>
  {/each}
</div>
</LazyHydrate>

> @label:fig:hist-clf-pred-hull-dist-models Predicted hull distance colored by stability classification. The four highest-F1 models are selected by default; choose models to compare in descending F1 order. Orange and salmon bands show false negatives and false positives. False positives can lead to wasted DFT relaxations or synthesis attempts; false negatives represent missed stable materials. All panels use the same axes.

<style>
  h2 {
    text-align: center;
  }
  .fig-grid {
    display: grid;
    gap: 1em 1.5em;
  }
  .fig-grid.two-col {
    grid-template-columns: 1fr 1fr;
    column-gap: 0;
  }
  .inset {
    position: absolute;
    font-size: 0.75em;
    background: var(--page-bg);
    border: 1px solid var(--border);
  }
  .histogram-panels {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
  @media (max-width: 600px) {
    .histogram-panels {
      grid-template-columns: minmax(0, 1fr);
    }
  }
  .fig-grid figure {
    margin: 0;
  }
  .fig-grid figcaption {
    text-align: center;
    font-size: 0.9em;
    margin-bottom: 0.2em;
  }
  /* grid, not a flex column: the plot frames' flex: 1 would override their fixed
  heights and squeeze the legend out beside the plot */
  .rolling-mae {
    display: grid;
    gap: 4px;
  }
  :global(.clf-legend svg) {
    width: 20px;
    height: 20px;
  }
</style>
