<script lang="ts">
import { format_num } from 'svelte-widgets/format'
  import box_data from '#figs/box-hull-dist-errors.jsonl'
  import cum_pr from '#figs/cumulative-precision-recall.jsonl'
  import hist_clf from '#figs/hist-clf-pred-hull-dist.jsonl'
  import roc from '#figs/roc-models.jsonl'
  import rolling_mae from '#figs/rolling-mae-vs-hull-dist.jsonl'
  import ModelSelect from '#lib/ModelSelect.svelte'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { dashed, labeled_vline, model_mae, order_models, static_legend } from '#lib/fig-helpers.ts'
  import { BarPlot, BoxPlot, PlotLegend, ScatterPlot } from 'matterviz/plot'
  import type { DataSeries, FillRegion, LegendItem } from 'matterviz/plot'

  // payload models arrive pre-styled (stable MODELS colors + discovery-F1-desc leaderboard
  // order) from the json_payload plugin. cumulative P/R keeps that default order; the rest
  // re-rank for their figure: box + rolling by discovery MAE (best first, rolling shows the 6
  // best by default), roc by AUC, hist-clf by each model's own payload F1.
  const cum_styled = cum_pr.models
  const box_styled = order_models(box_data.models, model_mae)
  const roc_styled = order_models(roc.models, (mdl) => -mdl.auc)
  const hist_clf_styled = order_models(hist_clf.models, (mdl) => -mdl.f1)
  const hist_options = hist_clf_styled.map(({ model_key, label }) => ({ value: model_key, label }))
  const default_hist_models = hist_options.slice(0, 4)
  let hist_selected = $state(default_hist_models)
  const hist_models = $derived(hist_clf_styled.filter(({ model_key }) =>
    hist_selected.some(({ value }) => value === model_key)
  ))
  bind_url_params((params) => {
    const keys = params.get(`hist_models`)?.split(`,`)
    const selected = hist_options.filter(({ value }) => keys?.includes(value))
    hist_selected = selected.length ? selected : default_hist_models
  }, () => [[
    `hist_models`,
    hist_models.map(({ model_key }) => model_key).join(`,`),
    default_hist_models.map(({ value }) => value).join(`,`),
  ]])
  const rolling_styled = order_models(rolling_mae.models, model_mae).map(
    (mdl, idx) => ({ ...mdl, visible: idx < 6 }),
  )

  const legend_row = `display: flex; flex-wrap: wrap; justify-content: center; gap: 2px 14px; margin-bottom: 1em`

  // each model's cumulative precision/recall line plus a dot marking the end of its
  // stable-prediction ranking (= its total count of predicted-stable materials)
  const cumulative_series = (key: `precision` | `recall`): DataSeries[] =>
    cum_styled.flatMap(({ label, color, x, precision, recall, end }) => [
      {
        x,
        y: key === `precision` ? precision : recall,
        label,
        markers: `line` as const,
        line_style: { color },
      },
      {
        x: [end[0]],
        y: [end[key === `precision` ? 1 : 2]],
        markers: `points` as const,
        point_style: { fill: color, radius: 2.5 },
      },
    ])
  const stable_count_ref = labeled_vline(cum_pr.n_stable, `Stable Materials`)

  // one shared legend rendered once below both precision+recall plots (a per-plot legend
  // would sit under a single column and squish it). one entry per model line; the
  // unlabeled end-point dot series are intentionally excluded.
  const cum_pr_legend: LegendItem[] = cum_styled.map(({ label, color }, idx) => ({
    label,
    visible: true,
    series_idx: idx * 2,
    display_style: { line_color: color },
  }))

  const roc_series: DataSeries[] = roc_styled.map(({ label, color, auc, fpr, tpr }) => ({
    x: fpr,
    y: tpr,
    label: `${label} · AUC=${format_num(auc, `.2f`)}`,
    markers: `line` as const,
    line_style: { color },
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
    ...rolling_styled.map(({ label, color, y, visible }) => ({
      x: rolling_mae.x,
      y,
      label,
      markers: `line` as const,
      line_style: { color },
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

  // gray box as wide as the window each rolling MAE point averages over, drawn top left
  // where the plot is empty (inside y < |x|, outside the triangle of peril)
  const { rolling_window } = rolling_mae.identity.parameters
  const window_box: FillRegion = {
    label: `Rolling window (${rolling_window} eV/atom)`,
    lower: { type: `constant`, value: 0.088 },
    upper: { type: `constant`, value: 0.095 },
    x_range: [-0.19, -0.19 + rolling_window],
    fill: `rgba(128, 128, 128, 0.5)`,
  }

  const clf_classes = [
    { key: `tp`, label: `True Positive`, color: `lightseagreen` },
    { key: `fn`, label: `False Negative`, color: `orange` },
    { key: `fp`, label: `False Positive`, color: `lightsalmon` },
    { key: `tn`, label: `True Negative`, color: `dodgerblue` },
  ] as const

  // bars must be one bin wide: matterviz defaults bar_width to 0.5 data units, which for
  // ~0.007-wide hull-dist bins overlaps every bar into a solid block (and z-fights the
  // stacked colors). pin it to the bin spacing so adjacent bars touch without overlap.
  const hist_bin_width = hist_clf.bin_centers[1] - hist_clf.bin_centers[0]

  // one shared legend above all histograms (the classes are identical across panels);
  // square swatches match how BarPlot renders bar-series legend entries
  const clf_legend: LegendItem[] = clf_classes.map(({ label, color }, idx) => ({
    label,
    visible: true,
    series_idx: idx,
    display_style: { symbol_type: `Square` as const, symbol_color: color },
  }))
</script>

## Box Plot of Hull Distance Errors

<LazyHydrate>
<BoxPlot
series={box_styled.map(({ label, color, quantiles }) => ({ label, color, y: quantiles }))}
whisker_mode="minmax"
y_axis={{ label: `Error in E<sub>hull dist</sub> (eV/atom)`, format: `.3` }}
x_axis={{ tick_label: { rotation: 90 } }}
padding={{ b: 164 }}
show_controls={false}
style="height: 600px"
/>
</LazyHydrate>

> @label:fig:box-hull-dist-errors Box plot of interquartile ranges (IQR) of hull distance errors for each model. Whiskers extend to the 5th and 95th percentiles; the horizontal line inside each box marks the median. BOWSR has the largest median error (-0.058 eV/atom), Voronoi RF the highest IQR. Most medians are negative, i.e. biased towards predicting stability. The largest positive medians are those of MEGNet (0.017), ESNet (0.011) and CGCNN (0.007): their errors are biased towards predicting thermodynamic instability, so they predict fewer stable materials (see cumulative precision/recall in @fig:cumulative-precision-recall).

## Cumulative Precision and Recall

<LazyHydrate>
<div class="fig-grid two-col">
  <figure>
    <figcaption>Precision</figcaption>
    <ScatterPlot
      series={cumulative_series(`precision`)}
      y_axis={{ range: [0, 1] }}
      ref_lines={[stable_count_ref]}
      legend={null}
      style="height: 360px"
    />
  </figure>
  <figure>
    <figcaption>Recall</figcaption>
    <ScatterPlot
      series={cumulative_series(`recall`)}
      y_axis={{ range: [0, 1] }}
      ref_lines={[
        { type: `segment`, p1: [0, 0], p2: [cum_pr.n_stable, 1], style: dashed },
        stable_count_ref,
      ]}
      legend={null}
      style="height: 360px"
    />
  </figure>
</div>
<PlotLegend series_data={cum_pr_legend} {...static_legend} style={legend_row} />
</LazyHydrate>

> @label:fig:cumulative-precision-recall Model precision and recall for thermodynamic stability classification as a function of the number of materials ranked from most to least stable by each model. The best current UIPs exceed 99% precision over their first 1k materials. This simulates discovery campaigns of different sizes, since a typical campaign ranks hypothetical materials by model-predicted hull distance from most to least stable and validates the most stable predictions first. A higher fraction of correct stable predictions means higher precision; fewer overlooked stable materials mean higher recall. Models perform better or worse depending on campaign length. UIPs offer significantly higher precision on shorter campaigns of ~20k or fewer validated materials (about 0.97 for the best after ~22k vs 0.32–0.45 for Voronoi RF and BOWSR) as they are less prone to false positive predictions among highly stable materials.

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

> @label:fig:roc-models Receiver operating characteristic (ROC) curve for each model. TPR/FPR = true/false positive rate. FPR ($x$ axis) is the fraction of unstable structures classified as stable; TPR ($y$ axis) the fraction of stable structures classified as stable. The dashed diagonal is a random classifier.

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
  />
  <ScatterPlot
    series={rolling_mae_series}
    fill_regions={[...peril_region, window_box]}
    legend={{ ...static_legend, style: `--plot-legend-max-height: 30%` }}
    x_axis={{ label: `E<sub>above MP hull</sub> (eV/atom)`, range: [-0.2, 0.2] }}
    y_axis={{ label: `Rolling MAE (eV/atom)`, range: [0, 0.1] }}
    padding={mae_pad}
    point_tween={{ duration: 0 }}
    line_tween={{ duration: 0 }}
    style="height: 700px"
  />
</div>
</LazyHydrate>

> @label:fig:rolling-mae-vs-hull-dist-models Universal potentials are more reliable classifiers because they exit the red triangle earliest. Lines show the rolling MAE on the WBM test set as a function of the energy to the convex hull of the MP training set (lower is better). Inside the large red 'triangle of peril', models are most likely to misclassify structures: while a model's rolling MAE stays inside the triangle, its mean error exceeds the distance to the convex hull, so if its error for a given prediction points towards the stability threshold at $E$<sub>above MP hull</sub> = 0, the average error flips the stability classification from true positive/negative to false negative/positive. The gray box at the top left shows the width of the rolling window (0.04 eV/atom) over which prediction errors are averaged, stepped every 0.005 eV/atom.

## Distribution of Model-Predicted Hull Distance

<LazyHydrate>
<div class="histogram-selector">
  <label for="histogram-models">Models</label>
  <ModelSelect id="histogram-models" options={hist_options} bind:value={hist_selected} min_select={1} />
</div>
<PlotLegend
series_data={clf_legend}
{...static_legend}
style={legend_row}
/>
<div class="fig-grid histogram-panels">
  {#each hist_models as model (model.model_key)}
  <figure>
    <figcaption>{model.label} · F1={model.f1}</figcaption>
    <BarPlot
      series={clf_classes.map(({ key, label, color }) => ({
        x: hist_clf.bin_centers,
        y: model[key],
        bar_width: hist_bin_width,
        label,
        color,
      }))}
      mode="stacked"
      x_axis={{ range: [-0.4, 0.4] }}
      y_axis={{ range: [0, 18_000], format: `~s` }}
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
  }
  .histogram-selector {
    display: grid;
    gap: 0.4em;
    margin-bottom: 1em;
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
  .fig-grid.two-col figcaption {
    margin-top: -0.5em;
  }
  /* grid, not a flex column: the plot frames' flex: 1 would override their fixed
  heights and squeeze the legend out beside the plot */
  .rolling-mae {
    display: grid;
    gap: 1.5em;
  }
</style>
