<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import box_data from '#figs/box-hull-dist-errors.jsonl'
  import hist_clf from '#figs/hist-clf-pred-hull-dist.jsonl'
  import roc from '#figs/roc-models.jsonl'
  import ModelSelect from '#lib/ModelSelect.svelte'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import { UrlModelSelection } from '#lib/model-selection.svelte.ts'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { dashed, model_mae, order_models, static_legend } from '#lib/fig-helpers.ts'
  import { BarPlot, BoxPlot, PlotLegend, ScatterPlot } from 'matterviz/plot'
  import type { DataSeries, LegendItem } from 'matterviz/plot'

  // payload models arrive pre-styled (fixed MODELS colors and dashes + discovery-F1-desc leaderboard
  // order) from the json_payload plugin. Each figure re-ranks them: box by discovery MAE (best
  // first), roc by AUC, hist-clf by each model's own payload F1.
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
  // for the caption
  const box_stats = box_styled.map(({ label, quantiles: [, lower, median, upper] }) => ({
    label, median, iqr: upper - lower
  }))
  const format_error = (error: number) => format_num(error, `.3f`)
  const [most_biased] = box_stats.toSorted(
    (row_a, row_b) => Math.abs(row_b.median) - Math.abs(row_a.median),
  )
  const [most_spread] = box_stats.toSorted((row_a, row_b) => row_b.iqr - row_a.iqr)
  const most_unstable = box_stats.toSorted((row_a, row_b) => row_b.median - row_a.median)
    .slice(0, 3).map(({ label, median }) => `${label} (${format_error(median)})`)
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
    hist_selection.read(params)
  }, () => [box_selection.url_entry, hist_selection.url_entry])

  const legend_row = `display: flex; flex-wrap: wrap; justify-content: center; gap: 2px; margin: 0 auto 1em; user-select: none; --plot-legend-bg-color: none; --plot-legend-marker-width: 20px; --plot-legend-marker-margin: 0`

  const roc_series: DataSeries[] = roc_styled.map(({ label, color, dash, auc, fpr, tpr }) => ({
    x: fpr,
    y: tpr,
    label: `${label} · AUC=${format_num(auc, `.2f`)}`,
    markers: `line` as const,
    line_style: { color, dash },
  }))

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

> @label:fig:box-hull-dist-errors Box plot of interquartile ranges (IQR) of hull distance errors for each model. The 25 models with the lowest MAE are shown by default, in order of increasing MAE. Whiskers extend to the 5th and 95th percentiles; the horizontal line inside each box marks the median. Across all models, {most_biased.label} has the largest median error ({format_error(most_biased.median)} eV/atom), {most_spread.label} the highest IQR. {box_stats.filter(({ median }) => median < 0).length} of {box_stats.length} medians are negative, i.e. biased towards predicting stability. The largest positive medians, biased towards predicting instability, are those of {new Intl.ListFormat(`en`).format(most_unstable)}.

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
<div class="histogram-panels">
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
  .histogram-panels {
    display: grid;
    gap: 1em 1.5em;
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
  @media (max-width: 600px) {
    .histogram-panels {
      grid-template-columns: minmax(0, 1fr);
    }
  }
  figure {
    margin: 0;
  }
  figcaption {
    text-align: center;
    font-size: 0.9em;
    margin-bottom: 0.2em;
  }
  :global(.clf-legend svg) {
    width: 20px;
    height: 20px;
  }
</style>
