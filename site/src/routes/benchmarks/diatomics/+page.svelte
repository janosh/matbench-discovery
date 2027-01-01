<script lang="ts">
  import TestSet from '#lib/benchmark/TestSet.svelte'
  import TaskNavigation from '#lib/benchmark/TaskNavigation.svelte'
  import MetricsTable from '#lib/table/MetricsTable.svelte'
  import ModelSelect, { model_chip_style } from '#lib/ModelSelect.svelte'
  import {
    ACTIVE_MODELS,
    find_model,
    has_diatomics_curves,
    task_page_filters,
  } from '#lib/models.svelte.ts'
  import { ButtonGroup, Spinner } from 'svelte-widgets'
  import { CDS_CONFIG, DEFAULT_CDS_CONFIG } from '#lib/combined-scores.svelte.ts'
  import {
    DIATOMICS_METRICS,
    METADATA_COLS,
    scatter_axis_label,
    task_page_col_filter,
  } from '#lib/labels.ts'
  import DiatomicCurve from '#lib/plot/DiatomicCurve.svelte'
  import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import { static_legend } from '#lib/fig-helpers.ts'
  import { PlotLegend } from 'matterviz/plot'
  import ScoreWeights from '#lib/ScoreWeights.svelte'
  import { UrlModelSelection } from '#lib/model-selection.svelte.ts'
  import DiatomicsNote from './diatomics-note.md'
  import { element_data } from 'matterviz/element'
  import { SvelteSet } from 'svelte/reactivity'
  import type { PageData } from './$types'
  import {
    DFT_REF_COLORS,
    DiatomicCurveCache,
    ELEMENT_GROUPS,
    ElementGroupParam,
    make_plot_observer,
    tint_element_groups,
  } from './diatomics.svelte.ts'

  let { data }: { data: PageData } = $props()
  // resolve keys from the live MODELS so CDS re-weighting re-ranks the defaults
  let diatomic_models = $derived(data.diatomic_model_keys.map(find_model))
  let { reference_names } = $derived(data)
  // per-model curves load on demand: only the selected models' files are fetched
  const curve_cache = new DiatomicCurveCache()
  // keys are models or DFT references
  const model_for = (key: string) =>
    diatomic_models.find(({ model_key }) => model_key === key)
  const label_for = (key: string): string => model_for(key)?.model_name ?? key

  const col_filter = task_page_col_filter(...Object.values(DIATOMICS_METRICS))
  // cost-vs-fidelity Pareto: sweep wall time (x) vs CDS (y), size = model params,
  // color = training-set size (the two scaling levers)
  let plot = $state({
    x: DIATOMICS_METRICS.diatomics_run_time_sec.key,
    y: DIATOMICS_METRICS.diatomics_combined_score.key,
  })

  // best (highest) combined diatomics score (CDS) first: picks the default models
  let models_by_cds = $derived(
    diatomic_models.toSorted(
      (left, right) =>
        (right.metrics?.diatomics?.combined_score ?? -Infinity) -
        (left.metrics?.diatomics?.combined_score ?? -Infinity),
    ),
  )
  const color_for = (key: string): string =>
    DFT_REF_COLORS[key] ?? model_for(key)?.color ?? `#808080`
  const line_style_for = (key: string) => ({
    color: color_for(key),
    dash: model_for(key)?.dash,
    line_width: reference_names.includes(key) ? 2.5 : undefined,
  })

  const element_group = new ElementGroupParam()

  let selectable_keys = $derived([...reference_names, ...data.diatomic_model_keys])
  let selectable_options = $derived(
    selectable_keys.map((model_key) => ({
      label: `${label_for(model_key)}${reference_names.includes(model_key) ? ` (DFT)` : ``}`,
      value: model_key,
      style: model_chip_style(color_for(model_key)),
    })),
  )

  // DFT references plus the three highest CDS-ranked models with available curves.
  let default_selected_keys = $derived([
    ...reference_names,
    ...models_by_cds.slice(0, 3).map(({ model_key }) => model_key),
  ])

  const model_selection = new UrlModelSelection(() => ({
    options: selectable_options,
    defaults: default_selected_keys,
  }))
  let selected_model_keys = $derived(model_selection.values)
  let failed_keys = $derived(
    selected_model_keys.filter((key) => curve_cache.errors.has(key)),
  )
  let pending_keys = $derived(
    selected_model_keys.filter(
      (key) => !curve_cache.curves.has(key) && !curve_cache.errors.has(key),
    ),
  )
  const visible_diatomics = new SvelteSet<string>()
  const observe_plot = make_plot_observer(visible_diatomics)
  let diatomics_to_render = $derived(
    // Only diatomics where at least one model has data, or might once all curves are in
    element_data
      .filter(element_group.includes)
      .map(({ symbol }) => `${symbol}-${symbol}`)
      .filter((formula) =>
        pending_keys.length
          ? data.formulas.includes(formula)
          : curves_for_formula(formula).length,
      ),
  )

  const { filters, in_view } = task_page_filters(
    has_diatomics_curves,
    (params) => {
      model_selection.read(params)
      element_group.read(params)
    },
    () => [model_selection.url_entry, element_group.url_entry],
  )

  const curves_for_formula = (formula: string) =>
    selected_model_keys.flatMap((model_key) => {
      const model_curves = curve_cache.curves.get(model_key)
      const curve = model_curves?.[`homo-nuclear`][formula]
      if (!model_curves || !curve?.energies.length) return []
      return [
        {
          model_key,
          label: label_for(model_key),
          ...curve,
          // DFT references carry per-formula distances; models share one grid
          distances: curve.distances ?? model_curves.distances,
          ...line_style_for(model_key),
        },
      ]
    })
</script>

<h1 id="diatomics">Diatomics</h1>

<p>
  This task tests diatomic potential-energy curves for agreement with DFT, bond geometry,
  and physical consistency across interatomic separations.
</p>
<p>
  Reference data: <a href="#test-set">PBE and r2SCAN diatomic curves</a>. The combined
  diatomics score (CDS, higher is better) combines Accuracy, Geometry, Speed, and
  Physicality. Reference-relative scores use PBE.
</p>

<TaskNavigation />

<h2 id="leaderboard">Leaderboard</h2>
<p>
  <strong>Interpret with caution:</strong> PBE can be unreliable for stretched diatomics,
  and speed is measured on each model's own hardware (shown on hover), not normalized
  across hardware. Models marked * lack curves and are scored on their remaining elements.
  See <a href="#methodology">methodology</a> for reference quality checks and scoring
  exclusions.
</p>

<section class="full-bleed">
  <MetricsTable
    model_filter={has_diatomics_curves}
    {col_filter}
    default_sort={[
      { column: DIATOMICS_METRICS.diatomics_combined_score.key, dir: `desc` },
    ]}
    {filters}
    repro_task="diatomics" />
</section>

<ScoreWeights
  config={CDS_CONFIG}
  default_config={DEFAULT_CDS_CONFIG}
  title_label={DIATOMICS_METRICS.diatomics_combined_score} />

<h2 id="model-comparison" style="text-align: center">
  {@html scatter_axis_label(plot.y)} vs {@html scatter_axis_label(plot.x)}
</h2>
<p>
  This defaults to a cost-vs-fidelity Pareto: each model's full diatomic-sweep wall time
  against its CDS, with marker size showing model parameters and color the training-set
  size. Use the axis/color/size selectors to compare any pair of metrics and metadata.
</p>

<DynamicScatter
  models={ACTIVE_MODELS}
  model_filter={in_view}
  bind:x_key={plot.x}
  bind:y_key={plot.y}
  color_key={METADATA_COLS.n_training_materials.key}
  show_pareto_frontier
  style="height: 800px" />

<TestSet task="diatomics">
  <p>
    <a
      href="#diatomic-energy-curves"
      onclick={() => {
        model_selection.selected = selectable_options.filter((option) =>
          reference_names.includes(option.value),
        )
        element_group.key = `all`
      }}>
      Explore DFT reference curves
    </a>
    using the curve viewer below. Select models there to compare predictions.
  </p>
</TestSet>

<h2 id="diatomic-energy-curves" style="text-align: center">Diatomic Energy Curves</h2>

<div class="controls">
  <ButtonGroup
    label="Element group filter"
    class="element-group-filter"
    {@attach tint_element_groups}
    options={ELEMENT_GROUPS}
    bind:value={element_group.key} />

  <ModelSelect options={selectable_options} bind:value={model_selection.selected} />
</div>

<LazyHydrate>
  {#if failed_keys.length}
    <div class="curve-status" role="alert">
      Could not load curves for {failed_keys.map(label_for).join(`, `)}.
    </div>
  {/if}
  {#if pending_keys.length}
    <div class="curve-status">
      <Spinner text="Loading curves for {pending_keys.map(label_for).join(`, `)}..." />
    </div>
  {/if}

  <PlotLegend
    series_data={selected_model_keys.map((key, series_idx) => {
      const { color, dash } = line_style_for(key)
      const display_style = { line_color: color, line_dash: dash }
      return { label: label_for(key), visible: true, series_idx, display_style }
    })}
    {...static_legend}
    style="display: flex; flex-wrap: wrap; justify-content: center; gap: 2px 14px; margin: 0 auto 1em" />

  <div
    class="diatomics-grid bleed-1400"
    {@attach () => curve_cache.request(selected_model_keys)}>
    {#each diatomics_to_render as formula (formula)}
      {const curves = $derived(
        visible_diatomics.has(formula) ? curves_for_formula(formula) : [],
      )}
      <div
        class={[`diatomic-plot-shell`, { 'diatomic-plot-placeholder': !curves.length }]}
        {@attach observe_plot(formula)}>
        {#if curves.length}
          <DiatomicCurve {formula} {curves} style="height: 300px" />
        {:else}
          <h3 class="diatomic-plot-title">{formula}</h3>
        {/if}
      </div>
    {/each}
  </div>
</LazyHydrate>

<h2 id="methodology">Methodology</h2>
<DiatomicsNote />

<style>
  .curve-status {
    display: flex;
    justify-content: center;
  }
  h1 {
    margin: 0;
  }
  .controls {
    display: flex;
    flex-direction: column;
    align-items: center;
    gap: 1em;
    padding: 1em;
  }
</style>
