<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import TestSet from '#lib/benchmark/TestSet.svelte'
  import TaskNavigation from '#lib/benchmark/TaskNavigation.svelte'
  import SymmetryExplorer from './SymmetryExplorer.svelte'
  import struct_rmsd_cdf from '#figs/struct-rmsd-cdf.jsonl'
  import sym_ops_diff from '#figs/sym-ops-diff-bar.jsonl'
  import MetricsTable from '#lib/table/MetricsTable.svelte'
  import type { Label, ModelData } from '#lib/types.ts'
  import ModelSelect, { model_chip_style } from '#lib/ModelSelect.svelte'
  import { ACTIVE_MODELS, find_model, task_page_filters } from '#lib/models.svelte.ts'
  import { by_benchmark_added_desc } from '#lib'
  import { order_models } from '#lib/fig-helpers.ts'
  import {
    ALL_METRICS,
    GEO_OPT_SYMMETRY_METRICS,
    HYPERPARAMS,
    METADATA_COLS,
    scatter_axis_label,
  } from '#lib/labels.ts'
  import { UrlModelSelection } from '#lib/model-selection.svelte.ts'
  import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import { min } from 'd3-array'
  import { BarPlot, ScatterPlot } from 'matterviz/plot'
  import GeoOptReadme from './geo-opt-readme.md'

  const columns: Label[] = [
    METADATA_COLS.model_name,
    ALL_METRICS.RMSD,
    ...Object.values(GEO_OPT_SYMMETRY_METRICS).map((col) => ({
      ...col,
      group: `Symmetry`,
    })),
    ...[
      HYPERPARAMS.struct_optimizer,
      HYPERPARAMS.max_steps,
      HYPERPARAMS.max_force,
      HYPERPARAMS.cell_filter,
      HYPERPARAMS.n_layers,
      HYPERPARAMS.graph_construction_radius,
    ].map((col, idx) => ({
      ...col,
      group: `Hyperparams`,
      sortable: true,
      visible: idx < 4,
    })),
  ].map((col) => ({
    ...col,
    // Geometry hyperparameters show their units in the header.
    label: col.unit
      ? `${col.label} <span style="font-weight: 200">(${col.unit})</span>`
      : col.label,
  }))

  // payload models arrive pre-styled (colors + discovery-F1-desc leaderboard order) from the
  // json_payload plugin; re-rank the two that want a different order (struct-rmsd by AUC
  // desc, sym-ops by symmetry-op-diff sigma asc).
  const struct_rmsd_sorted = order_models(struct_rmsd_cdf.models, (mdl) => -mdl.auc)
  const sym_ops_sorted = order_models(sym_ops_diff.models, (mdl) => mdl.sigma)
  let plot = $state({
    x: ALL_METRICS.RMSD.key,
    y: GEO_OPT_SYMMETRY_METRICS[`symmetry_recovery_1e-2`].key,
  })
  const plotted_rows = new Map(
    [...struct_rmsd_cdf.models, ...sym_ops_diff.models].map((row) => [
      row.model_key,
      row,
    ]),
  )
  // newest models first
  const selectable_options = [...plotted_rows.values()]
    .map(({ model_key, label }) => ({ label, model: find_model(model_key) }))
    .toSorted((left, right) => by_benchmark_added_desc(left.model, right.model))
    .map(({ label, model }) => ({
      label,
      value: model.model_key,
      style: model_chip_style(model.color ?? `#808080`),
    }))
  const model_selection = new UrlModelSelection(() => ({
    options: selectable_options,
    defaults: selectable_options.slice(0, 5).map(({ value }) => value),
  }))
  let selected_model_key_set = $derived(new Set(model_selection.values))
  let filtered_struct_rmsd_sorted = $derived(
    struct_rmsd_sorted.filter(({ model_key }) => selected_model_key_set.has(model_key)),
  )
  let filtered_sym_ops_sorted = $derived(
    sym_ops_sorted.filter(({ model_key }) => selected_model_key_set.has(model_key)),
  )

  const has_geo_opt_metrics = (model: ModelData) =>
    Number.isFinite(model.metrics?.geo_opt?.rmsd_auc)
  const { filters, in_view } = task_page_filters(
    has_geo_opt_metrics,
    model_selection.read,
    () => [model_selection.url_entry],
  )

  const n_min_relaxed_structures =
    min(
      ACTIVE_MODELS,
      ({ metrics }) => metrics?.geo_opt?.[`symprec=1e-2`]?.n_structures,
    ) ?? Infinity
</script>

{#snippet empty_note()}
  <p class="empty-note">No models selected. Pick models above to compare.</p>
{/snippet}

<GeoOptReadme>
  {#snippet task_navigation()}<TaskNavigation />{/snippet}
  {#snippet test_set()}<TestSet task="geo-opt" />{/snippet}
  {#snippet geo_opt_metrics_table()}
    <section class="full-bleed">
      <MetricsTable
        {filters}
        discovery_set="full_test_set"
        model_filter={has_geo_opt_metrics}
        column_labels={columns}
        default_sort={[{ column: ALL_METRICS.RMSD.key, dir: `desc` }]} />
    </section>
  {/snippet}
  {#snippet min_relaxed_structures()}
    {format_num(n_min_relaxed_structures)}
  {/snippet}
  {#snippet model_comparison_scatter()}
    <h3 id="metric-comparison" style="text-align: center">
      {@html scatter_axis_label(plot.y)} vs {@html scatter_axis_label(plot.x)}
    </h3>
    <p>
      The default view compares RMSD AUC (higher is better) with the fraction of DFT
      space-group changes recovered at <code>symprec=1e-2</code> (higher is better).
      Marker size defaults to model parameters and color to training-set size.
    </p>
    <DynamicScatter
      models={ACTIVE_MODELS}
      model_filter={in_view}
      bind:x_key={plot.x}
      bind:y_key={plot.y}
      color_key={METADATA_COLS.n_training_materials.key}
      show_pareto_frontier
      style="height: 800px" />
  {/snippet}
  {#snippet diagnostic_model_picker()}
    <div class="plot-controls bleed-1400">
      <ModelSelect options={selectable_options} bind:value={model_selection.selected} />
    </div>
  {/snippet}
  {#snippet struct_rmsd_cdf_models()}
    {#if filtered_struct_rmsd_sorted.length > 0}
      <LazyHydrate>
        <div
          class="rmsd-cdf"
          role="group"
          aria-label="RMSD CDF models: {filtered_struct_rmsd_sorted
            .map(({ label }) => label)
            .join(`, `)}">
          <ScatterPlot
            series={filtered_struct_rmsd_sorted.map(
              ({ label, auc, x, y, color, dash }) => ({
                x,
                y,
                label: `${label} · AUC=${auc}`,
                markers: `line` as const,
                line_style: { color, dash },
              }),
            )}
            x_axis={{ label: `RMSD (unitless)`, range: [0, 0.05] }}
            y_axis={{
              label: `Fraction of all WBM structures`,
              format: `.0%`,
              range: [0, 1],
            }}
            style="height: 420px" />
        </div>
      </LazyHydrate>
    {:else}
      {@render empty_note()}
    {/if}
  {/snippet}
  {#snippet sym_ops_diff_bar()}
    <LazyHydrate>
      <div class="sym-ops-list bleed-1400">
        {#each filtered_sym_ops_sorted as { label, sigma, x, y } (label)}
          <figure>
            <figcaption>{label} (σ={sigma})</figcaption>
            <BarPlot
              series={[{ x, y, label }]}
              y_axis={{ scale_type: `arcsinh` }}
              show_controls={false}
              style="height: 120px" />
          </figure>
        {:else}
          {@render empty_note()}
        {/each}
      </div>
    </LazyHydrate>
  {/snippet}
  {#snippet symmetry_explorer()}
    {#if selected_model_key_set.size}
      <LazyHydrate><SymmetryExplorer selected={selected_model_key_set} /></LazyHydrate>
    {:else}
      {@render empty_note()}
    {/if}
  {/snippet}
</GeoOptReadme>

<style>
  .plot-controls {
    display: flex;
    justify-content: center;
    margin-block: 1.5em;
  }
  .empty-note {
    grid-column: 1 / -1;
    text-align: center;
    opacity: 0.7;
  }
  .sym-ops-list {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(min(100%, 32rem), 1fr));
    gap: 2em;
    figure {
      margin: 0;
    }
    figcaption {
      text-align: center;
      font-size: 0.9em;
    }
  }
  @media (width >= 900px) {
    .sym-ops-list {
      grid-template-columns: repeat(2, minmax(0, 1fr));
    }
  }
</style>
