<script lang="ts">
  import TestSet from '#lib/benchmark/TestSet.svelte'
  import TaskNavigation from '#lib/benchmark/TaskNavigation.svelte'
  import MetricsTable from '#lib/table/MetricsTable.svelte'
  import DiscoverySetToggle from '#lib/DiscoverySetToggle.svelte'
  import { ACTIVE_MODELS, task_page_filters } from '#lib/models.svelte.ts'
  import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
  import { string_from_param } from 'svelte-widgets/browser'
  import * as labels from '#lib/labels.ts'
  import { DISCOVERY_SETS, type DiscoverySet, type ModelData } from '#lib/types.ts'
  import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
  import DiscoveryMetricFigs from './discovery-metric-figs.md'
  import ElementErrorsPtableHeatmap from './ElementErrorsPtableHeatmap.svelte'
  import HullConstructionNote from './hull-construction-note.md'

  const default_discovery_set: DiscoverySet = `unique_prototypes`
  // Axis selections also drive the model-comparison section title.
  let plot = $state({
    x: labels.ALL_METRICS.discovery_run_time_sec.key,
    y: labels.ALL_METRICS.F1.key,
  })
  const discovery_sets = new Set<DiscoverySet>(DISCOVERY_SETS)

  let discovery_set: DiscoverySet = $state(default_discovery_set)
  const has_discovery_metrics = (model: ModelData) =>
    model.metrics?.discovery?.[discovery_set] != null
  const { filters, in_view } = task_page_filters(
    has_discovery_metrics,
    (params) => {
      discovery_set = string_from_param(
        params,
        `set`,
        default_discovery_set,
        discovery_sets,
      )
    },
    () => [[`set`, discovery_set, default_discovery_set]],
    {}, // energy-only models are fully scored on discovery, so show them by default
  )
</script>

<h1 id="crystal-stability-prediction-metrics">Crystal Stability Prediction Metrics</h1>

<p>
  This task measures how effectively a model can triage hypothetical crystals for DFT
  validation. Models must identify structures that lie on or below a fixed DFT-computed
  Materials Project convex hull while minimizing costly false positives.
</p>
<p>
  Reference data: the <a href="#test-set">WBM test set</a>. F1 (higher is better) is the
  harmonic mean of precision and recall. Switch between the full test set and unique
  prototypes to compare overall accuracy against performance on the deduplicated, more
  out-of-distribution subset.
</p>

<TaskNavigation />

<h2 id="leaderboard">Leaderboard</h2>
<DiscoverySetToggle bind:selected={discovery_set} />
<section class="full-bleed">
  <MetricsTable
    col_filter={(col) =>
      [
        labels.METADATA_COLS.model_name,
        ...Object.values(labels.DISCOVERY_METRICS),
        labels.METADATA_COLS.links,
        labels.METADATA_COLS.benchmark_added,
      ].includes(col)
    }
    {discovery_set}
    model_filter={has_discovery_metrics}
    {filters}
    default_sort={[{ column: labels.ALL_METRICS.F1.key, dir: `desc` }]} />
</section>

<h2 id="model-comparison" style="text-align: center">
  {@html labels.scatter_axis_label(plot.y)} vs {@html labels.scatter_axis_label(plot.x)}
</h2>

<p>
  This defaults to a cost-vs-accuracy Pareto: the estimated wall time each model needs to
  relax the whole test set against its F1, colored by energy MAE. Models on the dashed
  line are the most accurate for their speed. Untimed models, including all energy-only
  ones, appear when you switch the x-axis to another property such as model size.
</p>

<!-- color by energy MAE: an orthogonal 3rd axis (the default color is F1, which is
already the y-axis here, so it wastes the color channel) -->
<DynamicScatter
  models={ACTIVE_MODELS}
  model_filter={in_view}
  bind:x_key={plot.x}
  bind:y_key={plot.y}
  color_key={labels.ALL_METRICS.MAE.key}
  show_pareto_frontier
  {discovery_set}
  style="height: 800px" />

<p>All plots below use the unique prototypes, whichever test set is selected above.</p>

<DiscoveryMetricFigs />

<h2 id="per-element-model-error-heatmaps" style="text-align: center">
  Per-Element Model Error Heatmaps
</h2>
<LazyHydrate>
  <ElementErrorsPtableHeatmap />
</LazyHydrate>

<h2 id="diagnostics">More diagnostics</h2>
<p>
  The <a href="/benchmarks/discovery/tmi">diagnostics page</a> shows the spread of each
  model's errors, ROC curves, how predicted hull distances split into true and false
  positives and negatives, and whether errors depend on how common an element is in the
  training data.
</p>

<TestSet task="discovery" />

<h2 id="methodology">Methodology</h2>
<HullConstructionNote />
