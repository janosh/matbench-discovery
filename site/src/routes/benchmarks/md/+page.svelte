<script lang="ts">
  import TestSet from '#lib/benchmark/TestSet.svelte'
  import TaskNavigation from '#lib/benchmark/TaskNavigation.svelte'
  import MetricsTable from '#lib/table/MetricsTable.svelte'
  import type { ModelData } from '#lib/types.ts'
  import { ACTIVE_MODELS, task_page_filters } from '#lib/models.svelte.ts'
  import {
    MD_METRICS,
    METADATA_COLS,
    scatter_axis_label,
    task_page_visible_cols,
  } from '#lib/labels.ts'
  import { CMDS_CONFIG, DEFAULT_CMDS_CONFIG } from '#lib/combined-scores.svelte.ts'
  import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
  import ScoreWeights from '#lib/ScoreWeights.svelte'
  import MdNote from './md-note.md'

  // show only MD metrics and metadata columns
  const visible_cols = task_page_visible_cols(...Object.values(MD_METRICS))

  const has_md_metrics = (model: ModelData) =>
    Number.isFinite(model.metrics?.md?.vdos_error)

  // Public cost-vs-fidelity view, sorted by CMDS (highest first).
  let plot = $state({
    x: MD_METRICS.md_run_time_sec.key,
    y: MD_METRICS.md_combined_score.key,
  })

  const { filters, in_view } = task_page_filters(has_md_metrics)
</script>

<h1 id="molecular-dynamics-metrics">
  Molecular Dynamics Metrics <span class="beta-badge">beta</span>
</h1>

<p>
  This task tests how well ML force fields reproduce structural, thermodynamic, and
  vibrational observables of ab-initio molecular dynamics (AIMD) between 300 and 1500 K.
</p>
<p>
  Reference data: <a href="#test-set">DynaMat</a>. The combined molecular dynamics score
  (CMDS, higher is better) combines trajectory fidelity with rollout speed. Speed is the
  measured or estimated rollout time on one GPU per model. Hover over a time to see the
  GPU and timing source. Scores do not adjust for hardware differences.
</p>

<TaskNavigation />

<h2 id="leaderboard">Leaderboard</h2>
<p>
  <strong>Preliminary:</strong> the reference set and metrics are evolving, so rankings
  may change. Private-label energy and force errors are diagnostics, excluded from CMDS.
  {#if !ACTIVE_MODELS.some(has_md_metrics)}
    No models have reported MD metrics yet.
  {/if}
</p>

<section class="full-bleed">
  <MetricsTable
    model_filter={has_md_metrics}
    col_filter={(col) => visible_cols[col.key] ?? true}
    default_sort={[{ column: MD_METRICS.md_combined_score.key, dir: `desc` }]}
    {filters}
    repro_task="md"
  />
</section>

<ScoreWeights
  config={CMDS_CONFIG}
  default_config={DEFAULT_CMDS_CONFIG}
  title_label={MD_METRICS.md_combined_score}
/>

<h2 id="model-comparison" style="text-align: center">
  {@html scatter_axis_label(plot.y)} vs {@html scatter_axis_label(plot.x)}
</h2>
<p>
  This defaults to a cost-vs-fidelity Pareto: each model's total rollout wall time against
  its CMDS, with marker size showing model parameters and color the training-set size. Use
  the axis/color/size selectors to compare any pair of metrics: the ADF and vDOS errors
  range from 0% (perfect match with the AIMD reference) to a 100% cap: as different from
  the reference as a featureless angular distribution (ADF), or displaced by at least the
  reference's own spectral width (vDOS). Column tooltips give the exact definitions.
</p>

<DynamicScatter
  models={ACTIVE_MODELS}
  model_filter={in_view}
  bind:x_key={plot.x}
  bind:y_key={plot.y}
  color_key={METADATA_COLS.n_training_materials.key}
  show_pareto_frontier
  style="height: 800px"
/>

<TestSet task="md" />

<h2 id="methodology">Methodology</h2>
<p>
  Each model runs 20 ps NVT simulations from the same initial structures and thermodynamic
  conditions as the reference first-principles trajectories, with each reference's own
  time step, thermostat and thermostat time constant. The resulting trajectories are
  compared via radial distribution functions (RDF), angular distribution functions (ADF),
  pressure distributions from the stress tensor trace, and the vibrational density of
  states (vDOS) obtained from the velocity autocorrelation function, all over the time
  window both trajectories cover after dropping the same leading equilibration interval (1
  ps, at most a quarter of the window) from each. 8 of DynaMat's 17 references are scored:
  the others join independent runs, are too short to tell models apart, never reach
  equilibrium, or are molecular crystals being recomputed. By default, CMDS weights the
  vDOS (30%), pressure (30%) and ADF (20%) errors and rollout speed (20%); RDF is shown
  but left out of CMDS since it tracks the vDOS and ADF errors closely. Energy-fluctuation
  and force RMSEs are shown as maintainer-computed private-label diagnostics when
  available, but they are excluded from CMDS.
</p>
<MdNote />

<style>
  .beta-badge {
    font-size: 0.45em;
    font-weight: 600;
    text-transform: uppercase;
    letter-spacing: 0.08em;
    vertical-align: middle;
    padding: 2px 7px;
    border-radius: 5px;
    color: orange;
    background: color-mix(in oklab, orange 18%, transparent);
    border: 1px solid color-mix(in oklab, orange 45%, transparent);
  }
</style>
