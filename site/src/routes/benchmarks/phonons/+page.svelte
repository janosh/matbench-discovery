<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import TestSet from '#lib/benchmark/TestSet.svelte'
  import TaskNavigation from '#lib/benchmark/TaskNavigation.svelte'
  import MetricsTable from '#lib/table/MetricsTable.svelte'
  import { by_benchmark_added_desc } from '#lib'
  import { ACTIVE_MODELS, task_page_filters } from '#lib/models.svelte.ts'
  import type { ModelData } from '#lib/types.ts'
  import { to_error } from 'svelte-widgets/utils'
  import { load_kappa_analysis, type KappaAnalysis } from '#lib/parity/kappa-parity.ts'
  import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
  import KappaParityPlot from '#lib/plot/KappaParityPlot.svelte'
  import { string_from_param } from 'svelte-widgets/browser'
  import {
    HYPERPARAMS,
    PHONON_METRICS,
    scatter_axis_label,
    task_page_visible_cols,
  } from '#lib/labels.ts'
  import { MultiSelect, Spinner } from 'svelte-widgets'
  import { onMount } from 'svelte'
  import KappaSrmeScatter from './KappaSrmeScatter.svelte'
  import PhononFreqParity from './PhononFreqParity.svelte'

  // Default column visibility: metadata, phonon metrics and the κ displacement step
  const visible_cols = task_page_visible_cols(
    ...Object.values(PHONON_METRICS),
    HYPERPARAMS.displacement_distance,
  )

  const kappa_srme = (model: ModelData): number =>
    model.metrics?.phonons?.kappa_103?.κ_SRME ?? Infinity
  const has_phonon_metrics = (model: ModelData): boolean =>
    Number.isFinite(kappa_srme(model))
  const leaderboard_models = ACTIVE_MODELS.filter(has_phonon_metrics)
  const default_selected_key =
    leaderboard_models.toSorted(
      (model_1, model_2) => kappa_srme(model_1) - kappa_srme(model_2),
    )[0]?.model_key ?? ``
  let selected_key = $state(default_selected_key)
  let selected_model = $derived(
    leaderboard_models.find((model) => model.model_key === selected_key),
  )

  // sort the Compare-model dropdown by κ_SRME (best first), name, or benchmark date
  type SortMode = `kappa` | `name` | `date`
  const sort_options: { mode: SortMode; label: string }[] = [
    { mode: `kappa`, label: `κSRME` },
    { mode: `name`, label: `A–Z` },
    { mode: `date`, label: `date added` },
  ]
  const default_sort_mode: SortMode = `kappa`
  // Axis selections also drive the model-comparison section title.
  let plot = $state({
    x: PHONON_METRICS.κ_SRE.key,
    y: PHONON_METRICS.κ_SRME.key,
  })
  const model_keys = new Set(leaderboard_models.map((model) => model.model_key))

  let sort_mode = $state<SortMode>(default_sort_mode)
  const sort_compare: Record<
    SortMode,
    (model_1: ModelData, model_2: ModelData) => number
  > = {
    kappa: (model_1, model_2) => kappa_srme(model_1) - kappa_srme(model_2),
    name: (model_1, model_2) => model_1.model_name.localeCompare(model_2.model_name),
    date: by_benchmark_added_desc,
  }
  let sorted_models = $derived(leaderboard_models.toSorted(sort_compare[sort_mode]))
  let kappa_analysis = $state.raw<KappaAnalysis>()
  let analysis_error = $state(``)
  onMount(() => {
    load_kappa_analysis()
      .then((analysis) => (kappa_analysis = analysis))
      .catch((error: unknown) => (analysis_error = to_error(error).message))
  })
  // per-material diagnostics (SRME scatter + frequency parity) for the selected model
  let selected_diagnostics = $derived(
    kappa_analysis?.models.find((entry) => entry.model_key === selected_key),
  )
  // Model options include the value currently used for sorting (except A–Z).
  let model_options = $derived(
    sorted_models.map((model) => {
      const srme = model.metrics?.phonons?.kappa_103?.κ_SRME
      const suffix = {
        name: ``,
        date: ` (${model.dates.benchmark_added})`,
        kappa: srme == null ? `` : ` (${format_num(srme, `.3~f`)})`,
      }[sort_mode]
      return {
        label: `${model.model_name}${suffix}`,
        value: model.model_key,
      }
    }),
  )

  const { filters, in_view } = task_page_filters(
    has_phonon_metrics,
    (params) => {
      selected_key = string_from_param(params, `model`, default_selected_key, model_keys)
      sort_mode = string_from_param(params, `model_sort`, default_sort_mode, sort_compare)
    },
    () => [
      [`model`, selected_key, default_selected_key],
      [`model_sort`, sort_mode, default_sort_mode],
    ],
  )

  const phonon_url = `https://github.com/atztogo/phonondb/blob/main/README.md#url-links-to-phono3py-finite-displacement-method-inputs-of-103-compounds-on-mdr-at-nims-pbe`
  const github_src_url = `https://github.com/janosh/matbench-discovery/blob/main/matbench_discovery`
</script>

<h1 id="mlff-phonon-modeling-metrics">MLFF Phonon Modeling Metrics</h1>

<p>
  This task evaluates how well ML force fields reproduce phonons and lattice thermal
  conductivity at 300 K.
</p>
<p>
  Reference data: <a href="#test-set">PhononDB PBE</a>. The headline κ<sub>SRME</sub> metric
  compares mode contributions before summation, from 0 (perfect) to 2 (maximum error); lower
  is better.
</p>

<TaskNavigation />

<h2 id="leaderboard">Leaderboard</h2>
<p>
  κ<sub>failed</sub> is the fraction of predictions whose κ<sub>SRME</sub> was censored to
  2 because of imaginary modes, broken symmetry, or invalid conductivity data. A valid κ<sub>
    SRME
  </sub>
  of 2 is not a failure. Im(ω) separately reports the fraction of materials with computed harmonic
  phonons that have imaginary modes; materials that failed before the harmonic step are left
  out of Im(ω) and counted in κ<sub>failed</sub>. W<sub>1</sub>(ω) takes their spectra
  from a separate phonon run or, if that failed too, scores them as if every frequency
  were zero.
</p>
<p>
  Δx<sub>κ</sub> is the atomic displacement each model used to compute force constants by
  finite differences. The PhononDB-PBE reference uses 0.03 Å. A few submissions were run
  with 0.01 Å and one with 0.05 Å; finite-difference third-order force constants depend on
  the step size, so their κ<sub>SRME</sub> is not strictly comparable with models run at 0.03
  Å. The prescribed value for future model submissions is 0.03 Å.
</p>
<section class="full-bleed">
  <MetricsTable
    model_filter={has_phonon_metrics}
    col_filter={(col) => visible_cols[col.key] ?? true}
    default_sort={[{ column: PHONON_METRICS.κ_SRME.key, dir: `asc` }]}
    {filters}
  />
</section>

<h2 id="model-comparison" style="text-align: center">
  Model Comparison: {@html scatter_axis_label(plot.y)} vs {@html scatter_axis_label(
    plot.x,
  )}
</h2>
<p>
  This defaults to κ<sub>SRME</sub> versus κ<sub>SRE</sub>: stronger models sit toward the
  lower left, while separation between the axes reveals cancellation across mode
  contributions. Use the selectors to compare other properties; clicking a point opens
  that model below.
</p>

<DynamicScatter
  models={ACTIVE_MODELS}
  model_filter={in_view}
  bind:x_key={plot.x}
  bind:y_key={plot.y}
  style="height: 800px"
  point_events={{
    onclick: ({ point }) => {
      const model_key = point.metadata?.model_key
      if (typeof model_key === `string` && model_keys.has(model_key)) {
        selected_key = model_key
      }
    },
  }}
/>

<h2 id="model-inspector">Model Inspector</h2>
{#if selected_model}
  <label class="kappa-model-select">
    View model:
    <MultiSelect
      options={model_options}
      min_select={1}
      mode="single"
      style="width: 22em; max-width: 100%; margin: 0"
      bind:value={
        () => model_options.find((option) => option.value === selected_key) ?? null,
        (selected_option) => {
          if (selected_option) selected_key = String(selected_option.value)
        }
      }
    />
    <select bind:value={sort_mode} aria-label="Sort models by">
      {#each sort_options as option (option.mode)}
        <option value={option.mode}>sort: {option.label}</option>
      {/each}
    </select>
  </label>

  <KappaParityPlot model={selected_model} />
  {#if kappa_analysis && selected_diagnostics}
    <h3 style="text-align: center; margin-top: 1.5em">
      Per-material κ<sub>SRME</sub> and phonon spectrum parity
    </h3>
    <p>
      Left: per-material κ<sub>SRME</sub> against DFT conductivity, colored by crystal
      system. Hollow markers are censored failures; valid κ<sub>SRME</sub> = 2 points stay
      filled. Right: quantile-quantile parity of the ML vs DFT phonon frequency spectra,
      colored by W₁(ω); points below the diagonal are too soft and points above are too
      stiff. Click a κ<sub>SRME</sub> point to compare all models on that material, or
      browse the
      <a href="/materials/phonons">per-material results</a>.
    </p>
    <div class="diagnostics-grid bleed-1400">
      <KappaSrmeScatter
        entry={selected_diagnostics}
        base={kappa_analysis}
        style="height: 420px"
      />
      <PhononFreqParity
        entry={selected_diagnostics}
        base={kappa_analysis}
        style="height: 420px"
      />
    </div>
  {:else if analysis_error}
    <div class="diagnostics-error" role="alert" style="overflow-wrap: anywhere">
      <p>Could not load per-material phonon diagnostics.</p>
      <button onclick={() => location.reload()}>Reload page</button>
      <details><summary>Asset details</summary>{analysis_error}</details>
    </div>
  {:else if kappa_analysis}
    <!-- analysis loaded but has no entry for this model: don't spin forever -->
    <p style="text-align: center; color: var(--text-color-muted)">
      No per-material phonon diagnostics available for {selected_model.model_name}.
    </p>
  {:else}
    <Spinner text="Loading per-material phonon diagnostics..." />
  {/if}
{/if}

<TestSet task="phonons" />

<h2 id="methodology">Methodology</h2>
<p>
  The <a href={phonon_url}>PhononDB PBE test set</a> contains 103 Materials Project crystals.
  After one simultaneous cell-and-site relaxation, finite-displacement forces yield second-
  and third-order force constants and each material's conductivity. The displacement listed
  in the table belongs to the conductivity run. Separate harmonic calculations can use another
  displacement. Their force files store the distance and displacement vectors used for each
  material.
</p>
<p>
  κ<sub>SRME</sub> compares mode contributions before summation, while κ<sub>SRE</sub>
  compares only the final scalar conductivity, where cancellation can hide errors. Both range
  from 0 (perfect) to 2 (maximum error), with lower values better. κ<sub>SRD</sub>
  retains the sign of the scalar error to show systematic under- or overprediction.
</p>
<p>
  κ<sub>SRME</sub> follows the method of
  <a href="https://arxiv.org/abs/2408.00755v4">Póta et al.</a>. See the implementations
  for
  <a href="{github_src_url}/phonons/thermal_conductivity.py">
    phonon and conductivity prediction
  </a>
  and <a href="{github_src_url}/metrics/phonons.py">metric evaluation</a>.
</p>

<style>
  .kappa-model-select {
    display: flex;
    flex-wrap: wrap;
    gap: 0.5em;
    align-items: center;
    justify-content: center;
    margin-top: 1em;
  }
  .diagnostics-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(min(100%, 25rem), 1fr));
    gap: 1em;
  }
</style>
