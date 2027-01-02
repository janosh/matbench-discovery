<script lang="ts">
  import { sort_url_entry, type RowData, type TableSort } from 'svelte-widgets/table'
  import { comparison } from '#lib/model-comparison.svelte.ts'
  import DiscoverySetToggle from '#lib/DiscoverySetToggle.svelte'
  import MetricsTable from '#lib/table/MetricsTable.svelte'
  import { DISCOVERY_SETS } from '#lib/types.ts'
  import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
  import ScoreWeights from '#lib/ScoreWeights.svelte'
  import {
    ALL_METRICS,
    DIATOMICS_METRICS,
    DISCOVERY_METRICS,
    GEO_OPT_SYMMETRY_METRICS,
    HYPERPARAMS,
    MD_METRICS,
    METADATA_COLS,
    PHONON_METRICS,
  } from '#lib/labels.ts'
  import { metric_value } from '#lib/metrics.ts'
  import { is_finite_number } from 'matterviz/utils'
  import { ACTIVE_MODELS, task_page_filters } from '#lib/models.svelte.ts'
  import { string_from_param } from 'svelte-widgets/browser'
  import type { DiscoverySet, Label, ModelData } from '#lib/types.ts'
  import { ButtonGroup, Icon } from 'svelte-widgets'
  import { ChevronCollapse, ChevronExpand } from 'svelte-widgets/icons'
  import { slide } from 'svelte/transition'
  import { tick, untrack } from 'svelte'
  import { register_commands } from '#lib/commands.svelte.ts'

  // discovery columns shown only on the task's own page
  const supplementary_hidden = new Set(
    [
      DISCOVERY_METRICS.Recall,
      DISCOVERY_METRICS.RMSE,
      DISCOVERY_METRICS.discovery_run_time_sec,
    ].map((metric) => metric.key),
  )
  const metadata_keys = new Set([
    ...Object.values(METADATA_COLS).map((col) => col.key),
    HYPERPARAMS.model_params.key,
    HYPERPARAMS.graph_construction_radius.key,
  ])
  const col_presets = {
    Discovery: Object.values(DISCOVERY_METRICS),
    'Geo Opt': Object.values(GEO_OPT_SYMMETRY_METRICS),
    Phonons: Object.values(PHONON_METRICS),
    MD: Object.values(MD_METRICS),
    Diatomics: Object.values(DIATOMICS_METRICS),
  }
  type ColPreset = keyof typeof col_presets
  const default_col_preset: ColPreset = `Discovery`
  const col_preset_names = Object.keys(col_presets) as ColPreset[]
  const preset_expansions: Partial<Record<ColPreset, string>> = {
    'Geo Opt': `Geometry Optimization`,
    MD: `Molecular Dynamics`,
  }
  const preset_primary_metrics: Record<ColPreset, Label> = {
    Discovery: DISCOVERY_METRICS.F1,
    'Geo Opt': ALL_METRICS.RMSD,
    Phonons: PHONON_METRICS.κ_SRME,
    MD: MD_METRICS.md_combined_score,
    Diatomics: DIATOMICS_METRICS.diatomics_combined_score,
  }
  // CPS and one headline metric per task stay visible across presets.
  const headline_metric_keys = new Set(
    [ALL_METRICS.CPS, ...Object.values(preset_primary_metrics)].map(
      (metric) => metric.key,
    ),
  )
  const default_sort_for = (preset: ColPreset): TableSort => {
    const metric =
      preset === `Discovery` ? ALL_METRICS.CPS : preset_primary_metrics[preset]
    return { column: metric.key, dir: metric.better === `lower` ? `asc` : `desc` }
  }
  const col_preset_options = col_preset_names.map((name) => ({
    value: name,
    label: name,
    tooltip: `Focus the table on ${preset_expansions[name] ?? name} metrics`,
  }))

  let col_preset = $state<ColPreset>(default_col_preset)
  const preset_metric_keys = $derived(
    new Set([...headline_metric_keys, ...col_presets[col_preset].map((col) => col.key)]),
  )
  let discovery_set: DiscoverySet = $state(`unique_prototypes`)
  // collapsed, the table renders only its first page (pager hidden): sorting, filters and
  // heatmap colors still see every model, while hydrating 25 instead of all rows roughly
  // halves the landing page's startup task. Keep in sync with nth-child(26) below.
  const n_collapsed_rows = 25
  let table_expanded = $state(false)
  let table_section = $state<HTMLElement>()
  let table_animating = false
  // rows can't transition in or out, so animate the section's height instead: expanding
  // renders the rows and grows from the collapsed height, collapsing shrinks while the rows
  // are still shown and drops them once the animation ends
  const toggle_table = async () => {
    const section = table_section
    const reduced_motion = matchMedia(`(prefers-reduced-motion: reduce)`).matches
    if (table_animating) return
    // filters can leave no rows to reveal or hide (the button hides then, its ⌘K command stays)
    if (!section || reduced_motion || table_rows.length <= n_collapsed_rows) {
      table_expanded = !table_expanded
      return
    }
    table_animating = true
    const expand = !table_expanded
    let animation: Animation | undefined
    try {
      const from = section.offsetHeight
      let to = from
      if (expand) {
        table_expanded = true
        await tick()
        to = section.offsetHeight
      } else {
        // row bottoms, not summed row heights, which double-count collapsed borders
        const rows = section.querySelectorAll(`table.data-table > tbody > tr`)
        const bottom = (idx: number) => rows[idx].getBoundingClientRect().bottom
        to -= bottom(rows.length - 1) - bottom(n_collapsed_rows - 1)
      }
      animation = section.animate(
        [
          { height: `${from}px`, overflowY: `clip` },
          { height: `${to}px`, overflowY: `clip` },
        ],
        { duration: 400, easing: `cubic-bezier(0.2, 0, 0, 1)`, fill: `forwards` },
      )
      await animation.finished
    } finally {
      // a failed or canceled animation must still finish the toggle and release the lock
      table_expanded = expand
      await tick()
      animation?.cancel()
      table_animating = false
    }
  }
  register_commands(() => [
    ...col_preset_names.map((preset) => ({
      id: `preset-${preset}`,
      label: `${preset} columns`,
      group: `Leaderboard`,
      keywords: [`preset`, preset_expansions[preset] ?? preset],
      action: () => (col_preset = preset),
    })),
    {
      id: `toggle-table`,
      label: table_expanded ? `Show top ${n_collapsed_rows} models` : `Show all models`,
      group: `Leaderboard`,
      keywords: [`expand`, `collapse`, `table`, `rows`],
      action: toggle_table,
    },
  ])
  // a plot pick (or ?compare= link) ranked below the collapsed rows would highlight no
  // visible row, so new picks expand the table (old ones don't, so it can still collapse)
  let table_rows = $state<RowData[]>([])
  let seen_picks = new Set<string>()
  $effect(() => {
    if (!table_rows.length) return
    const hidden = table_rows.slice(n_collapsed_rows).some(({ model_key }) => {
      const key = `${model_key}`
      return comparison.keys.has(key) && !seen_picks.has(key)
    })
    seen_picks = new Set(comparison.keys)
    if (hidden) untrack(() => !table_expanded && toggle_table())
  })
  // MetricsTable reads and writes the sort's URL param; a preset change re-sorts only while the
  // table still shows the previous preset's default, so a column the user picked sticks
  let sort = $state<TableSort[]>([default_sort_for(default_col_preset)])
  let sort_preset: ColPreset = default_col_preset
  const shows_default_sort = (preset: ColPreset): boolean => {
    const { column, dir } = default_sort_for(preset)
    return sort.length === 1 && sort[0].column === column && sort[0].dir === dir
  }

  const valid_sets = new Set(DISCOVERY_SETS)
  const read_url_params = (params: URLSearchParams) => {
    const next_preset = string_from_param(
      params,
      `preset`,
      default_col_preset,
      col_presets,
    )
    sort_preset = next_preset
    discovery_set = string_from_param(params, `set`, `unique_prototypes`, valid_sets)
    col_preset = next_preset
    // the table read its sort param first and replaced a missing or invalid one with the
    // previous preset's default
    if (sort_url_entry(`sort`, sort, [])[1] !== params.get(`sort`))
      sort = [default_sort_for(next_preset)]
  }

  // Each task view includes only models with its headline metric.
  let has_preset_data = $derived((model: ModelData) =>
    is_finite_number(
      metric_value(model, preset_primary_metrics[col_preset], discovery_set),
    ),
  )
  const { filters } = task_page_filters(
    (model) => has_preset_data(model),
    read_url_params,
    () => [
      [`preset`, col_preset, default_col_preset],
      [`set`, discovery_set, `unique_prototypes`],
    ],
  )
</script>

<h1 id="matbench-discovery">
  <img src="/favicon.svg" alt="Matbench Discovery Logo" width="60" height="60" />
  Matbench Discovery
</h1>

<p class="intro">
  Compare machine-learning models across
  <a href="/benchmarks">atomistic modeling tasks</a>.
</p>

<figure id="metrics-table">
  <div class="toggle-row">
    <span>Column presets:</span>
    <ButtonGroup
      bind:value={col_preset}
      label="Column presets"
      options={col_preset_options}
      tooltip_options={{ placement: `top` }}
      on_change={() => {
        if (shows_default_sort(sort_preset)) sort = [default_sort_for(col_preset)]
        sort_preset = col_preset
      }} />
  </div>
  <!-- the test-set selector only affects discovery metrics, so only show it in the
  Discovery preset where those columns are visible -->
  {#if col_preset === `Discovery`}
    <div class="toggle-row" in:slide={{ duration: 250 }}>
      <span>Discovery test set:</span>
      <DiscoverySetToggle bind:selected={discovery_set} />
    </div>
  {/if}

  <!-- surface the MD beta warning right at the table when MD columns are shown -->
  {#if col_preset === `MD`}
    <p class="task-note">
      <strong>MD is in beta.</strong> These metrics are preliminary and may change.
      <a href="/benchmarks/md">About this task →</a>
    </p>
  {/if}

  <section
    class={[`full-bleed`, { collapsed: !table_expanded }]}
    bind:this={table_section}>
    <MetricsTable
      col_filter={(col) =>
        metadata_keys.has(col.key)
          ? col.visible !== false
          : preset_metric_keys.has(col.key) && !supplementary_hidden.has(col.key)
      }
      {discovery_set}
      column_preset={col_preset}
      default_sort={[default_sort_for(col_preset)]}
      model_filter={has_preset_data}
      pagination={!table_expanded && { page_size: n_collapsed_rows }}
      bind:sort
      bind:visible_rows={table_rows}
      {filters} />
  </section>
  <button
    type="button"
    class="expand-table"
    aria-expanded={table_expanded}
    onclick={toggle_table}>
    <Icon icon={table_expanded ? ChevronCollapse : ChevronExpand} />
    {table_expanded ? `Show top ${n_collapsed_rows}` : `Show all models`}
  </button>

  <figcaption>
    <section id="score-weights" aria-label="Adjust score weights">
      <ScoreWeights />
    </section>
  </figcaption>
</figure>

<section class="plot-section" aria-labelledby="cps-progress-over-time">
  <h2 id="cps-progress-over-time">CPS Progress Over Time</h2>
  <p>
    Each dot is a model. The dashed line tracks the best score so far. Click a dot to
    highlight it.
  </p>
  <DynamicScatter
    models={ACTIVE_MODELS}
    model_filter={filters.matches}
    {discovery_set}
    x_key={METADATA_COLS.benchmark_added.key}
    y_key={ALL_METRICS.CPS.key}
    show_pareto_frontier />
</section>

<section class="plot-section" aria-labelledby="cps-pareto-front">
  <h2 id="cps-pareto-front">CPS Pareto Frontier (Overall Score vs Model Cost)</h2>
  <p>
    Estimated wall time on one A100 to relax the
    <a href="/benchmarks/discovery">discovery</a> test set. Models on the dashed line have
    the best score for their speed. Untimed models are not shown.
  </p>
  <DynamicScatter
    models={ACTIVE_MODELS}
    model_filter={filters.matches}
    {discovery_set}
    x_key={DISCOVERY_METRICS.discovery_run_time_sec.key}
    y_key={ALL_METRICS.CPS.key}
    url_prefix="cost"
    show_pareto_frontier />
</section>

<section id="about-benchmark" aria-labelledby="about-matbench-discovery">
  <h2 id="about-matbench-discovery">About Matbench Discovery</h2>
  <p>
    This benchmark compares accuracy, robustness, and computational cost across
    <a href="/benchmarks/discovery">crystal discovery</a>,
    <a href="/benchmarks/geo-opt">geometry optimization</a>,
    <a href="/benchmarks/phonons">phonons</a>,
    <a href="/benchmarks/md">molecular dynamics</a>, and
    <a href="/benchmarks/diatomics">diatomics</a>. Rankings help you explore trade-offs;
    they are not a complete assessment or an endorsement of a model.
  </p>
  <p>
    Crystal stability is evaluated against a
    <a href="/benchmarks/discovery#convex-hull-construction-in-matbench-discovery">
      convex hull
    </a>
    built from
    <a
      href="https://docs.materialsproject.org/methodology/materials-methodology/calculation-details">
      DFT
    </a>
    reference energies.
  </p>
  <p>
    Riebesell, J., Goodall, R.E.A., Benner, P. et al.
    <a href="https://doi.org/10.1038/s42256-025-01055-1">
      A framework to evaluate machine learning crystal stability predictions.
    </a>
    <i>Nature Machine Intelligence</i> 7, 836–847 (2025).
  </p>
</section>

<style>
  h1 {
    margin-block: -1.2em 0.35em;
    display: flex;
    align-items: center;
    justify-content: center;
    gap: 7pt;
    /* clear the fixed menu button */
    @media (max-width: 600px) {
      margin-top: 0;
    }
  }
  h1 img {
    filter: brightness(0.8);
  }
  figure {
    margin: 0;
    display: grid;
    grid-template-columns: minmax(0, 1fr);
    gap: 1ex;
  }
  .toggle-row {
    display: flex;
    flex-wrap: var(--wrap-balance);
    --btn-group-flex-wrap: var(--wrap-balance);
    align-items: center;
    justify-content: center;
    gap: 8pt;
    font-size: smaller;
  }
  .intro {
    text-align: center;
    color: var(--text-color-muted);
    margin: 0 0 1.8em;
  }
  figcaption {
    font-size: 0.9em;
  }
  section.collapsed :global(.pagination) {
    display: none;
  }
  /* nothing to expand when filters leave at most n_collapsed_rows models (collapsed, the
  pager only exists when there is a second page) */
  section:is(
      .collapsed:not(:has(.pagination)),
      :not(.collapsed):not(:has(table.data-table > tbody > tr:nth-child(26)))
    )
    + .expand-table {
    display: none;
  }
  .expand-table {
    justify-self: center;
    display: flex;
    align-items: center;
    gap: 4pt;
    font-size: 0.85em;
    background: none;
    color: var(--text-color-muted);
    &:hover {
      color: var(--text-color);
    }
  }
  .plot-section {
    margin-block-start: 2.5em;
    > h2 {
      margin-block-end: 0.4em;
      text-align: center;
    }
    > p {
      text-align: center;
      color: var(--text-color-muted);
      margin-block-start: 0;
    }
  }
</style>
