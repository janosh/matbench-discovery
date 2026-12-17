<script lang="ts">
  import { UNANSWERED_NOTE } from '#lib/table/rows.ts'
  import { JsonTree } from 'svelte-widgets/json-tree'
  import { format_num } from 'svelte-widgets/format'
  import Logo from '#lib/Logo.svelte'
  import type { Author } from '#lib/types.ts'
  import { comparison } from '#lib/model-comparison.svelte.ts'
  import DATASETS from '$pkg/datasets.yml'
  import MODELING_TASKS from '$pkg/modeling-tasks.yml'
  import { model_metric_ranks, rank_color, RANKED_METRICS } from '#lib/rankings.ts'
  import PtableInset from '#lib/PtableInset.svelte'
  import {
    architecture_labels,
    cost_annotation,
    discovery_task_tooltips,
    get_nested_value,
    metric_value,
    missing_metric_reason,
    model_role_from_targets,
    openness_text,
    targets_tooltips,
  } from '#lib/metrics.ts'
  import { is_finite_number } from 'matterviz/utils'
  import { has_energy_parity_model } from '#lib/parity/energy-parity.ts'
  import { has_kappa_parity_model } from '#lib/parity/kappa-parity.ts'
  import EnergyParityPlot from '#lib/plot/EnergyParityPlot.svelte'
  import KappaParityPlot from '#lib/plot/KappaParityPlot.svelte'
  import {
    ACTIVE_MODELS,
    get_pred_file_urls,
    MODELS,
    successor_chain,
  } from '#lib/models.svelte.ts'
  import { error } from '@sveltejs/kit'
  import pkg from '#site/package.json'
  import type { ChemicalElement } from 'matterviz'
  import { ButtonGroup, CopyButton, Icon, Popover } from 'svelte-widgets'
  import {
    Article,
    Calendar,
    CalendarCheck,
    Directory,
    Docs,
    DOI,
    Download,
    Email,
    Forest,
    Globe,
    ORCID,
    GitHub,
    Graph,
    MissingMetadata,
    NeuralNetwork,
    PullRequest,
    PyPI,
    Scale,
    Versions,
  } from 'svelte-widgets/icons'
  import { format_relative_time, get_org_logo, MD_METRICS } from '#lib/labels.ts'
  import { humanize, plural } from 'matterviz/labels'
  import { HeatmapTable } from 'matterviz/table'
  import { ColorBar } from 'matterviz/plot'
  import { PeriodicTable, TableInset } from 'matterviz/periodic-table'
  import type { D3InterpolateName } from 'matterviz/colors'
  import { tooltip } from 'svelte-widgets/attachments'
  import { SvelteSet } from 'svelte/reactivity'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { string_from_param } from 'svelte-widgets/browser'
  import type { LoadStatus } from '#lib/asset-loader.ts'
  import { parse_dependency_spec } from '#lib/environment.ts'
  import { per_element_each_errors as per_elem_each_errors } from '#lib/per-element-errors.ts'
  import type { PageData } from './$types'

  type ModelInfoItem = readonly [label: string, value: string, notation?: string]

  let { data }: { data: PageData } = $props()

  // per-system MD breakdown: columns shown only when present in the CSV (older
  // pred files lack n_atoms/cost provenance; pressure is NaN for stress-less systems)
  const md_metric_cols = [
    MD_METRICS.md_rdf_error,
    MD_METRICS.md_adf_error,
    MD_METRICS.md_vdos_error,
    MD_METRICS.md_pressure_mae,
    MD_METRICS.md_pressure_wasserstein,
    MD_METRICS.md_energy_rmse,
    MD_METRICS.md_force_rmse,
    MD_METRICS.md_run_time_sec,
    MD_METRICS.md_max_gpu_mem_gb,
  ].map(({ key, property, label, unit, better, format }) => ({
    id: property ?? key, // per-system CSV columns use the YAML property names
    label: `${label} (${unit})`,
    better: better ?? undefined,
    format,
  }))
  const md_col_defs = [
    { id: `system`, label: `System`, pin: `left` as const },
    { id: `temperature_kelvin`, label: `T (K)`, format: `.0f` },
    { id: `n_atoms`, label: `Atoms`, format: `.0f` },
    ...md_metric_cols,
  ]
  let md_rows = $derived(data.md_per_system ?? [])
  let md_cols = $derived(
    md_col_defs.filter((col) => md_rows.some((row) => col.id in row)),
  )

  // static: this page has no color-scale picker (see /benchmarks/discovery/tmi for one)
  const color_scale: D3InterpolateName = `interpolateViridis`
  let active_element: ChemicalElement | null = $state(null)
  // energy-parity tab bar: only the active plot is visible; a tab's plot mounts on
  // first activation and stays mounted (hidden) after, so toggling never reloads
  const energy_parity_options = [
    { value: `e-form`, label: `ML vs DFT Formation Energies` },
    { value: `each`, label: `ML vs DFT Convex Hull Distance` },
  ] as const
  type EnergyTab = (typeof energy_parity_options)[number][`value`]
  const default_energy_tab = energy_parity_options[0].value
  const energy_tab_values = new Set<EnergyTab>(
    energy_parity_options.map((option) => option.value),
  )
  let energy_parity_tab = $state<EnergyTab>(default_energy_tab)
  const mounted_energy_tabs = new SvelteSet<EnergyTab>([default_energy_tab])
  // per-tab load status, reported by each EnergyParityPlot (drives button spinners)
  let energy_parity_statuses = $state<Partial<Record<EnergyTab, LoadStatus>>>({})
  $effect(() => {
    mounted_energy_tabs.add(energy_parity_tab)
  })
  let model = $derived(
    MODELS.find(({ model_key }) => model_key === data.model_key) ??
      error(404, `Model "${data.model_key}" not found`),
  )
  const task_metrics = RANKED_METRICS.filter((metric) => metric.rank_href !== `/`)
  const task_key = (href: string) => href.replace(`/benchmarks/`, ``)
  const diagnostic_values = new Set([
    ``,
    ...task_metrics.map((metric) => task_key(metric.rank_href)),
  ])
  let diagnostic_task = $state(``)
  bind_url_params(
    (params) => {
      energy_parity_tab = string_from_param(
        params,
        `energy_tab`,
        default_energy_tab,
        energy_tab_values,
      )
      diagnostic_task = string_from_param(params, `diagnostic`, ``, diagnostic_values)
    },
    () => [
      [`energy_tab`, energy_parity_tab, default_energy_tab],
      [`diagnostic`, diagnostic_task, ``],
    ],
  )
  const has_task_results = (task: string) => {
    const results = get_nested_value(model, `metrics.${task.replaceAll(`-`, `_`)}`)
    return Boolean(
      results &&
      typeof results === `object` &&
      Object.keys(results).some(
        (key) => ![`status`, `reason`, `reproducibility`].includes(key),
      ),
    )
  }
  // the selected task, when it has diagnostics to render below
  let shown_metric = $derived(
    has_task_results(diagnostic_task)
      ? task_metrics.find((metric) => task_key(metric.rank_href) === diagnostic_task)
      : undefined,
  )
  // Each leaderboard reads a different param: geo-opt/phonons select diagnostic models,
  // diatomics' curve picker replaces its whole selection (so keep the DFT references),
  // and discovery/MD highlight the model's table row via the comparison selection.
  const leaderboard_query = (task: string, key: string): string =>
    task === `geo-opt`
      ? `models=${key}`
      : task === `phonons`
        ? `model=${key}`
        : task === `diatomics`
          ? `models=PBE,r2SCAN,${key}`
          : `compare=${[...new Set([...comparison.keys, key])].join(`,`)}`
  // Registry tests enforce a shared calculator for every declared phonon protocol.
  let runner_command = $derived(
    model.hyperparams?.evaluation?.phonons
      ? `uv run scripts/run_phonons.py --model ${model.model_key} --print-cmd --dry-run`
      : undefined,
  )
  // Rank against the active leaderboard cohort and track live score weights.
  let ranks = $derived(model_metric_ranks(model.model_key, ACTIVE_MODELS, RANKED_METRICS))
  let comparing = $derived(comparison.keys.has(model.model_key))
  let n_others = $derived(comparison.keys.size - (comparing ? 1 : 0))
  let env_packages = $derived(
    data.details.environment.dependencies
      .map(parse_dependency_spec)
      .toSorted((dep_a, dep_b) =>
        dep_a.name.localeCompare(dep_b.name, `en`, { sensitivity: `base` }),
      ),
  )
  let added_ago = $derived(
    model.dates.benchmark_added ? format_relative_time(model.dates.benchmark_added) : ``,
  )
  // rendered in order; links whose href isn't an http(s) URL are skipped. Tooltips only
  // where the label alone doesn't say it (acronyms)
  let external_links = $derived([
    [model.repo, `Repo`, GitHub, undefined],
    [model.paper, `Paper`, Article, undefined],
    [model.docs, `Docs`, Docs, undefined],
    [model.doi, `DOI`, DOI, `Digital Object Identifier`],
    [
      model.dirname
        ? `${pkg.repository}/tree/HEAD/matbench_discovery/models/${model.dirname}`
        : undefined,
      `Files`,
      Directory,
      undefined,
    ],
    [model.pypi, `PyPI`, PyPI, undefined],
    [model.pr_url, `PR`, PullRequest, `View pull request`],
    [model.checkpoint_url, `Checkpoint`, Download, undefined],
  ] as const)
  let model_role = $derived(model_role_from_targets(model.targets))
  let model_info_groups: Record<string, ModelInfoItem[]> = $derived({
    Specifications: [
      [
        `Architecture`,
        model.architecture_types.map((arch) => architecture_labels[arch]).join(`, `),
      ],
      [`Outputs`, targets_tooltips[model.targets], model.targets],
      [`Openness`, openness_text(model.openness)],
    ],
    'Discovery protocol': [
      [`Training`, discovery_task_tooltips[model.train_task], model.train_task],
      [`Evaluation`, discovery_task_tooltips[model.test_task], model.test_task],
    ],
  })

  let missing_preds = $derived(model.metrics?.discovery?.full_test_set?.missing_preds)
</script>

{#snippet author_brief(author: Author)}
  {@const { name, email, orcid, affiliation, url, github } = author}
  {@const org_logo = affiliation ? get_org_logo(affiliation) : undefined}
  {@const author_links = [
    [email ? `mailto:${email}` : undefined, `Email`, Email],
    [orcid, `ORCID`, ORCID],
    [url, `Website`, Globe],
    [github, `GitHub`, GitHub],
  ] as const}
  <span>
    <span title={affiliation}>{name}</span>
    {#if affiliation}&ensp;<small>{affiliation}</small>{/if}
    {#if org_logo}&nbsp;<Logo logo={org_logo} />{/if}
    {#each author_links as [href, label, icon] (label)}
      {#if href}
        <a
          {href}
          aria-label={label}
          style={label === `Email` ? `font-size: 1.1em; padding-right: 0.2em` : undefined}
        >
          <Icon {icon} />
        </a>
      {/if}
    {/each}
  </span>
{/snippet}

<div class="model-detail">
  <h1 style="font-size: 2.5em; margin: 0; overflow-wrap: anywhere">{model.model_name}</h1>

  {#if model.lifecycle !== `active`}
    {@const [successor, ...later] = successor_chain(model)}
    {@const latest = later.at(-1)}
    <p class="lifecycle-banner" role="note">
      This model is <strong>{model.lifecycle}</strong>{#if successor}
        {` by `}<a href="/models/{successor.model_key}">
          {successor.model_name}
        </a>{#if latest}
          {` (latest: `}<a href="/models/{latest.model_key}">
            {latest.model_name}
          </a>){/if}{/if}
      and is not ranked on the leaderboards.
    </p>
  {/if}

  <section class="meta-info">
    <span>
      <Icon icon={Versions} />
      Version: {#if model.repo?.startsWith(`http`) && model.model_version}
        <a
          href="{model.repo}/releases/tag/{model.model_version}"
          target="_blank"
          rel="noopener noreferrer"
        >
          {model.model_version}
        </a>
      {:else}
        {model.model_version ?? `Unknown`}
      {/if}
    </span>

    <span title={added_ago} {@attach tooltip()}>
      <Icon icon={Calendar} />
      Added: {model.dates.benchmark_added ?? `Unknown`}
    </span>

    {#if model.dates.paper_published}
      <span title={format_relative_time(model.dates.paper_published)} {@attach tooltip()}>
        <Icon icon={CalendarCheck} /> Published: {model.dates.paper_published}
      </span>
    {/if}

    <span title={format_num(model.model_params, `,`)} {@attach tooltip()}>
      <Icon icon={NeuralNetwork} />
      {format_num(model.model_params, `.3~s`)}
      parameters
    </span>

    {#if model.n_estimators > 1}
      <span><Icon icon={Forest} /> Ensemble of {model.n_estimators} models</span>
    {/if}

    {#if model.pypi}
      {@const install_cmd = `uv pip install ${new URL(model.pypi).pathname.split(`/`)[2]}`}
      <!-- same command on every model page: keep it out of the site search index -->
      <code style="padding: 0 4pt; place-content: center" data-pagefind-ignore>
        {install_cmd}
        <CopyButton content={install_cmd} />
      </code>
    {/if}
  </section>

  <section class="links" data-pagefind-ignore {@attach tooltip()}>
    <button
      class:selected={comparing}
      onclick={() => comparison.open_with(model.model_key)}
    >
      <Icon icon={Scale} />
      {#if comparing && n_others > 0}
        Comparing with {plural(n_others, `other`)}
      {:else}
        Compare with…
      {/if}
    </button>
    {#each external_links as [href, label, icon, title] (label)}
      {#if href?.startsWith(`http`)}
        <a {href} target="_blank" rel="noopener noreferrer" {title}>
          <Icon {icon} />
          {label}
        </a>
      {/if}
    {/each}
    {#if model.metrics}
      {@const pred_files = get_pred_file_urls(model)}
      {#if pred_files.length > 0}
        <Popover aria-label="Prediction files">
          {#snippet trigger(trigger_props)}
            <button type="button" {...trigger_props}>
              <Icon icon={Graph} /> Predictions
            </button>
          {/snippet}
          {#each pred_files as { name, url, size } (url)}
            <a
              href={url}
              target="_blank"
              rel="noopener noreferrer"
              style="display: block"
            >
              {@html name}
              {#if size}<small>({format_num(size, `.3~s`)}B)</small>{/if}
            </a>
          {/each}
        </Popover>
      {/if}
    {/if}
  </section>

  <section class="overview" aria-labelledby="model-overview">
    <h2 id="model-overview">Model overview</h2>
    <p>{model_role.label}: {targets_tooltips[model.targets]}.</p>
    {#if is_finite_number(model.CPS)}
      <p>
        <a href="/">CPS {format_num(model.CPS, `.3`)}</a> combines discovery, geometry optimization,
        and phonons. Inspect individual task results below.
      </p>
    {/if}
    <dl class="licenses">
      {#each [`code`, `checkpoint`] as const as kind (kind)}
        {@const license_url = model.license[`${kind}_url`]}
        <div>
          <dt>{kind === `code` ? `Code` : `Checkpoint`} license</dt>
          <dd>
            {#if license_url}
              <a href={license_url}>{model.license[kind]}</a>
            {:else}
              {model.license[kind]}
            {/if}
          </dd>
        </div>
      {/each}
    </dl>
    <p style="font-size: 0.9em; color: var(--text-secondary)">
      Licenses are as declared by the submitter. Training dataset terms are listed
      separately below.
    </p>
  </section>

  <section class="rank-card" aria-label="Task evaluations">
    {#each task_metrics as metric (metric.key)}
      {@const task = task_key(metric.rank_href)}
      {@const available = has_task_results(task)}
      {@const value = metric_value(model, metric)}
      {@const rank_entry = ranks.find((entry) => entry.metric.key === metric.key)}
      {@const cost = is_finite_number(value) ? cost_annotation(model, metric) : undefined}
      <Popover trigger_mode="hover" trap_focus={false} aria-label="Metric rank">
        {#snippet trigger(trigger_props)}
          <a
            href={available ? `?diagnostic=${task}#diagnostics` : metric.rank_href}
            aria-current={available && diagnostic_task === task ? `true` : undefined}
            onclick={(event) => {
              if (
                !available ||
                event.metaKey ||
                event.ctrlKey ||
                event.shiftKey ||
                event.altKey
              )
                return
              event.preventDefault()
              diagnostic_task = task
              document.getElementById(`diagnostics`)?.scrollIntoView()
            }}
            {...trigger_props}
          >
            <span class="metric-label">{@html metric.label}</span>
            {#if is_finite_number(value)}
              <strong>{format_num(value, metric.format ?? `.3`)}</strong>
              {#if rank_entry}
                <small style:color={rank_color(rank_entry.rank, rank_entry.n_models)}>
                  #{rank_entry.rank}/{rank_entry.n_models}
                </small>
              {/if}
            {:else}
              <small>{available ? `Score unavailable` : `No results`}</small>
            {/if}
          </a>
        {/snippet}
        {#if rank_entry}
          Ranked <strong>{rank_entry.rank} of {rank_entry.n_models}</strong> active models
          with this metric.<br />
        {/if}
        {#if is_finite_number(value)}
          {@html metric.description ?? ``}
          {#if cost}<br />{cost}{/if}
        {:else}
          {missing_metric_reason(model, metric)}
        {/if}
      </Popover>
    {/each}
  </section>

  {#if !shown_metric}
    <p class="rank-hint">Click a task score to show this model's diagnostics below.</p>
  {/if}

  <section class="model-info" aria-labelledby="model-info">
    <h2 id="model-info">Model info</h2>
    <div class="info-grid">
      {#each Object.entries(model_info_groups) as [label, items] (label)}
        <div>
          <h3 class="toc-exclude">{label}</h3>
          <dl aria-label={label}>
            {#each items as [key, value, notation] (key)}
              <div>
                <dt>{key}</dt>
                <dd>
                  {value}
                  {#if notation}
                    <span class="notation">
                      {@html notation.replace(/_(.)/g, `<sub>$1</sub>`)}
                    </span>
                  {/if}
                </dd>
              </div>
            {/each}
          </dl>
        </div>
      {/each}
    </div>
  </section>

  <h2 id="training-set">Training set</h2>
  <section class="training-set">
    {#each model.training_sets as dataset_key (dataset_key)}
      {@const { n_structures, name, slug, n_materials, license } = DATASETS[dataset_key]}
      <p>
        <a href="/data/{slug}">{name}</a>:
        <span
          title={n_structures == null
            ? `Structure count not reported`
            : format_num(n_structures, `,`)}
          {@attach tooltip()}
        >
          <strong>
            {n_structures === null ? `Unknown number of` : format_num(n_structures)}
          </strong>
        </span>
        structures
        {#if typeof n_materials == `number`}
          from <span title={format_num(n_materials, `,`)} {@attach tooltip()}>
            <strong>{format_num(n_materials)}</strong>
          </span> materials
        {/if}
        <small> · {license}</small>
      </p>
    {/each}
  </section>

  <section id="diagnostics" aria-label="Task diagnostics">
    {#if shown_metric}
      {#if model.lifecycle === `active`}
        <p class="diagnostic-context">
          <a
            href="{shown_metric.rank_href}?{leaderboard_query(
              diagnostic_task,
              model.model_key,
            )}"
          >
            Open {@html shown_metric.label} leaderboard and task details
          </a>
        </p>
      {/if}
      {#if diagnostic_task === `discovery`}
        <section class="discovery-detail">
          <h2
            id="discovery-energy-and-convex-hull-diagnostics"
            style="text-align: center"
          >
            <a href="/benchmarks/discovery">Discovery</a>: energy and convex hull
            diagnostics
          </h2>
          <!-- segmented tab bar controls the parity plot; the active button shows a
          spinner while its plot's data is still loading -->
          <div class="energy-parity-controls">
            {#if has_energy_parity_model(model.model_key)}
              <ButtonGroup
                class="energy-parity-tabs"
                bind:value={energy_parity_tab}
                label="Energy parity diagnostics"
                options={energy_parity_options.map((option) => ({
                  ...option,
                  loading:
                    (energy_parity_tab === option.value &&
                      energy_parity_statuses[option.value] !== `ready` &&
                      energy_parity_statuses[option.value] !== `error`) ||
                    undefined,
                }))}
              />
            {/if}
            {#if missing_preds != undefined && DATASETS.WBM.n_structures !== null}
              <span
                class="missing-preds"
                {@attach tooltip({
                  content: `Out of ${format_num(DATASETS.WBM.n_structures, `,`)} WBM structures, ${format_num(missing_preds, `,`)} have missing or filtered-out discovery predictions.`,
                })}
              >
                <Icon icon={MissingMetadata} />
                Missing preds: {format_num(missing_preds, `,.0f`)}
                {#if missing_preds != 0}
                  <small>
                    ({format_num(missing_preds / DATASETS.WBM.n_structures, `.3~%`)})
                  </small>
                {/if}
              </span>
            {/if}
          </div>
          {#each energy_parity_options as { value: energy_kind } (energy_kind)}
            {#if has_energy_parity_model(model.model_key) && mounted_energy_tabs.has(energy_kind)}
              <EnergyParityPlot
                hidden={energy_parity_tab !== energy_kind}
                {model}
                {energy_kind}
                onstatus={(status) => (energy_parity_statuses[energy_kind] = status)}
              />
            {/if}
          {/each}

          {#if model.model_key in per_elem_each_errors}
            {@const raw_heatmap = per_elem_each_errors[model.model_key]}
            {@const heatmap_values = Object.fromEntries(
              Object.entries(raw_heatmap).filter(
                (entry): entry is [string, number] => entry[1] !== null,
              ),
            )}
            <h3 id="per-element-convex-hull-distance-errors" class="toc-exclude">
              Per-element convex hull distance errors
            </h3>
            <PeriodicTable
              {heatmap_values}
              color_scale={{ scheme: color_scale, value_range: [0, null] }}
              bind:active_element
              tile_props={{ float_fmt: `.2f` }}
              show_photo={false}
              missing={{ color: `var(--ptable-missing-bg)` }}
            >
              {#snippet inset()}
                <TableInset style="align-content: center">
                  <div style="height: 2em">
                    {#if active_element}
                      <PtableInset
                        element={active_element}
                        elem_counts={heatmap_values}
                        show_percent={false}
                        unit="<small style='font-weight: lighter;'>eV/atom</small>"
                      />
                    {/if}
                  </div>
                  <ColorBar
                    title="Fraction-weighted mean |E<sub>ML,hull</sub> - E<sub>DFT,hull</sub>| (eV/atom)"
                    title_side="top"
                    color_scale={{
                      scheme: color_scale,
                      value_range: [0, Math.max(0, ...Object.values(heatmap_values))],
                    }}
                    style="width: 80%; margin: 0 2em"
                  />
                </TableInset>
              {/snippet}
            </PeriodicTable>
          {/if}
        </section>
      {:else if diagnostic_task === `geo-opt`}
        <h2>Geometry optimization</h2>
        <p>Relaxed-structure agreement with the WBM DFT references.</p>
      {:else if diagnostic_task === `phonons`}
        {#if has_kappa_parity_model(model.model_key)}
          <KappaParityPlot {model} />
        {:else}
          <p>This model has no per-material phonon parity plot.</p>
        {/if}
      {:else if diagnostic_task === `md`}
        {#if md_rows.length > 0}
          <section class="md-per-system">
            <h2 id="molecular-dynamics-per-system-breakdown" style="text-align: center">
              Molecular dynamics: per-system breakdown
            </h2>
            <p>
              Errors of this model's NVT rollouts against each DynaMat v1.0 ab-initio
              reference trajectory (see the <a href="/benchmarks/md">MD task page</a> for metric
              definitions). Reveals which chemistries a model struggles with, which the leaderboard's
              cross-system means hide.
            </p>
            <HeatmapTable
              data={md_rows}
              columns={md_cols}
              sort={[{ column: `system`, dir: `asc` }]}
              default_num_format=".3~f"
            />
          </section>
        {:else}
          <p>This model has no per-system MD breakdown.</p>
        {/if}
      {:else if diagnostic_task === `diatomics`}
        <h2>Diatomics</h2>
        {#if model.lifecycle === `active`}
          <p>Compare this model's energy and force curves with DFT on the task page.</p>
        {:else}
          <p>This model has no curve viewer on the task page.</p>
        {/if}
      {/if}
    {/if}
  </section>

  <section class="authors">
    <h2 id="model-authors">Model authors</h2>
    <ol>
      {#each model.authors as author (author.name)}
        <li>
          {@render author_brief(author)}
        </li>
      {/each}
    </ol>
  </section>

  {#if data.details.trained_by}
    <section class="trained-by">
      <h2 id="trained-by">Trained by</h2>
      <ol>
        {#each data.details.trained_by as author (author.name)}
          <li>
            {@render author_brief(author)}
          </li>
        {/each}
      </ol>
    </section>
  {/if}

  {#if data.details.notes?.html}
    <section class="notes">
      {#each Object.entries(data.details.notes.html) as [key, note] (key)}
        <h2 id={key}>{humanize(key)}</h2>
        <div>{@html note}</div>
      {/each}
    </section>
  {/if}

  <section class="test-set-informed">
    <h2 id="test-set-informed">Test-set informed</h2>
    {#if model.test_set_informed?.length}
      <p>
        Leaderboards mark this model's name with † because these tasks' test sets informed
        its development.
      </p>
      <ul>
        {#each model.test_set_informed as { tasks, source, reason, url, location, quote }}
          <li>
            <strong>{tasks.map((task) => MODELING_TASKS[task].label).join(`, `)}:</strong>
            {reason}
            {#if quote}<blockquote>{quote}</blockquote>{/if}
            <small>
              Source: {source === `authors` ? `self-reported by the authors` : source}
              (<a href={url} target="_blank" rel="noopener">{location ?? url}</a>)
            </small>
          </li>
        {/each}
      </ul>
    {:else}
      <p>
        {model.test_set_informed
          ? `The authors state that no benchmark test set informed this model`
          : UNANSWERED_NOTE}.
      </p>
    {/if}
  </section>

  {#if model.hyperparams}
    <section class="hyperparams">
      <h2 id="hyperparams">Hyperparams</h2>
      <JsonTree
        value={model.hyperparams}
        ui={{ header: false, path: false, node_actions: false, size_hints: false }}
        default_fold_level={Infinity}
      />
    </section>
  {/if}

  {#if env_packages.length}
    <details class="deps">
      <summary><h2 id="dependencies">Dependencies ({env_packages.length})</h2></summary>
      <!-- widgets tooltip, not the native one: it only shows versions cut off by the ellipsis -->
      <ul {@attach tooltip()}>
        {#each env_packages as { name, name_href, detail, href } (name + detail)}
          <li>
            <a href={name_href} target="_blank" rel="noopener noreferrer">{name}</a>
            {#if detail}
              <a
                class="dependency-detail"
                {href}
                target="_blank"
                rel="noopener noreferrer"
                aria-label={detail}
                title={detail}
              >
                <span aria-hidden="true">{detail.slice(0, -10)}</span>
                <span aria-hidden="true">{detail.slice(-10)}</span>
              </a>
            {/if}
          </li>
        {/each}
      </ul>
    </details>
  {/if}

  {#if model.license.checkpoint !== `unreleased`}
    <details class="run-model">
      <summary><h2 id="run-this-model">Run this model</h2></summary>
      <p>
        Use the <a href="#dependencies">submitted environment</a> with the
        {#if model.docs || model.repo}
          <a href={model.docs || model.repo || ``}>upstream instructions</a>.
        {:else}
          <a href="{pkg.repository}/tree/HEAD/matbench_discovery/models/{model.dirname}">
            submission files
          </a>.
        {/if}
      </p>
      {#if runner_command}
        <p>
          From a repository checkout, run <code>
            uv run scripts/run_phonons.py --list-models
          </code>
          to check checkpoint requirements. If this model requires one, add
          <code>--checkpoint /path/to/checkpoint</code> below. Then execute the printed command
          for a phonon smoke test in the model's isolated environment.
        </p>
        <div class="runner-command">
          <code>{runner_command}</code><CopyButton content={runner_command} />
        </div>
      {/if}
    </details>
  {/if}
</div>

<style>
  .lifecycle-banner {
    margin: 1em auto 0;
    padding: 4pt 10pt;
    width: fit-content;
    border: 1px solid var(--warning);
    border-radius: 5pt;
    background: color-mix(in srgb, var(--warning) 12%, transparent);
  }
  .rank-card {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: center;
    gap: 0.5em;
    margin: 1em auto;
    .metric-label {
      font-size: 0.9em;
    }
    :is(.metric-label, a small) {
      color: var(--text-secondary);
    }
    a {
      display: inline-flex;
      align-items: baseline;
      color: var(--text-color);
      gap: 0.3em;
      padding: 0.25em 0.5em;
      flex-wrap: wrap;
      border-radius: 0.3em;
      background: var(--chip-bg);
      &[aria-current='true'] {
        box-shadow: inset 0 0 0 1px var(--link-color);
      }
    }
    a strong {
      font-size: smaller;
    }
    a:hover .metric-label {
      text-decoration: underline;
    }
  }
  h2 {
    margin: 2ex auto 0;
  }
  .licenses {
    display: flex;
    flex-wrap: wrap;
    gap: 1em 3em;
    margin: 1em 0;
    dt {
      font-size: 0.9em;
      color: var(--text-secondary);
    }
    dd {
      margin: 0;
      font-weight: bold;
    }
  }
  .rank-hint {
    margin-top: 0;
    text-align: center;
    font-size: 0.9em;
    color: var(--text-secondary);
  }
  .runner-command {
    display: flex;
    align-items: start;
    gap: 0.5em;
    code {
      white-space: normal;
      overflow-wrap: anywhere;
    }
  }
  #diagnostics {
    margin-block: 2em;
    scroll-margin-top: 5em;
  }
  section:not(.rank-card, .model-info) {
    text-wrap: balance;
  }
  .model-info {
    text-wrap: pretty;
    .info-grid {
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(min(100%, 21rem), 1fr));
      gap: 1em 1.5em;
      margin-block: 0.6em;
      > div {
        min-width: 0;
      }
    }
    h3 {
      font-size: 1em;
      margin: 0 0 0.5em;
      text-align: left;
    }
    dl {
      margin: 0;
      > div {
        display: grid;
        grid-template-columns: 6em minmax(0, 1fr);
        gap: 0.6em;
        padding-block: 0.35em;
        border-top: 1px solid var(--border);
        align-items: baseline;
      }
    }
    dt {
      color: var(--text-secondary);
      font-size: 0.9em;
    }
    dd {
      margin: 0;
      overflow-wrap: anywhere;
    }
    .notation {
      display: inline-block;
      margin-inline-start: 0.35em;
      white-space: nowrap;
      color: var(--text-secondary);
      font-size: 0.8em;
    }
  }
  /* top-level so happy-dom (no CSS nesting) computes it in tests too */
  details.deps li > a:first-child,
  .dependency-detail span:first-child {
    min-width: 0;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  details:is(.deps, .run-model) {
    margin: 2em 0;
    summary h2 {
      display: inline;
      cursor: pointer;
    }
  }
  details.deps {
    ul {
      display: grid;
      grid-template-columns: repeat(auto-fill, minmax(min(18em, 100%), 1fr));
      column-gap: 3em;
      padding: 0;
      list-style: none;
    }
    li {
      display: flex;
      justify-content: space-between;
      align-items: center;
      gap: 1em;
      margin: 0;
      padding: 2pt 0;
      line-height: 1.3;
      border-bottom: 1px solid var(--border);
      overflow: hidden;
      white-space: nowrap;
      text-overflow: ellipsis;
    }
    /* last row of the 2-column grid */
    li:is(:last-child, :nth-last-child(2):nth-child(odd)) {
      border-bottom: none;
    }
    /* version numbers as light code, less prominent than the package name */
    .dependency-detail {
      display: flex;
      min-width: 0;
      white-space: nowrap;
      font-family: monospace;
      font-size: 0.9em;
      opacity: 0.85;
      span:last-child {
        flex: none;
      }
    }
  }
  /* Compact fused parity tabs sit directly above the plot. */
  .energy-parity-controls {
    display: flex;
    flex-wrap: wrap;
    place-content: center;
    align-items: center;
    gap: 1em;
    margin: 0.5em auto;
  }
  .missing-preds {
    color: var(--text-secondary);
    font-size: 0.8em;
    font-weight: lighter;
  }
  /* segmented energy-parity tabs: fused borders, pill ends, active on top */
  :global(.energy-parity-tabs.button-group) {
    --btn-group-gap: 0;
    --btn-group-btn-padding: 2px 12px;
    --btn-group-btn-radius: 0;
  }
  :global(.energy-parity-tabs.button-group .options > button + button) {
    margin-left: -0.5px;
  }
  :global(.energy-parity-tabs.button-group .options > button[aria-checked='true']) {
    position: relative;
    z-index: 1;
  }
  :global(.energy-parity-tabs.button-group .options > button:first-child) {
    border-radius: 9999px 0 0 9999px;
  }
  :global(.energy-parity-tabs.button-group .options > button:last-child) {
    border-radius: 0 9999px 9999px 0;
  }
  :is(.meta-info, .links) {
    display: flex;
    flex-wrap: wrap;
    gap: 2ex;
    place-content: center;
    margin: 2em auto;
  }
  .links :is(a, button) {
    display: inline-flex;
    place-items: center;
    gap: 5px;
    padding: 2pt 5pt;
    background-color: var(--chip-bg);
    border-radius: 5px;
  }
  .links button {
    font: inherit;
    color: inherit;
    &.selected {
      color: var(--link-color);
      box-shadow: inset 0 0 0 1px var(--link-color);
    }
  }
  li {
    margin: 1ex 0;
  }
  section.test-set-informed blockquote {
    margin: 4pt 0;
    font-style: italic;
  }
  div.model-detail > :not(section.notes, section.model-info) :global(h3) {
    text-align: center;
    margin: 2em auto 0;
  }
</style>
