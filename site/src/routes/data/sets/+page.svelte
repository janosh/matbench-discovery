<script lang="ts">
  import type { CellSnippetArgs, TableSort } from 'svelte-widgets/table'
  import { format_num } from 'svelte-widgets/format'
  import { create_term_matcher } from 'svelte-widgets/match'
  import {
    middle_ellipsis_parts,
    sort_from_param,
    sort_url_entry,
  } from 'svelte-widgets/table'
  import occurrences from '#figs/element-counts/dataset-occurrences.json'
  import mp from '#figs/element-counts/mp-element-counts-by-occurrence.json'
  import mptrj from '#figs/element-counts/mp-trj-element-counts-by-occurrence.json'
  import wbm from '#figs/element-counts/wbm-element-counts-by-occurrence.json'
  import { n_elements } from '#lib/benchmark/data.ts'
  import DATASETS from '$pkg/datasets.yml'
  import { arr_to_str } from '#lib'
  import { title_case } from '#lib/labels.ts'
  import { model_chip_style } from '#lib/ModelSelect.svelte'
  import { ACTIVE_MODELS } from '#lib/models.svelte.ts'
  import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import pkg from '#site/package.json'
  import type { Column } from 'matterviz/table'
  import { HeatmapTable } from 'matterviz/table'
  import { Icon, MultiSelect, Popover } from 'svelte-widgets'
  import {
    API,
    Close,
    Database,
    DOI,
    Download,
    Edit,
    Globe,
    InfoOutline,
    Optimade,
  } from 'svelte-widgets/icons'
  import { string_from_param } from 'svelte-widgets/browser'
  import { tooltip } from 'svelte-widgets/attachments'

  const colors = {
    access: { public: `#25836d`, partial: `#b16c00`, unreleased: `#9771bb` },
    role: {
      training: `#397ec5`,
      validation: `#b16c00`,
      test: `#25836d`,
      repository: `#9771bb`,
    },
  }
  const api_links = [
    [`native_api`, `Native API`, API],
    [`optimade_api`, `OPTIMADE API`, Optimade],
  ] as const
  const resource_links = [
    [`url`, `Website`, Globe],
    [`download_url`, `Download`, Download],
    [`doi`, `DOI`, DOI],
  ] as const
  const occurrences_by_key: Partial<Record<string, Record<string, number | null>>> = {
    ...occurrences,
    WBM: wbm,
    'MP 2022': mp,
    MPtrj: mptrj,
  }
  const datasets = Object.entries(DATASETS).map(([key, dataset], idx) => {
    const element_counts = occurrences_by_key[key]
    const models = ACTIVE_MODELS.filter((model) => model.training_sets.includes(key))
    const model_names = models.map((model) => model.model_name).toSorted()
    const color = `hsl(${(idx * 137.5) % 360} 65% 47%)`
    return {
      ...dataset,
      key,
      element_counts,
      n_elements: element_counts
        ? n_elements(element_counts)
        : (dataset.elements?.length ?? dataset.n_elements),
      search_text: [
        key,
        dataset.name,
        dataset.description,
        dataset.sampling,
        ...(dataset.targets ?? []),
        ...model_names,
      ].join(` `),
      model_names,
      label: `${key} (${models.length})`,
      color,
      style: model_chip_style(color),
      dates: models.flatMap(({ dates }) => dates.benchmark_added ?? []).toSorted(),
      n_models: models.length,
      release:
        dataset.static == null ? `Unknown` : dataset.static ? `Fixed release` : `Updated`,
      method_label:
        [dataset.method, dataset.params?.functional]
          .filter(Boolean)
          .map(arr_to_str)
          .join(` · `) || `Unknown`,
    }
  })
  type DatasetRow = (typeof datasets)[number]
  const column_defs = {
    Name: { key: `key`, cell: name_cell, pin: `left` },
    Structures: {
      key: `n_structures`,
      cell: size_cell,
      description: `Number of structures in the dataset. Any system with atomic positions and energy/force/stress labels is counted as a structure incl. successive ionic steps in MD/geometry optimization trajectories.`,
      better: `higher`,
      color_scale: { type: `log` },
      format: `.3s`,
    },
    Materials: {
      key: `n_materials`,
      cell: size_cell,
      description: `Distinct materials or molecules. Dataset notes explain the counting scope.`,
      better: `higher`,
      color_scale: { type: `log` },
      format: `.3s`,
    },
    Elements: {
      key: `n_elements`,
      cell: elements_cell,
      description: `Distinct elements. Open an underlined count to see how many structures contain each element.`,
    },
    Created: { key: `date_created`, description: `Date the dataset was created/started` },
    Access: {
      key: `access`,
      cell: category_cell,
      // one header tooltip explains every level instead of repeating it in each cell
      description: `Availability of the full corpus counted here. Public: freely available, though license conditions still apply. Partial: only a subset is public; the dataset details give release coverage. Unreleased: the corpus is not publicly released.`,
    },
    Role: {
      key: `role`,
      cell: category_cell,
      description: `Primary purpose of this entry; subsets may be used for other purposes.`,
    },
    Models: {
      key: `n_models`,
      cell: models_cell,
      color_scale: null,
      description: `Active models explicitly declaring this training set. Composite datasets count under their own names, without inferring use of every source structure.`,
    },
    Static: {
      key: `release`,
      label: `Release`,
      description: `Fixed release or continuously updated repository. Dates mark release or repository creation, not the last update.`,
      style: `text-align: center;`,
    },
    License: {
      key: `license`,
      description: `License under which the dataset is published`,
    },
    Method: {
      key: `method_label`,
      cell: method_cell,
      description: `Method and exchange-correlation functional. Details list the code and other calculation settings.`,
      style: `max-width: 12em;`,
    },
    API: {
      cell: links_cell,
      description: `API docs (OPTIMADE or native)`,
      sortable: false,
    },
    Links: {
      cell: links_cell,
      description: `Relevant links for the dataset`,
      sortable: false,
    },
  } satisfies Record<string, Partial<Column<DatasetRow>>>
  const columns: Column<DatasetRow>[] = Object.entries(column_defs).map(
    ([id, column]) => ({ id, label: id, ...column }),
  )
  const filter_options = [
    [`access`, new Set(Object.keys(colors.access))],
    [`role`, new Set(Object.keys(colors.role))],
    [`method`, new Set(datasets.flatMap(({ method }) => method ?? []).toSorted())],
  ] as const
  const sortable_columns = new Set(
    columns.filter((col) => col.sortable !== false).map(({ id }) => id),
  )
  const default_sort: TableSort[] = [{ column: `Models`, dir: `desc` }]
  let sort = $state([...default_sort])
  const default_filters = { q: ``, access: ``, role: ``, method: `` }
  let filters = $state({ ...default_filters })
  const plot_options = (
    [
      `Created`,
      `Structures`,
      `Materials`,
      `Elements`,
      `Models`,
      `Access`,
      `Role`,
    ] as const
  ).map((label) => ({
    key: column_defs[label].key,
    label,
    description: column_defs[label].description,
    ...(label === `Models` && { scale_type: `log` as const }),
    ...(label === `Access` || label === `Role`
      ? { categories: colors[column_defs[label].key] }
      : { format: label === `Created` ? `%Y` : label === `Models` ? `d` : `.3~s` }),
  }))
  const default_plot = {
    x: `date_created`,
    y: `n_structures`,
    color: `n_models`,
    size: `n_models`,
  }
  let plot = $state({ ...default_plot })
  const read_url = (params: URLSearchParams) => {
    filters.q = params.get(`q`) ?? ``
    for (const [key, options] of filter_options) {
      filters[key] = string_from_param(params, key, ``, options)
    }
    // `sort=` keeps a cleared sort (the data's order) across reloads
    sort = sort_from_param(params, `sort`, default_sort, sortable_columns)
  }
  bind_url_params(read_url, () => [
    ...Object.entries(filters),
    sort_url_entry(`sort`, sort, default_sort),
  ])
  const matches_query = $derived(create_term_matcher(filters.q))
  // whether a dataset passes the search and every select filter except `skip_key`
  const matches = (dataset: (typeof datasets)[number], skip_key?: string) =>
    filter_options.every(
      ([key]) =>
        key === skip_key ||
        !filters[key] ||
        [dataset[key]].flat().some((value) => value === filters[key]),
    ) && matches_query(dataset.search_text)
  const filtered = $derived(datasets.filter((dataset) => matches(dataset)))
  // local midnight, as time axes format ticks in local time (bare dates parse as UTC)
  const local_time = (date: string) => Date.parse(`${date}T00:00`)
  const first_entry = Math.min(...datasets.flatMap(({ dates }) => dates.map(local_time)))
  let show_adoption = $state(false)
  const choices = $derived(
    filtered
      .filter(({ n_models }) => n_models)
      .toSorted((left, right) => right.n_models - left.n_models),
  )
  // keys the user picked survive filter changes, so search keystrokes don't reset them
  let picked = $state<string[] | null>(null)
  const selected = $derived(
    picked ? choices.filter(({ key }) => picked?.includes(key)) : choices.slice(0, 4),
  )
  // dashed lines paint last, else a solid one with the same history hides them
  const adoption = $derived(
    selected
      .map(({ dates, label, color }, idx) => {
        // every line starts at the first model entry and steps at midnight of each added day
        const x = [first_entry - 1]
        const y = [0]
        let count = 0
        for (const [date, entries] of Map.groupBy(dates, (day) => day)) {
          const time = local_time(date)
          x.push(time - 1, time)
          y.push(count, (count += entries.length))
        }
        x.push(Date.now())
        y.push(count)
        return {
          label,
          x,
          y,
          markers: `line` as const,
          // alternate solid and dashed by model-count rank among the plotted lines: adjacent
          // ranks have the closest counts, so the most overlap (e.g. OMat24 and sAlex)
          line_style: { color, width: 2.5, dash: idx % 2 ? `6 4` : undefined },
        }
      })
      .toSorted(
        (line_1, line_2) =>
          Number(Boolean(line_1.line_style.dash)) -
          Number(Boolean(line_2.line_style.dash)),
      ),
  )
  // per select, how many datasets each option would show given the other filters
  const option_counts = $derived(
    Object.fromEntries(
      filter_options.map(([key]) => {
        const counts = new Map<string, number>([[``, 0]])
        for (const dataset of datasets) {
          if (!matches(dataset, key)) continue
          counts.set(``, (counts.get(``) ?? 0) + 1)
          for (const value of new Set([dataset[key]].flat()))
            if (value) counts.set(value, (counts.get(value) ?? 0) + 1)
        }
        return [key, counts]
      }),
    ),
  )
  const has_filters = $derived(Object.values(filters).some(Boolean))
  const reset_filters = () => {
    filters = { ...default_filters }
  }
</script>

{#snippet name_cell({ row: dataset }: CellSnippetArgs<DatasetRow>)}
  <a href="/data/{dataset.slug}" title={dataset.name}>{dataset.key}</a>
  <Popover
    class="dataset-info"
    trigger_mode="hover"
    trap_focus={false}
    aria-labelledby="about-{dataset.slug}"
    style="max-width: min(34rem, 90vw); color: var(--text-color); white-space: normal; font-weight: normal">
    {#snippet trigger(trigger_props)}
      <button
        class="info"
        type="button"
        aria-labelledby="about-{dataset.slug}"
        {...trigger_props}
        onclick={trigger_props.onmouseenter}>
        <Icon icon={InfoOutline} /><span id="about-{dataset.slug}" hidden>
          About {dataset.key}
        </span>
      </button>
    {/snippet}
    <strong>{dataset.name}</strong>
    {@html dataset.description_html ?? ``}
    {#if dataset.sampling}<p><strong>Sampling</strong> {dataset.sampling}</p>{/if}
    {#if dataset.targets}<p><strong>Targets</strong> {dataset.targets.join(`, `)}</p>{/if}
    {#if dataset.contains?.length}
      <p>
        Derived from: {#each dataset.contains as source, idx (source)}{#if idx > 0},
          {/if}<a href="/data/{DATASETS[source].slug}">{source}</a>{/each}
      </p>
    {/if}
    {#each Object.entries(dataset.notes_html ?? {}) as [title, note] (title)}
      <strong>{title}</strong>
      {@html note}
    {/each}
    <a href="/data/{dataset.slug}">Dataset details →</a>
  </Popover>
{/snippet}

{#snippet elements_cell({ row }: CellSnippetArgs<DatasetRow>)}
  {#if row.element_counts}
    <Popover
      trigger_mode="hover"
      trap_focus={false}
      aria-label="{row.key} element counts"
      style="width: min(42rem, 90vw); max-width: 90vw; min-height: min(25rem, 55vw); color: var(--text-color); font-weight: normal; white-space: normal">
      {#snippet trigger(props)}
        <button
          type="button"
          aria-label="{row.n_elements} elements, show {row.key} element counts"
          {...props}
          onclick={props.onmouseenter}
          style="background: none; font: inherit; color: inherit; text-decoration: underline dotted">
          {row.n_elements}
        </button>
      {/snippet}
      <strong>{row.key} · structures containing each element</strong>
      {#await import(`#lib/benchmark/ElementHeatmap.svelte`) then { default: Heatmap }}
        <Heatmap
          dataset={{
            id: row.key,
            element_counts: row.element_counts,
            count_unit: `Structures`,
          }} />
      {:catch}
        <p role="alert">Could not load the element counts.</p>
      {/await}
    </Popover>
  {:else}
    {row.n_elements ?? `n/a`}
  {/if}
{/snippet}

{#snippet size_cell({ val, row, col }: CellSnippetArgs<DatasetRow>)}
  <span
    title={val == null
      ? col.id === `Structures`
        ? `Structure count not reported; see ${row.key} details for coverage.`
        : `Unique material count not reported; structures may include multiple frames of the same material.`
      : format_num(Number(val), `,`)}>
    {val == null ? `n/a` : format_num(Number(val), `.3~s`)}
  </span>
{/snippet}

{#snippet category_cell({ val }: CellSnippetArgs<DatasetRow>)}
  {title_case(String(val))}
{/snippet}

{#snippet method_cell({ row }: CellSnippetArgs<DatasetRow>)}
  {const [start, end] = $derived(middle_ellipsis_parts(row.method_label))}
  <span
    class="method"
    title={`${row.method_label}\n${
      Object.entries(row.params ?? {})
        .map(([key, value]) => `${title_case(key)}: ${arr_to_str(value)}`)
        .join(`\n`) || `Calculation settings not reported.`
    }`}>
    <span>{start}</span><span>{end}</span>
  </span>
{/snippet}

{#snippet models_cell({ row }: CellSnippetArgs<DatasetRow>)}
  {#if row.n_models}
    {const preview = $derived(row.model_names.slice(0, 5).join(`, `))}
    <a
      href="/?{new URLSearchParams({ train: row.key, targets: `` })}"
      aria-label="View {row.n_models} models trained on {row.key}"
      title="{preview}{row.n_models > 5 ? ` and ${row.n_models - 5} more` : ``}">
      {row.n_models}
    </a>
  {:else}
    <span title="No active models explicitly declare this training set.">0</span>
  {/if}
{/snippet}

{#snippet links_cell({ row, col }: CellSnippetArgs<DatasetRow>)}
  <span style="display: inline-flex; gap: 0.25em">
    {#each col.id === `API` ? api_links : resource_links as [link_key, title, icon] (link_key)}
      {const href = $derived(row[link_key])}
      {#if href}
        <a
          {href}
          target="_blank"
          rel="noopener noreferrer"
          {title}
          aria-label="{title} for {row.key}">
          <Icon {icon} />
        </a>
      {/if}
    {/each}
  </span>
{/snippet}

<h1 id="datasets"><Icon icon={Database} style="vertical-align: -3pt" /> Datasets</h1>
<p>
  Explore materials datasets for training, validation, and testing, plus source
  repositories. Open a dataset’s info button for coverage and caveats.
</p>

<section class="full-bleed">
  <div
    class="filters"
    role="group"
    aria-label="Dataset filters"
    style="margin-bottom: 1.5rem">
    <input
      type="search"
      aria-label="Search datasets"
      placeholder="Search datasets or models…"
      bind:value={filters.q} />
    {#each filter_options as [key, options] (key)}
      <label>
        {title_case(key)}
        <select aria-label={title_case(key)} bind:value={filters[key]}>
          <option value="">All ({option_counts[key].get(``)})</option>
          {#each options as value (value)}
            {const count = $derived(option_counts[key].get(value) ?? 0)}
            <option {value} disabled={!count && filters[key] !== value}>
              {key === `method` ? value : title_case(value)} ({count})
            </option>
          {/each}
        </select>
      </label>
    {/each}
    <span role="status">{filtered.length} of {datasets.length} datasets</span>
    {#if has_filters}
      <button
        type="button"
        class="reset"
        aria-label="Reset filters"
        title="Reset filters"
        onclick={reset_filters}
        {@attach tooltip()}>
        <Icon icon={Close} />
      </button>
    {/if}
  </div>
  <HeatmapTable
    data={filtered}
    {columns}
    bind:sort
    row_key="key"
    row_animation_ms={300}
    sort_hint="" />
  {#if filtered.length === 0}<p class="empty">
      No datasets match these filters. <button type="button" onclick={reset_filters}>
        Show all datasets
      </button>
    </p>{/if}
</section>

<details id="dataset-adoption" bind:open={show_adoption} style="margin-block: 1.5em">
  <summary style="font-weight: 600">Training dataset use over time</summary>
  <!-- the table above already reports when no datasets match the filters -->
  {#if show_adoption && choices.length}
    <p>
      Each line counts active models (which may use several datasets) by the date they
      joined Matbench. Options follow the filters above. Identical histories overlap.
    </p>
    <MultiSelect
      options={choices}
      mode="multiple"
      bind:value={() => selected, (rows) => (picked = rows.map(({ key }) => key))}
      select_all_option
      min_select={1}
      aria-label="Training datasets"
      style="width: 100%; max-width: 100%; margin-bottom: 1em" />
    {#await import(`#lib/plot/scatter-plot.ts`) then { default: ScatterPlot }}
      <ScatterPlot
        series={adoption}
        x_axis={{
          label: `Added to Matbench`,
          scale_type: `time`,
          format: `%b %y`,
          ticks: 5,
        }}
        y_axis={{ label: `Active models`, integer: true, range: [0, null] }}
        legend={null}
        style="height: 360px" />
    {:catch}
      <p role="alert">Could not load the plot.</p>
    {/await}
  {/if}
</details>

<section id="dataset-growth">
  <h2 style="text-align: center">
    {plot.x === default_plot.x && plot.y === default_plot.y
      ? `Dataset Sizes Over Time`
      : `${plot_options.find(({ key }) => key === plot.y)?.label} vs ${plot_options.find(({ key }) => key === plot.x)?.label}`}
  </h2>
  <p>
    Sizes refer to the listed corpus, including unreleased portions. Repository dates mark
    creation; their sizes are later snapshots. Entries missing a selected value are
    omitted. Click a point to open its dataset.
  </p>
  <DynamicScatter
    models={filtered}
    item_name="datasets"
    model_selection={false}
    get_identity={({ key, slug }) => ({ key, name: key, href: `/data/${slug}` })}
    options={plot_options}
    bind:x_key={plot.x}
    bind:y_key={plot.y}
    bind:color_key={plot.color}
    bind:size_key={plot.size}
    style="height: 460px" />
</section>

<p>
  <Icon icon={Edit} /> See incorrect data or a missing dataset? Suggest an edit to
  <a
    href="{pkg.repository}/blob/main/matbench_discovery/datasets.yml"
    target="_blank"
    rel="noopener noreferrer">
    datasets.yml
  </a>.
</p>

<style>
  input {
    font: inherit;
    line-height: 1.3;
    box-sizing: border-box;
    height: var(--sms-min-height);
    padding: 0 0.5em;
    border: 1px solid var(--border);
    border-radius: 4px;
    background: var(--page-bg);
    color: inherit;
  }
  input::placeholder {
    color: inherit;
    opacity: 1;
  }
  .filters {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: center;
    font-size: 0.85rem;
    color: var(--text-color);
    gap: 0.4em 0.75em;
    input {
      flex: 1;
      min-width: 12em;
      max-width: 22em;
    }
    label {
      display: flex;
      align-items: center;
      gap: 0.4em;
    }
  }
  .method {
    display: flex;
    span:first-child {
      overflow: hidden;
      text-overflow: ellipsis;
    }
    span:last-child {
      flex-shrink: 0;
    }
  }
  .filters button.reset {
    font: inherit;
    color: inherit;
    display: inline-grid;
    place-items: center;
    padding: 0.15em;
    aspect-ratio: 1;
    border: none;
    border-radius: 50%;
    background: light-dark(rgba(0, 0, 0, 0.04), rgba(255, 255, 255, 0.06));
    &:hover {
      background: light-dark(rgba(0, 0, 0, 0.12), rgba(255, 255, 255, 0.16));
    }
  }
  button.info {
    background: none;
    border: none;
    padding: 0.2em;
    margin-left: 0.25em;
    color: var(--link-color);
  }
  :global(.dataset-info :is(p, ul, ol)) {
    margin-block: 0.35em;
  }
  .empty {
    text-align: center;
  }
</style>
