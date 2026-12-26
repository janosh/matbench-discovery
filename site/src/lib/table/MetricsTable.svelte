<script lang="ts">
  import type {
    CellSnippet,
    CellSnippetArgs,
    Pagination,
    RowData,
    TableSort,
  } from 'svelte-widgets/table'
  import {
    cell_text,
    is_missing,
    sort_from_param,
    sort_url_entry,
    table_to_text,
  } from 'svelte-widgets/table'
  import { format_num } from 'svelte-widgets/format'
  import { goto } from '$app/navigation'
  import data_files from '$pkg/data-files.yml'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import type { UrlTableFilters } from '#lib/table/url-filters.svelte.ts'
  import { MediaQuery } from 'svelte/reactivity'
  import { onMount, untrack } from 'svelte'
  import { CPS_CONFIG } from '#lib/combined-scores.svelte.ts'
  import OrgLogos from '#lib/model/OrgLogos.svelte'
  import TableControls from '#lib/table/TableControls.svelte'
  import {
    cost_annotation,
    format_metric,
    metric_value,
    missing_metric_reason,
  } from '#lib/metrics.ts'
  import {
    append_better_hint,
    assemble_row_data,
    test_set_informed_note,
    UNANSWERED_NOTE,
  } from '#lib/table/rows.ts'
  import {
    comparison,
    mark_compared_rows,
    row_model_key,
    toggle_row_model,
  } from '#lib/model-comparison.svelte.ts'
  import { register_commands } from '#lib/commands.svelte.ts'
  import {
    ACTIVE_MODELS,
    make_table_filters,
    MODELS,
    score_weight_records,
  } from '#lib/models.svelte.ts'
  import type { DiscoverySet, Label, ModelData, TimedTask } from '#lib/types.ts'
  import type { Column } from 'matterviz/table'
  import { HeatmapTable } from 'matterviz/table'
  import { is_finite_number } from 'matterviz/utils'
  import { escape_html, strip_html } from 'svelte-widgets/utils'
  import { copy_text, download } from 'svelte-widgets/browser'
  import { ActionMenu, type CmdAction, Icon, Popover } from 'svelte-widgets'
  import {
    Article,
    Code,
    Download,
    InfoOutline,
    LinkVariant,
    PullRequest,
    RSS,
  } from 'svelte-widgets/icons'
  import { tooltip } from 'svelte-widgets/attachments'
  import type { HTMLAttributes } from 'svelte/elements'
  import {
    ALL_METRICS,
    DISCOVERY_SET_LABELS,
    HYPERPARAMS,
    METADATA_COLS,
    REPRO_COLS,
    plain_label,
  } from '#lib/labels.ts'

  type MetricsRow = ReturnType<typeof assemble_row_data>[number]
  type LinkData = MetricsRow[`Links`]
  const export_id = $props.id()
  const resource_links = [
    [`paper`, `Paper`, Article],
    [`repo`, `Source code`, Code],
    [`pr_url`, `Benchmark pull request`, PullRequest],
    [`checkpoint`, `Model checkpoint`, Download],
  ] as const
  const format_element_count = (elements: string[]) =>
    `${elements.length}${elements.length ? ` (${elements.join(`, `)})` : ``}`
  const cells: Record<string, CellSnippet> = {
    ...Object.fromEntries(
      Object.values(ALL_METRICS).map(({ key }) => [key, metric_cell]),
    ),
    Links: links_cell,
    Org: affiliation_cell,
  }

  const { model_name, training_sets, targets, benchmark_added, links } = METADATA_COLS
  const { checkpoint_license, code_license, org } = METADATA_COLS
  const { displacement_distance, graph_construction_radius, model_params } = HYPERPARAMS
  const heatmap_disabled_cols = new Set([
    training_sets.key,
    graph_construction_radius.key,
    benchmark_added.key,
    model_params.key,
  ])

  const default_columns = [
    model_name,
    ...Object.values(ALL_METRICS),
    displacement_distance, // hidden except on the phonons page
    model_params,
    targets,
    benchmark_added,
    links,
    graph_construction_radius,
    checkpoint_license,
    code_license,
    training_sets,
    org,
  ]

  let {
    discovery_set = `unique_prototypes`,
    model_filter = () => true,
    col_filter = () => true,
    column_labels = default_columns,
    filters = make_table_filters(),
    column_order = $bindable([]),
    default_sort = [{ column: `CPS`, dir: `desc` }], // omitted from shared URLs
    sort = $bindable([...default_sort]),
    column_preset = `default`,
    repro_task,
    pagination,
    visible_rows = $bindable([]),
    ...rest
  }: HTMLAttributes<HTMLDivElement> & {
    discovery_set?: DiscoverySet
    model_filter?: (model: ModelData) => boolean
    col_filter?: (col: Label) => boolean
    column_labels?: Label[]
    filters?: UrlTableFilters
    column_order?: string[]
    default_sort?: TableSort[]
    // keys in priority order (Shift-click adds one); empty keeps the data's order
    sort?: TableSort[]
    column_preset?: string
    // task page whose rerun checks get a Reproducible column
    repro_task?: TimedTask
    pagination?: Pagination
    // rows left after search/filters in the table's displayed order (all pages), bound
    // from HeatmapTable so export and comparison seeding follow what the table shows
    visible_rows?: RowData[]
  } = $props()
  const cohort_models = $derived(ACTIVE_MODELS.filter(model_filter))
  // explain the count line: why cohort models are hidden, and how many superseded or
  // aborted models with results in this view are left out of the cohort
  const hidden = $derived(filters.hidden_counts(cohort_models))
  const n_inactive = $derived(
    MODELS.filter((model) => model.lifecycle !== `active` && model_filter(model)).length,
  )

  // Compute slowdowns only after applying all model filters, including selection.
  const filtered_models = $derived(
    comparison.keep_selected(
      cohort_models.filter(filters.matches),
      filters.show_selected_only,
    ),
  )
  const metrics_data = $derived(
    mark_compared_rows(
      assemble_row_data(discovery_set, filtered_models),
      filters.show_selected_only,
    ),
  )
  // cohort models that pass the filters but "show only selected" hides
  const n_unselected = $derived(
    cohort_models.length - hidden.energy_only - hidden.other - metrics_data.length,
  )
  const mobile_query = new MediaQuery(`(max-width: 600px)`)
  let mounted = $state(false)
  // Hydrate the server's full table first. A boolean, so mounting on desktop rerenders nothing.
  const mobile = $derived(mounted && mobile_query.current)
  onMount(() => {
    mounted = true
  })
  const initial_column_order = untrack(() => [...column_order])
  // task pages get their Reproducible column last
  const column_defaults = $derived(
    [...column_labels, ...(repro_task ? [REPRO_COLS[repro_task]] : [])].map(
      (col): Column => ({
        ...col,
        id: col.group ? `${col.key} (${col.group})` : col.key,
        cell: cells[col.key],
        ...(column_labels === default_columns && {
          color_scale: heatmap_disabled_cols.has(col.key) ? null : col.color_scale,
          ...(col === model_name && { style: `padding-left: 0;${col.style ?? ``}` }),
        }),
        better: col.better ?? undefined, // null (no direction) isn't a Column value
        description: append_better_hint(col),
        visible: col.visible !== false && col_filter(col),
      }),
    ),
  )
  const default_column_order = $derived([
    ...new Set([...initial_column_order, ...column_defaults.map((col) => col.id)]),
  ])
  const default_visible_ids = $derived.by(() => {
    const visible = column_defaults.filter((col) => col.visible)
    if (!mobile) return visible.map((col) => col.id)
    const primary = sort[0]?.column
    const metrics = new Set(
      visible.filter((col) => col.better && col.id !== primary).slice(0, 2),
    )
    return visible
      .filter(
        (col) =>
          col.key === model_name.key ||
          col.id === primary ||
          col.key === model_params.key ||
          metrics.has(col),
      )
      .map((col) => col.id)
  })
  // A new task preset resets custom columns; resizing preserves explicit choices.
  let custom_visible = $derived.by((): string[] | null => {
    void column_preset
    return null
  })
  const columns = $derived(
    column_defaults.map((col) => ({
      ...col,
      default_visible: default_visible_ids.includes(col.id),
      visible: (custom_visible ?? default_visible_ids).includes(col.id),
    })),
  )
  const read_ids = (params: URLSearchParams, key: string): string[] | null => {
    const value = params.get(key)
    if (value === null) return null
    if (value === `none`) return []
    const ids = [...new Set(value.split(`,`))]
    return ids.every((id) => column_defaults.some((col) => col.id === id)) ? ids : null
  }
  bind_url_params(
    (params) => {
      // `?sort=-CPS,F1` lists keys in priority order (`-` for descending), `?sort=` none
      const sortable = new Set(
        column_defaults.filter((col) => col.sortable !== false).map((col) => col.id),
      )
      sort = sort_from_param(params, `sort`, default_sort, sortable)
      custom_visible = read_ids(params, `columns`)
      column_order = [
        ...new Set([
          ...(read_ids(params, `column_order`) ?? []),
          ...default_column_order,
        ]),
      ]
    },
    () => [
      sort_url_entry(`sort`, sort, default_sort),
      // Persist mobile defaults as well, so a shared view has the same columns on desktop.
      [
        `columns`,
        custom_visible
          ? custom_visible.join(`,`) || `none`
          : mobile
            ? default_visible_ids.join(`,`)
            : ``,
      ],
      [`column_order`, column_order.join(`,`), default_column_order.join(`,`)],
    ],
  )
  const set_columns = (updated: Column[]): void => {
    const visible = updated.filter((col) => col.visible !== false).map((col) => col.id)
    custom_visible = visible.join(`,`) === default_visible_ids.join(`,`) ? null : visible
  }
  const show_discovery_context = $derived(
    column_labels.some(
      (label) =>
        label.path?.startsWith(`metrics.discovery`) &&
        columns.some((column) => column.key === label.key && column.visible),
    ),
  )
  const show_cps_context = $derived(
    columns.some((column) => column.visible && column.key === `CPS`),
  )
  // explain the name markers (†, ?, *) and CPS in the notes popover only when they apply
  const show_informed_context = $derived(
    metrics_data.some((row) => (row as MetricsRow).model.test_set_informed?.length !== 0),
  )
  const show_excluded_context = $derived(
    metrics_data.some(
      (row) =>
        Object.keys(
          (row as MetricsRow).model.metrics?.diatomics?.excluded_formula_reasons ?? {},
        ).length > 0,
    ),
  )
  const cps_share = (key: keyof typeof CPS_CONFIG): string => {
    const total = Object.values(CPS_CONFIG).reduce((sum, { weight }) => sum + weight, 0)
    return format_num(CPS_CONFIG[key].weight / total, `.0%`)
  }
  // the Export menu's entries, also offered in the ⌘K menu
  const export_formats = [
    [`csv`, `CSV`],
    [`json`, `JSON with provenance`],
    [`copy`, `Copy table`],
    [`copy_html`, `Copy table as HTML`],
  ] as const
  const export_actions: CmdAction[] = export_formats.map(([id, label]) => ({
    id,
    label,
    action: () => export_table(id),
  }))
  register_commands(() =>
    export_formats.map(([id, label]) => ({
      id: `export-${id}`,
      label: id.startsWith(`copy`) ? label : `Export table as ${label}`,
      group: `Table`,
      keywords: [`download`, `save`, `export`],
      action: () => export_table(id),
    })),
  )
  async function export_table(
    export_format: `csv` | `json` | `copy` | `copy_html`,
  ): Promise<void> {
    const ordered_columns = columns
      .toSorted(
        (left, right) => column_order.indexOf(left.id) - column_order.indexOf(right.id),
      )
      .filter((col) => col.visible)
    const rows = visible_rows as MetricsRow[]
    if (export_format !== `json`) {
      const text_columns = ordered_columns.filter(({ id }) => id !== `Links`)
      const labels = text_columns.map(({ label }) => plain_label(label))
      const matrix = {
        // tasks share labels such as VRAM: repeated ones also name their group
        headers: text_columns.map(({ group }, idx) =>
          group && labels.indexOf(labels[idx]) !== labels.lastIndexOf(labels[idx])
            ? `${labels[idx]} (${group})`
            : labels[idx],
        ),
        rows: rows.map((row) =>
          text_columns.map(({ id, key = id }) => {
            // plain model names, without the *, ? and † markers (as in JSON exports)
            if (key === `Model`) return row.model.model_name
            if (key === `Org`)
              return (row.org_logos ?? []).map(({ name }) => name).join(`; `)
            if (key === `model_params`) return `${row.model.model_params}`
            return cell_text(row[key])
          }),
        ),
        numeric: [],
      }
      const text = table_to_text(matrix, export_format === `csv` ? `csv` : `tsv`)
      if (export_format === `copy_html`) {
        const html_row = (values: string[], tag: `th` | `td`) =>
          `<tr>${values.map((value) => `<${tag} style="border: 1px solid #ccc; padding: 4px 8px; text-align: left">${escape_html(value)}</${tag}>`).join(``)}</tr>`
        const html = `<table style="border-collapse: collapse"><thead>${html_row(matrix.headers, `th`)}</thead><tbody>${matrix.rows.map((row) => html_row(row, `td`)).join(``)}</tbody></table>`
        await copy_text(text, {
          on_error: console.error,
          write: (plain) =>
            navigator.clipboard.write([
              new ClipboardItem({
                'text/html': new Blob([html], { type: `text/html` }),
                'text/plain': new Blob([plain], { type: `text/plain` }),
              }),
            ]),
        })
      } else if (export_format === `copy`)
        await copy_text(text, { on_error: console.error })
      else download(text, `matbench-discovery-${discovery_set}.csv`, `text/csv`)
      return
    }
    const exported_rows = rows.map((row) => {
      const values: Record<string, unknown> = {
        ...row,
        ...Object.fromEntries(
          column_labels.flatMap((label) => {
            const value = metric_value(row.model, label, discovery_set)
            return value === undefined ? [] : [[label.key, value]]
          }),
        ),
        Model: row.model.model_name,
        'Training Set': {
          datasets: row.model.training_sets,
          materials: row.model.n_training_materials,
          structures: row.model.n_training_structures,
        },
        Targets: row.model.targets,
        Org: { logos: row.org_logos, authors: row.authors },
      }
      return Object.fromEntries(
        ordered_columns.map(({ id, key = id }) => {
          const value = values[key]
          return [id, typeof value === `string` ? strip_html(value) : value]
        }),
      )
    })
    const references = Object.fromEntries(
      [
        `wbm_summary`,
        `wbm_initial_atoms`,
        `wbm_relaxed_atoms`,
        `wbm_symmetry`,
        `phonondb_pbe_103_structures`,
        `phonondb_pbe_103_kappa_no_nac`,
        `dynamat_v1_0_md_trajectories`,
        `diatomics_dft_reference`,
      ].map((key) => {
        const entry = data_files[key]
        if (typeof entry === `string`)
          throw new TypeError(`Invalid reference file: ${key}`)
        const { url, path, md5 } = entry
        return [key, { url, path, md5 }]
      }),
    )
    download(
      JSON.stringify(
        {
          benchmark_revision: { ...BENCHMARK_REVISION, development: import.meta.env.DEV },
          url: location.href,
          exported_at: new Date().toISOString(),
          discovery_set,
          cps_discovery_set: `unique_prototypes`,
          filters: { ...filters.config, selected_only: filters.show_selected_only },
          sort,
          columns: ordered_columns.map(({ id, key, label, format }) => ({
            id,
            key,
            label,
            format,
          })),
          weights: score_weight_records(),
          references,
          models: rows.map((row) => ({
            model_key: row.model_key,
            model_version: row.model.model_version,
            prediction_files: row.Links.pred_files.files,
          })),
          rows: exported_rows,
        },
        null,
        2,
      ),
      `matbench-discovery-view.json`,
      `application/json`,
    )
  }

  let at = $state<{ x: number; y: number } | null>(null)
  let model_key = $state(``)
  let model = $derived(MODELS.find((md) => md.model_key === model_key))
  let selected = $derived(comparison.keys.has(model_key))

  let actions: CmdAction[] = $derived.by(() => {
    if (!model) return []
    const { model_name: name } = model
    const n_selected = comparison.keys.size
    return [
      {
        id: `toggle`,
        label: selected ? `Remove ${name} from comparison` : `Add ${name} to comparison`,
        action: () => comparison.toggle(model_key),
      },
      {
        id: `open`,
        label:
          selected && n_selected > 1
            ? `Compare ${n_selected} selected models`
            : `Compare ${name} with…`,
        action: () => comparison.open_with(model_key),
      },
      {
        id: `page`,
        label: `Open ${name} model page`,
        action: () => void goto(`/models/${model_key}`),
      },
    ]
  })

  function open_menu(event: MouseEvent) {
    // Links, buttons and inputs keep the browser's own menu (open in new tab, copy link).
    const target = event.target instanceof Element ? event.target : null
    if (!target || target.closest(`a, button, input, select`)) return
    const key = row_model_key(target.closest(`tbody tr`))
    if (!key) return
    event.preventDefault()
    event.stopPropagation() // capture phase: preempts HeatmapTable's column menu
    model_key = key
    at = { x: event.clientX, y: event.clientY }
  }
</script>

{#snippet affiliation_cell({ row }: CellSnippetArgs)}
  {const metrics_row = $derived(row as MetricsRow)}
  <OrgLogos org_logos={metrics_row.org_logos} authors={metrics_row.authors} />
{/snippet}

{#snippet metric_cell({ row, col, val }: CellSnippetArgs)}
  {const row_model = $derived((row as MetricsRow).model)}
  <!-- scores whose test set informed the model say so in their tooltip (its name carries a †) -->
  {const informed = $derived(
    is_missing(val) ? undefined : test_set_informed_note(row_model, col as Label),
  )}
  {const coverage = $derived(
    col.key === ALL_METRICS.pbe_vib_freq_error.key
      ? row_model.metrics?.diatomics?.pbe_vib_freq_coverage
      : undefined,
  )}
  <!-- the fit count only earns its width when some elements lack a valid fit -->
  {#if coverage && coverage.n_valid < coverage.n_eligible}
    <span
      data-title={[
        `Valid fits: ${coverage.n_valid}/${coverage.n_eligible} reference-eligible elements. No valid fit: ${format_element_count(coverage.failed_elements)}. Unavailable curves: ${format_element_count(coverage.missing_elements)}.`,
        informed,
      ]
        .filter(Boolean)
        .join(`\n`)}>
      {is_finite_number(val) ? format_num(val, col.format ?? `.3f`) : `n/a`}
      <small style="font-weight: 400; opacity: 0.75;">
        · {coverage.n_valid}/{coverage.n_eligible}
      </small>
    </span>
  {:else if is_missing(val)}
    <span data-title={missing_metric_reason(row_model, col as Label)}>n/a</span>
  {:else if is_finite_number(val)}
    <!-- times, slowdowns and speed-weighted scores name their GPU in the tooltip -->
    <span
      data-title={[cost_annotation(row_model, col as Label), informed]
        .filter(Boolean)
        .join(`\n`) || undefined}>
      {format_metric(val, { unit: (col as Label).unit, format: col.format ?? `.3f` })}
    </span>
  {:else}
    {val}
  {/if}
{/snippet}

{#snippet links_cell({ val }: CellSnippetArgs)}
  {const links = $derived(val as LinkData)}
  <!-- one button per row instead of an icon per resource: the menu lists only what exists -->
  <Popover
    class="links-dropdown"
    aria-label="Links and files for {links.pred_files.name}">
    {#snippet trigger(trigger_props)}
      <button
        style="background: none; padding: 0"
        aria-label="Links and prediction files"
        {...trigger_props}>
        <Icon icon={LinkVariant} />
      </button>
    {/snippet}
    <ul style="list-style: none; margin: 0 0 0.5em; padding: 0">
      {#each resource_links as [key, label, icon] (key)}
        {const href = $derived(links[key])}
        {#if href}
          <li>
            <a {href} target="_blank" rel="noopener noreferrer">
              <Icon {icon} />
              {label}
            </a>
          </li>
        {/if}
      {/each}
    </ul>
    <h4 style="margin: 0">Prediction files</h4>
    <ol style="margin: 0; padding-left: 1em">
      {#each links.pred_files.files as { name: file_name, url, size } (url)}
        <li>
          <a href={url} target="_blank" rel="noopener noreferrer">{@html file_name}</a>
          {#if size}<small>({format_num(size, `.3~s`)}B)</small>{/if}
        </li>
      {/each}
    </ol>
  </Popover>
{/snippet}

<div class="ranking-context" role="group" aria-label="Ranking context">
  <strong>{metrics_data.length} of {cohort_models.length} eligible models</strong>
  {#if hidden.energy_only}· {hidden.energy_only} energy-only hidden by "require forces"{/if}
  {#if hidden.other}· {hidden.other} hidden by {hidden.energy_only
      ? `other `
      : ``}filters{/if}
  {#if n_unselected}· {n_unselected} not selected{/if}
  · {#if sort.length}Sorted by {#each sort as criterion, idx}{const label = $derived(
        columns.find((col) => col.id === criterion.column)?.label,
      )}{#if idx}{`, then `}{/if}{#if label}{@html label}{:else}{criterion.column}{/if}
      ({criterion.dir === `asc` ? `ascending` : `descending`}){/each}{:else}Sort order:
    see column headers{/if}
  {#if show_discovery_context}· Discovery: {DISCOVERY_SET_LABELS[discovery_set]
      .label}{/if}
  · Row numbers follow this filtered order.
  {#if show_informed_context || show_excluded_context || show_cps_context || n_inactive}
    <Popover class="table-notes" aria-label="Table notes">
      {#snippet trigger(trigger_props)}
        <button class="notes-button" aria-label="Table notes" {...trigger_props}>
          <Icon icon={InfoOutline} />
        </button>
      {/snippet}
      {#if n_inactive}
        <p>
          <strong>Eligible models</strong> are active models with results in this view.
          {n_inactive} inactive (e.g. superseded) models are left out; their scores remain on
          their model pages.
        </p>
      {/if}
      {#if show_informed_context}
        <p>
          <strong>†</strong> A benchmark test set informed the model's development
          (training data, tuning or checkpoint selection), so its affected scores are not
          blind tests. Hover the † for the tasks, click it for the evidence.
          <strong>?</strong>
          {UNANSWERED_NOTE}. No mark: the authors state that none did.
        </p>
      {/if}
      {#if show_excluded_context}
        <p>
          <strong>*</strong> The model's diatomics metrics exclude some element pairs. Hover
          the * to see which ones and why.
        </p>
      {/if}
      {#if show_cps_context}
        <p>
          <strong>CPS</strong> combines discovery F1 ({cps_share(`F1`)}), geometry RMSD
          AUC ({cps_share(`RMSD`)}), and phonons κ<sub>SRME</sub> ({cps_share(`κ_SRME`)}).
          MD and diatomics are excluded. CPS uses unique-prototype discovery scores.
        </p>
      {/if}
    </Popover>
  {/if}
</div>

<!-- its own Export menu below adds provenance, so the built-in export pane stays off -->
<HeatmapTable
  export_formats={[]}
  data={metrics_data as RowData[]}
  row_key="model_key"
  {columns}
  bind:sort
  bind:visible_rows
  {pagination}
  show_row_numbers
  default_num_format=".3f"
  bind:show_heatmap={filters.show_heatmap}
  bind:column_order
  on_row_double_click={toggle_row_model}
  {...rest}
  oncontextmenucapture={open_menu}
  class={[`leaderboard`, rest.class]}
  style="--table-row-num-padding-left: 0; --table-column-max-width: 14.4em;">
  {#snippet controls()}
    <TableControls
      bind:columns={() => columns, set_columns}
      {filters}
      models={cohort_models}
      {visible_rows}>
      {#snippet leading()}
        <a href="/contribute">Submit a model</a>
        <a
          href="/rss.xml"
          data-toolbar-optional
          style="margin-inline: 0.25em"
          title="Follow new model submissions in your RSS reader"
          {@attach tooltip()}>
          <Icon icon={RSS} /> RSS
        </a>
        <button
          class="table-guide"
          data-toolbar-optional
          type="button"
          onclick={(event) => event.currentTarget.focus()}
          title={`Select a column heading to sort. Hover labels for definitions and n/a cells for missing-result explanations. Click plotted models or double-click table rows to highlight them across tables and plots. Use Compare to view them side by side.\n\nTraining Set counts distinct materials, with relaxation frames in parentheses.`}
          {@attach tooltip({
            touch_focus: true,
            placement: `bottom`,
            wrap: `normal`,
            style: `white-space: pre-line; --tooltip-max-width: 32rem; --tooltip-padding: 0.75em 1em`,
          })}>
          How to read the table
        </button>
      {/snippet}
      {#snippet trailing()}
        <ActionMenu
          aria-labelledby={export_id}
          style="font-size: 0.9em"
          actions={export_actions}>
          {#snippet trigger(props)}
            <button
              {...props}
              id={export_id}
              style="margin-left: auto; white-space: nowrap; flex-shrink: 0">
              <Icon icon={Download} /> Export
            </button>
          {/snippet}
        </ActionMenu>
      {/snippet}
    </TableControls>
  {/snippet}
</HeatmapTable>

<!-- Press dismissal prevents the right-click's mouseup from immediately closing the menu. -->
<ActionMenu
  {actions}
  bind:at
  trigger="none"
  dismiss={{ dismiss_on: `press` }}
  aria-label="Model row actions"
  style="font-size: 12px; --action-menu-padding: 0; --action-menu-item-padding: 3pt 8pt; --action-menu-item-radius: 0" />

<style>
  /* DataTable hides its toolbar until hover; the leaderboard's filters and Compare
  button are primary navigation, so keep them visible */
  :global(.table-container.leaderboard > .control-buttons) {
    opacity: 1;
    pointer-events: auto;
    flex-wrap: wrap;
    justify-content: flex-start;
    align-items: baseline;
    gap: 0.5em 0.75em;
    /* size the container from the table, not the toolbar's unwrapped contents */
    contain: inline-size;
  }
  :global(.table-container.leaderboard > .control-buttons > :is(button, a)) {
    flex-shrink: 0;
    white-space: nowrap;
  }
  /* compared rows get DataTable's row-selection ring, under their own class: DataTable
  sets its `selected` class from its own row selection, which the leaderboard leaves off */
  :global(.leaderboard tr.compared td:not(.cell-selected)) {
    box-shadow:
      inset 0 1px var(--table-accent),
      inset 0 var(--compared-row-bottom, -1px) var(--table-accent),
      inset 0 0 0 100vmax var(--highlight-bg, rgba(74, 158, 255, 0.15));
  }
  :global(.leaderboard tr.compared td.pinned) {
    --compared-row-bottom: -2px;
  }
  .table-guide {
    font: inherit;
    background: none;
    color: var(--link-color);
    padding: 0;
    cursor: pointer;
  }
  .ranking-context {
    margin-block: 0.6rem;
    font-size: 0.85em;
    text-align: center;
    color: var(--text-secondary);
  }
  @media (pointer: coarse), (max-width: 600px) {
    :global(.leaderboard td[data-col='Links'] button) {
      display: inline-grid;
      place-items: center;
      min-width: 32px;
      min-height: 36px;
    }
  }
  /* the model-name markers built in assemble_row_data */
  :global(td :is(a.informed, a.unanswered, span.excluded)) {
    margin-inline-start: 0.2em;
    text-decoration: none;
  }
  :global(td span.excluded) {
    cursor: pointer;
  }
  :global(td a.unanswered) {
    font-size: 0.8em;
  }
  .notes-button {
    background: none;
    padding: 0 0.2em;
    font: inherit;
    color: inherit;
    display: inline-flex;
    vertical-align: -0.15em; /* centers the icon on the text, middle sits ~1.5px low */
  }
  :global(.table-notes) {
    max-width: min(32em, 90vw);
    text-align: start;
    p {
      margin: 0.4em 0;
    }
  }
</style>
