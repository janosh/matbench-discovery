<script lang="ts" generics="T extends object">
  import { goto } from '$app/navigation'
  import { comparison } from '#lib/model-comparison.svelte.ts'
  import type { Label, DiscoverySet } from '#lib/types.ts'
  import { extent } from 'd3-array'
  import { format_value_or_num } from 'matterviz/labels'
  import { pareto_staircase, running_best_line, ScatterPlot } from 'matterviz/plot'
  import type { AxisConfig, DataSeries, InternalPoint } from 'matterviz/plot'
  import type { ComponentProps } from 'svelte'
  import { Icon, MultiSelect } from 'svelte-widgets'
  import { Close } from 'svelte-widgets/icons'
  import {
    ALL_METRICS,
    DISCOVERY_SET_LABELS,
    format_property_path,
    format_relative_time,
    HYPERPARAMS,
    scatter_options,
    title_case,
  } from '#lib/labels.ts'
  import {
    cost_annotation,
    get_nested_value,
    label_data_path,
    metric_data_path,
  } from '#lib/metrics.ts'
  import { is_finite_number } from 'matterviz/utils'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { string_from_param } from 'svelte-widgets/browser'
  import { untrack } from 'svelte'

  // Keep size-select labels short by dropping discovery-set segments and abbreviating
  // "Geometry Optimization" to "Geo Opt".
  const discovery_set_keys = Object.keys(DISCOVERY_SET_LABELS)
  const format_size_option_path = (path: string): string =>
    format_property_path(
      path
        .split(`.`)
        .filter((part) => !discovery_set_keys.includes(part))
        .join(`.`),
    ).replace(`Geometry Optimization`, `Geo Opt`)

  type ScatterOption = Label &
    Record<string, unknown> & { categories?: Record<string, string> }

  // Resolve each axis path/date conversion once per selection, not per model.
  const label_accessor = (label: ScatterOption | undefined) => {
    const path = label ? metric_data_path(label, discovery_set) : ``
    const is_date = path.includes(`date`)
    const categories = label?.categories && Object.keys(label.categories)
    return (model: T): unknown => {
      const value = get_nested_value(model, path)
      if (value == null) return undefined
      if (categories) {
        const idx = categories.indexOf(String(value))
        return idx === -1 ? undefined : idx
      }
      return is_date ? new Date(String(value)).getTime() : value
    }
  }

  let {
    models,
    model_filter = () => true,
    item_name = `models`,
    get_identity = (model: T) => ({
      key: String(get_nested_value(model, `model_key`)),
      name: String(get_nested_value(model, `model_name`)),
      href: `/models/${get_nested_value(model, `model_key`)}`,
    }),
    show_model_labels = true,
    // Bindable so page headings can track user-selected axes.
    x_key = $bindable(ALL_METRICS.κ_SRME.key),
    y_key = $bindable(ALL_METRICS.CPS.key),
    color_key = $bindable(ALL_METRICS.F1.key),
    options = scatter_options,
    show_pareto_frontier = false,
    model_selection = true,
    point_events,
    discovery_set = `unique_prototypes`,
    size_key = $bindable(HYPERPARAMS.model_params.key),
    bleed = true,
    url_prefix = ``,
    url_defaults,
    ...rest
  }: ComponentProps<typeof ScatterPlot> & {
    models: T[]
    model_filter?: (model: T) => boolean
    item_name?: string
    get_identity?: (record: T) => { key: string; name: string; href: string }
    show_model_labels?: boolean
    x_key?: string
    y_key?: string
    color_key?: string
    // Labels selectable for the axes, color and size; keys must be unique
    options?: ScatterOption[]
    // trace the staircase of non-dominated models (needs better-direction on both axes)
    show_pareto_frontier?: boolean
    // Share model picks with tables and other plots; dataset plots navigate instead.
    model_selection?: boolean
    discovery_set?: DiscoverySet
    size_key?: string
    // span the full viewport width (the default on task pages, off inside dialogs)
    bleed?: boolean
    // Separate a comparison dialog's plot controls from the page beneath it.
    url_prefix?: string
    // Defaults can follow the active task when this plot survives navigation.
    url_defaults?: Partial<Record<'x' | 'y' | 'color' | 'size', string>>
  } = $props()

  const scale_dims = [`x`, `y`, `color`, `size`] as const
  const dim_labels = { x: `X`, y: `Y`, color: `Color`, size: `Size` } as const
  const scale_types = [`log`, `arcsinh`] as const
  let options_by_key = $derived(Object.fromEntries(options.map((opt) => [opt.key, opt])))
  const numeric_options = $derived(options.filter((option) => !option.categories))
  const numeric_keys = $derived(new Set(numeric_options.map(({ key }) => key)))
  let axes = $derived({
    x: options_by_key[x_key],
    y: options_by_key[y_key],
    color_value: options_by_key[color_key],
    size_value: options_by_key[size_key],
  })
  const color_entries = $derived(
    axes.color_value?.categories && Object.entries(axes.color_value.categories),
  )

  let axis_accessors = $derived(Object.values(axes).map(label_accessor))

  let display = $state({ x_grid: true, y_grid: true })

  let filtered_models = $derived(models.filter(model_filter))
  let models_by_name = $derived(
    Object.groupBy(filtered_models, (model) => get_identity(model).name),
  )
  const model_count = (prop: ScatterOption): number => {
    const accessor = label_accessor(prop)
    return filtered_models.filter((model) => is_finite_number(accessor(model))).length
  }

  const format_label_title = (prop: Label | undefined): string =>
    `${prop?.label ?? ``}${prop?.better ? ` (${prop?.better}=better)` : ``}`
  // fallback is a trimmed float, not `~s`: SI prefixes render 0.5 as "500m", and all
  // labels with big-count values (model params, training size) set format `~s` anyway
  const colorbar_tick_format = (prop: Label | undefined): string =>
    (prop?.format ?? `.2~f`).replace(/(?<precision>\.\d+)f$/, `$<precision>~f`)

  let plot_data = $derived(
    filtered_models.flatMap((model) => {
      const values = axis_accessors.map((accessor) => accessor(model))
      if (!values.every(is_finite_number)) return []
      const [x, y, color_value, size_value] = values
      const { name: model_name, key: model_key, href } = get_identity(model)
      const benchmark_added = get_nested_value(model, `dates.benchmark_added`)
      const days_ago =
        typeof benchmark_added === `string` ? format_relative_time(benchmark_added) : ``
      const metadata = {
        ...model,
        model_key,
        model_name,
        href,
        days_ago,
        color_value,
        size_value,
      }
      return [{ x, y, color_value, size_value, metadata }]
    }),
  )
  type PointMetadata = (typeof plot_data)[number][`metadata`]

  // Auto-log spans two decades; explicit log preferences use arcsinh across zero.
  const default_scale = (value_key: keyof typeof axes): 'linear' | 'log' | 'arcsinh' => {
    const prop = axes[value_key]
    if (prop?.categories || label_data_path(prop).includes(`date`)) return `linear`
    const [min, max] = extent(plot_data, (point) => point[value_key])
    if (min === undefined || max === undefined) return `linear`
    if (prop?.scale_type === `log`) return min > 0 ? `log` : `arcsinh`
    return prop?.scale_type ?? (min > 0 && 100 * min <= max ? `log` : `linear`)
  }
  let default_scales = $derived({
    x: default_scale(`x`),
    y: default_scale(`y`),
    color: default_scale(`color_value`),
    size: default_scale(`size_value`),
  })
  const axis_keys = $derived({ x: x_key, y: y_key, color: color_key, size: size_key })
  // Keep linear choices through data updates, but forget them when a property changes.
  let linear_keys = $state<Partial<Record<(typeof scale_dims)[number], string>>>({})
  $effect(() => {
    for (const dim of scale_dims) {
      if (linear_keys[dim] !== axis_keys[dim]) linear_keys[dim] = undefined
    }
  })
  const scales = $derived({
    x: linear_keys.x === x_key ? `linear` : default_scales.x,
    y: linear_keys.y === y_key ? `linear` : default_scales.y,
    color: linear_keys.color === color_key ? `linear` : default_scales.color,
    size: linear_keys.size === size_key ? `linear` : default_scales.size,
  })
  const initial_keys = untrack(() => axis_keys)
  const default_keys = $derived({ ...initial_keys, ...url_defaults })
  const param_key = (key: string): string => (url_prefix ? `${url_prefix}_${key}` : key)
  // Models hidden with the "Show" picker (all start visible), kept in the URL to share
  let hidden_keys = $state(new Set<string>())
  bind_url_params(
    (params) => {
      x_key = string_from_param(params, param_key(`x`), default_keys.x, numeric_keys)
      y_key = string_from_param(params, param_key(`y`), default_keys.y, numeric_keys)
      color_key = string_from_param(
        params,
        param_key(`color`),
        default_keys.color,
        options_by_key,
      )
      size_key = string_from_param(
        params,
        param_key(`size`),
        default_keys.size,
        numeric_keys,
      )
      linear_keys = Object.fromEntries(
        scale_dims
          .filter((dim) => params.get(param_key(`${dim}_scale`)) === `linear`)
          .map((dim) => [dim, axis_keys[dim]]),
      )
      hidden_keys = new Set(params.get(param_key(`hidden`))?.split(`,`).filter(Boolean))
    },
    () => [
      ...scale_dims.flatMap((dim) => [
        [param_key(dim), axis_keys[dim], default_keys[dim]] as const,
        [param_key(`${dim}_scale`), scales[dim], default_scales[dim]] as const,
      ]),
      [param_key(`hidden`), [...hidden_keys].join(`,`), ``] as const,
    ],
  )
  // hidden models drop out of the frontier and selection too, not just the markers
  const visible_data = $derived(
    plot_data.filter(({ metadata }) => !hidden_keys.has(metadata.model_key)),
  )

  // Staircase through the non-dominated models, tracing the boundary of the dominated
  // region. With a date on the x-axis it becomes the running best over time (records
  // extended to today); otherwise it needs a better-direction on both axes.
  let pareto_series = $derived.by((): DataSeries<PointMetadata> | null => {
    const [x_better, y_better] = [axes.x?.better, axes.y?.better]
    if (!show_pareto_frontier || !y_better) return null

    const line_series = (label: string, xs: number[], ys: number[]) => ({
      x: xs,
      y: ys,
      label,
      markers: `line` as const,
      line_style: { color: `gray`, width: 1.5, dash: `5 3` },
    })

    if (label_data_path(axes.x).includes(`date`)) {
      // field-progress view: which releases moved the frontier, and where it stands
      const line = running_best_line(visible_data, y_better, Date.now())
      return line && line_series(`Running best`, line.x, line.y)
    }

    if (!x_better) return null
    const staircase = pareto_staircase(visible_data, x_better, y_better)
    return staircase && line_series(`Pareto frontier`, staircase.x, staircase.y)
  })

  // Suppress hover on the frontier line: its staircase corners are not models (no
  // metadata), so snapping to them showed a useless tooltip. Frontier vertices that ARE
  // models still get the model tooltip: the model series win the closest-point tie by
  // coming first in `series`.
  // Axis or data changes invalidate the previous point's values and category indices.
  let tooltip_point: InternalPoint | null = $derived.by(() => {
    void plot_data
    return null
  })
  $effect(() => {
    if (tooltip_point && !tooltip_point.metadata) tooltip_point = null
  })

  // Keep the plot readable when selected models have no data on its current axes.
  const has_selection = $derived(
    model_selection &&
      visible_data.some(({ metadata }) => comparison.keys.has(metadata.model_key)),
  )
  // frontier models (x -> y): each vertical step ends at one, horizontal corners and tails don't
  const frontier = $derived.by(() => {
    if (!pareto_series) return null
    const { x, y } = pareto_series
    const records = new Map<number, number>()
    for (let idx = 0; idx < x.length; idx++)
      if (idx === 0 || y[idx] !== y[idx - 1]) records.set(x[idx], y[idx])
    return records
  })
  const is_dimmed = ({ x, y, metadata }: (typeof plot_data)[number]) =>
    has_selection
      ? !comparison.keys.has(metadata.model_key)
      : frontier !== null && frontier.get(x) !== y
  const series_label = ({ model_name, model_key }: PointMetadata) =>
    (models_by_name[model_name]?.length ?? 0) > 1
      ? `${model_name} (${model_key})`
      : model_name
  const model_options = $derived(
    plot_data
      .map(({ metadata }) => ({ key: metadata.model_key, label: series_label(metadata) }))
      .toSorted((opt1, opt2) => opt1.label.localeCompare(opt2.label)),
  )
  // Highlighted models come last so they paint over the dimmed field (matterviz places
  // labels independent of series order).
  let series: DataSeries<PointMetadata>[] = $derived([
    ...visible_data
      .toSorted((pt1, pt2) => Number(is_dimmed(pt2)) - Number(is_dimmed(pt1)))
      .map((point) => {
        const { x, y, color_value, size_value, metadata } = point
        const { model_key, model_name } = metadata
        const dimmed = is_dimmed(point)
        return {
          id: model_key,
          x: [x],
          y: [y],
          label: series_label(metadata),
          markers: `points` as const,
          metadata,
          // uniform circles: color and size already encode data, and cycling 7 shapes
          // across 30+ models distinguished nothing while adding visual noise
          point_style: {
            fill: color_entries?.[color_value]?.[1],
            symbol_type: `Circle` as const,
            ...(dimmed
              ? { fill_opacity: 0.3, stroke_opacity: frontier ? 0.3 : 1 }
              : has_selection && { stroke: `currentColor` }),
          },
          color_values: color_entries ? undefined : [color_value],
          size_values: [size_value],
          point_label:
            show_model_labels && (frontier || !dimmed)
              ? { text: model_name, font_size: `12px`, auto_placement: true }
              : undefined,
        }
      }),
    ...(pareto_series ? [pareto_series] : []),
  ])

  const axis_config = (dim: 'x' | 'y'): AxisConfig => ({
    options: numeric_options,
    selected_key: axes[dim]?.key,
    label: axes[dim]?.label,
    format: axes[dim]?.format,
    scale_type: label_data_path(axes[dim]).includes(`date`) ? `time` : scales[dim],
    ticks: 5,
    // Scores whose upper bound is ideal (CPS, combined score) show how far models are from it
    range:
      axes[dim]?.better === `higher` ? [null, axes[dim]?.range?.[1] ?? null] : undefined,
  })
  const picker_id = $props.id()
  // Mount the plot once it nears the viewport: its markers and label placement were
  // ~45% of the landing page's startup task, though it sits below the leaderboard.
  let near_view = $state(false)
  let width = $state(0)
  let wrapper = $state<HTMLDivElement>()
  let pointer_on_plot = false // last click landed in this plot (Esc scoping)
  const mount_when_near = (node: HTMLElement) => {
    const observer = new IntersectionObserver(
      ([entry]) => {
        if (!entry?.isIntersecting) return
        near_view = true
        observer.disconnect()
      },
      { rootMargin: `50% 0px` },
    )
    observer.observe(node)
    return () => observer.disconnect()
  }
</script>

<svelte:window
  onpointerdowncapture={({ target }) =>
    (pointer_on_plot = target instanceof Node && Boolean(wrapper?.contains(target)))}
  onkeydown={(event) => {
    // only Esc aimed at this plot (or at nothing right after clicking it) clears the
    // selection: Esc also closes nav menus and table cell selections, which must keep it
    const { key, defaultPrevented, target } = event
    const on_plot =
      (target === document.body && pointer_on_plot) ||
      (target instanceof Element &&
        wrapper?.contains(target) &&
        !target.closest(`dialog, input, textarea, select, [role="listbox"], [popover]`))
    if (key === `Escape` && !defaultPrevented && model_selection && on_plot)
      comparison.set([])
  }}
/>

<div
  class={[`dynamic-scatter`, bleed && `bleed-1400`]}
  style="margin-block: 2em"
  bind:this={wrapper}
  bind:clientWidth={width}
  {@attach mount_when_near}
>
  <div class="controls-row">
    <div class="property-picker">
      <label for="{picker_id}-size">Marker size</label>
      <MultiSelect
        options={numeric_options}
        id={`${picker_id}-size`}
        value={axes.size_value}
        mode="single"
        min_select={1}
        key={(opt: ScatterOption) => opt.key}
        on_change={(event) => {
          if (event.type === `add` && event.option) size_key = event.option.key
        }}
        style="flex: none; width: 200px; min-width: 0; margin: 0; --sms-min-height: 28px"
        ul_selected_props={{
          style: `flex-wrap: nowrap; overflow: hidden; min-width: 0;`,
        }}
        li_selected_props={{
          style: `font-size: 14px; min-width: 0; max-width: 100%; overflow: hidden;`,
        }}
      >
        {#snippet children({ option: prop, type })}
          <span class:selected-label={type === `selected`}>
            {@html prop.label}
            <small
              >{@html format_size_option_path(label_data_path(prop))} · {model_count(
                prop,
              )}
              {item_name}</small
            >
          </span>
        {/snippet}
      </MultiSelect>
    </div>
    {#each scale_types as scale_type (scale_type)}
      {@const dims = scale_dims.filter((dim) => default_scales[dim] === scale_type)}
      {#if dims.length}
        <div
          class="log-controls"
          role="group"
          aria-label={scale_type === `log` ? `Logarithmic scales` : `Arcsinh scales`}
        >
          <strong>{scale_type === `log` ? `Log Scale` : `Arcsinh`}</strong>
          {#each dims as dim (dim)}
            <label>
              <input
                type="checkbox"
                bind:checked={
                  () => scales[dim] === scale_type,
                  (checked) => (linear_keys[dim] = checked ? undefined : axis_keys[dim])
                }
              />
              {dim_labels[dim]}
            </label>
          {/each}
        </div>
      {/if}
    {/each}
    <div class="models-picker">
      <label for="{picker_id}-shown">Show</label>
      <!-- checkbox list instead of a legend: 50+ legend items buried the plot -->
      <MultiSelect
        id="{picker_id}-shown"
        options={model_options}
        bind:value={
          () => model_options.filter(({ key }) => !hidden_keys.has(key)),
          (shown) => {
            // start from the old set so models not plotted on these axes stay hidden
            const shown_keys = new Set(shown.map(({ key }) => key))
            const next = new Set(hidden_keys)
            for (const { key } of model_options) {
              if (shown_keys.has(key)) next.delete(key)
              else next.add(key)
            }
            hidden_keys = next
          }
        }
        key={(opt: { key: string }) => opt.key}
        keep_selected_in_dropdown="checkboxes"
        select_all_option
        max_visible_chips={0}
        labels={{
          more_chips: (count: number) =>
            `${count} of ${model_options.length} ${item_name}`,
        }}
        placeholder="No {item_name}"
        style="flex: none; width: 200px; margin: 0; --sms-min-height: 28px; font-size: 14px; --sms-selected-bg: transparent; --sms-selected-li-padding: 0; --sms-li-selected-plain-bg: transparent; --sms-li-selected-plain-border: 1px solid transparent"
      />
    </div>
    {#if model_selection && comparison.keys.size}
      <button
        type="button"
        class="clear-highlight"
        onclick={() => comparison.set([])}
        title="Clear the highlighted models (Esc)"
        aria-label="Clear {comparison.keys.size} highlighted models"
      >
        {comparison.keys.size} highlighted <Icon icon={Close} />
      </button>
    {/if}
    {#if pareto_series}
      <!-- key for the one line that isn't a model -->
      <span style="display: flex; align-items: center; gap: 0.4em; font-size: 14px">
        <svg width="24" height="8" aria-hidden="true">
          <path d="M0 4h24" stroke="gray" stroke-width="1.5" stroke-dasharray="5 3" />
        </svg>
        {pareto_series.label}
      </span>
    {/if}
  </div>

  {#if !plot_data.length}
    <p style="text-align: center">No {item_name} have values for all selected columns.</p>
  {:else if model_options.every(({ key }) => hidden_keys.has(key))}
    <p style="text-align: center">
      No {item_name} shown.
      <button type="button" onclick={() => (hidden_keys = new Set())}>Show all</button>
    </p>
  {/if}

  {#if !near_view}
    <!-- same height as the plot, including a height in a style override (rest.style) -->
    <div style="height: 600px; {rest.style ?? ``}"></div>
  {:else}
    <!-- page-colored halo keeps labels readable where they cross grid lines or the best-so-far line -->
    <ScatterPlot
      style="height: 600px; --scatter-point-label-halo: var(--page-bg)"
      {series}
      bind:tooltip_point
      legend={null}
      padding={{ b: 70 }}
      x_axis={axis_config(`x`)}
      y_axis={axis_config(`y`)}
      on_axis_change={(axis, key) => {
        if (axis === `x`) x_key = key
        else if (axis === `y`) y_key = key
      }}
      bind:display
      color_scale={{
        scheme: `interpolateViridis`,
        // Compress below one so small counts get more of the color range.
        type:
          scales.color === `arcsinh`
            ? { type: `arcsinh`, threshold: 0.25 }
            : scales.color,
      }}
      size_scale={{
        // phone-width plots get smaller markers so clusters overlap less
        radius_range: width && width < 600 ? [3, 10] : [4, 13],
        type: scales.size,
      }}
      color_bar={{
        title: format_label_title(axes.color_value),
        tick_format: colorbar_tick_format(axes.color_value),
        property_options: options,
        selected_property_key: color_key,
        on_property_change: (key) => (color_key = key),
        categories:
          color_entries &&
          Object.fromEntries(
            color_entries.map(([category, color]) => [title_case(category), color]),
          ),
      }}
      label_placement_config={{
        leader_line_threshold: 15,
        max_neighbors: { count: 3, radius: 40 },
        // Avoid blocking point-tween frames while axes change scale.
        sa_iterations: 100,
        // Crowded clusters trade covering markers against label collisions; 3x matterviz's
        // default marker weight halves covered markers on the CPS plot without new collisions
        weights: { marker: 300 },
      }}
      point_events={{
        ...point_events,
        onclick: (payload) => {
          const { model_key, href } = payload.point.metadata ?? {}
          if (model_selection && typeof model_key === `string`)
            comparison.toggle(model_key)
          else if (typeof href === `string`) void goto(href)
          point_events?.onclick?.(payload)
        },
      }}
      {...rest}
    >
      {#snippet controls_extra()}
        <label title="Toggle point labels on the plot">
          <input type="checkbox" bind:checked={show_model_labels} /> Show Labels
        </label>
      {/snippet}

      {#snippet tooltip({ x_formatted, y_formatted, metadata })}
        {#if metadata}
          <strong>{metadata.model_name}</strong><br />
          {@html axes.x?.label}: {x_formatted}
          {#if axes.x?.key === `benchmark_added` && metadata.days_ago}
            <small>({metadata.days_ago})</small>{/if}<br />
          {@html axes.y?.label}: {y_formatted}<br />
          {#if is_finite_number(metadata.color_value) && ![`model_params`, `benchmark_added`].includes(axes.color_value?.key ?? ``)}
            {@html axes.color_value?.label}:
            {color_entries
              ? title_case(color_entries[metadata.color_value][0])
              : format_value_or_num(metadata.color_value, axes.color_value?.format)}<br />
          {/if}
          {#if is_finite_number(metadata.size_value)}
            {@html axes.size_value.label}:
            {format_value_or_num(metadata.size_value, axes.size_value.format)}<br />
          {/if}
          <!-- time or speed-weighted axes name their GPU -->
          {@const cost = [axes.x, axes.y]
            .map((axis) => axis && cost_annotation(metadata, axis))
            .find(Boolean)}
          {#if cost}<small>{cost}</small><br />{/if}
          {#if model_selection}<small>Click to select or deselect this model.</small>{/if}
        {/if}
      {/snippet}
    </ScatterPlot>
  {/if}
</div>

<style>
  /* phones: the plot takes nearly the full screen width (page margin is 1rem otherwise) */
  @media (max-width: 600px) {
    .dynamic-scatter.bleed-1400 {
      --margin: 4px;
    }
  }
  /* Width set here, not in point_style: matterviz pads axis ranges by the widest marker
     stroke, so a selection's thicker ring would shift every point and re-place all labels */
  div.dynamic-scatter :global(path.marker[stroke='currentColor']:not(.is-hovered)) {
    stroke-width: 1.5;
  }
  /* labels of dimmed points (fill_opacity 0.3 in point_style) fade less than their markers */
  div.dynamic-scatter :global(path.marker[fill-opacity='0.3'] ~ text.label-text) {
    opacity: 0.6;
  }
  div.controls-row {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: center;
    gap: 1ex 1.6em;
    margin: 0 0 1em;
    /* paint above the (later-DOM) plot so the open dropdown stays interactive */
    position: relative;
    z-index: 1;
  }
  div.log-controls,
  div.log-controls label,
  .property-picker,
  .models-picker {
    display: flex;
    align-items: center;
  }
  div.log-controls {
    gap: 0.6em;
    font-size: 14px;
    white-space: nowrap;
  }
  div.log-controls label {
    gap: 0.25em;
  }
  div.controls-row label {
    font-weight: 500;
    font-size: 14px;
  }
  :is(.property-picker, .models-picker) :global {
    /* property options carry a data path and model count, so lists outgrow the 200px field */
    ul.options {
      width: max-content;
      min-width: 100%;
      max-width: min(34em, 90vw);
      /* on phones the field sits right of its label, so grow leftwards to stay on screen */
      @media (max-width: 600px) {
        left: auto;
        right: 0;
        max-width: calc(100vw - 4rem);
      }
    }
    /* zebra stripes like table rows (app.css) to tell adjacent options apart */
    ul.options > li:nth-child(odd):not(.active) {
      background: var(--table-odd);
    }
  }
  .models-picker :global {
    /* checkboxes a bit smaller than MultiSelect's 16px, centered on their label */
    ul.options > li:has(> input.option-checkbox) {
      display: flex;
      align-items: center;
    }
    input.option-checkbox {
      width: 13px;
      height: 13px;
      margin: 0 8px 0 0;
      flex-shrink: 0;
    }
    /* the "N of M" count summarizes the selection, it isn't a chip to click */
    button.more-chips {
      pointer-events: none;
    }
    /* keep the "remove all" × inside the field: the count list must shrink instead */
    ul.selected {
      min-width: 0;
    }
    button.remove-all {
      flex-shrink: 0;
    }
  }
  button.clear-highlight {
    display: inline-flex;
    align-items: center;
    gap: 0.3em;
    padding: 1pt 8pt;
    border-radius: 1em;
    font-size: 14px;
  }
  /* vertical padding keeps subscripts (N_structures) inside the clipped box,
     symmetric so the label stays centered */
  span.selected-label {
    display: block;
    padding-block: 0.25em;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
    small {
      display: none;
    }
  }
  .property-picker,
  .models-picker {
    gap: 0.5em;
    min-width: 0;
    label {
      white-space: nowrap;
    }
  }
</style>
