<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import {
    build_energy_parity_series,
    get_energy_parity_point,
    load_energy_parity_base,
    load_energy_parity_model,
    load_wbm_structure,
    structure_popup_placement,
  } from '#lib/parity/energy-parity.ts'
  import type {
    EnergyKind,
    EnergyParityBase,
    EnergyParityModel,
    EnergyParityPoint,
    StructurePopupPlacement,
  } from '#lib/parity/energy-parity.ts'
  import { ParityLoadController } from '#lib/parity/load-controller.svelte.ts'
  import type { LoadStatus } from '#lib/asset-loader.ts'
  import { to_error } from 'svelte-widgets/utils'
  import LoadError from '#lib/plot/LoadError.svelte'
  import { is_finite_number } from 'matterviz/utils'
  import type { ModelData } from '#lib/types.ts'
  import { compact_formula, FormulaText } from 'matterviz/composition'
  import { Spinner } from 'svelte-widgets'
  import type { AnyStructure } from 'matterviz/structure'
  import { BinnedScatterPlot, PARITY_METRICS } from 'matterviz/plot'
  import type {
    BinnedOverlaysConfig,
    BinnedPointPayload,
    DensePointSeries,
  } from 'matterviz/plot'
  import { tick, untrack } from 'svelte'
  import type { HTMLAttributes } from 'svelte/elements'

  let {
    model,
    energy_kind,
    onstatus,
    ...rest
  }: HTMLAttributes<HTMLElement> & {
    model: ModelData
    energy_kind: EnergyKind
    // notified on load-status changes, e.g. to show a spinner in a tab bar
    onstatus?: (status: LoadStatus) => void
  } = $props()

  type EnergyParityPointData = {
    material_id: string
    formula: string
    n_sites: number
    measure_text: string
  }
  type EnergyParityPayload = BinnedPointPayload<
    Record<string, unknown>,
    EnergyParityPointData
  >
  const EnergyParityScatter = BinnedScatterPlot<
    Record<string, unknown>,
    EnergyParityPointData
  >
  const structure_popup_size = { outer_width: 500, view_width: 460, view_height: 340 }
  const parity_overlays: BinnedOverlaysConfig = {
    ref_lines: [
      { type: `diagonal`, slope: 1, intercept: 0, style: { color: `var(--text-color)` } },
    ],
  }
  // small gap lets the popup sit over the (data-free) axis-label padding, so it moves
  // into the side gutter as soon as it clears the data area instead of needing a full
  // popup-width of empty space beside the plot
  const structure_popup_gap = 16
  const loading_spinner_style = `--spinner-size: 0.9em; --spinner-border-width: 2px; --spinner-margin: 0`

  // Wait for loading UI to paint; timeout avoids throttled rAF in background tabs.
  const wait_for_loading_paint = (): Promise<void> =>
    new Promise((resolve) => {
      const timeout_id = globalThis.setTimeout(resolve, 100)
      globalThis.requestAnimationFrame(() =>
        globalThis.requestAnimationFrame(() => {
          globalThis.clearTimeout(timeout_id)
          resolve()
        }),
      )
    })

  const load_controller = new ParityLoadController()
  $effect(() => onstatus?.(load_controller.status))
  // Immutable asset snapshots: avoid a reactive proxy for every one of the 257k rows.
  let base = $state.raw<EnergyParityBase>()
  let parity_model = $state.raw<EnergyParityModel>()
  let selected_point = $state<EnergyParityPoint | null>(null)
  let selected_structure = $state<AnyStructure | null>(null)
  let structure_error = $state(``)
  let structure_module_failed = $state(false)
  let structure_loading = $state(false)
  let plot_wrap = $state<HTMLElement>()
  // three.js stack (~MBs) loads only when a structure is first clicked, keeping it
  // out of every page's initial chunk graph
  let StructurePopup =
    $state<(typeof import('matterviz/convex-hull'))['StructurePopup']>()
  let popup_placement = $state<StructurePopupPlacement>({ side: `left`, left: 0, top: 0 })

  let parity = $derived(
    base && parity_model
      ? build_energy_parity_series(base, parity_model, energy_kind)
      : null,
  )
  let pairs = $derived(
    parity?.x.length ? { xs: [...parity.x], ys: [...parity.y] } : undefined,
  )
  // as in the scores, a missing prediction counts as an error of 5 eV/atom
  let mae = $derived.by(() => {
    if (!base || !pairs) return Number.NaN
    const [n_rows, n_shown] = [base.material_ids.length, pairs.xs.length]
    return (PARITY_METRICS.MAE(pairs) * n_shown + 5 * (n_rows - n_shown)) / n_rows
  })
  let series = $derived<DensePointSeries[]>(
    parity
      ? [
          {
            x: parity.x,
            y: parity.y,
            point_ids: parity.point_ids,
            size_values: parity.size_values,
            label: model.model_name,
            color: model.color,
          },
        ]
      : [],
  )
  let axis_label = $derived(
    energy_kind === `e-form` ? `E<sub>form</sub>` : `E<sub>hull dist</sub>`,
  )
  let energy_label = $derived(
    energy_kind === `e-form` ? `formation energy` : `convex hull distance`,
  )
  let x_label = $derived(`PBE ${axis_label}`)
  let y_label = $derived(`${model.model_name} ${axis_label}`)

  async function load_plot_data(model_key: string) {
    if (base && parity_model?.model_key === model_key) {
      load_controller.set_ready()
      return
    }

    clear_selection()
    await load_controller.run(async (is_current) => {
      await wait_for_loading_paint()
      if (!is_current()) return
      const [base_asset, model_asset] = await Promise.all([
        load_energy_parity_base(),
        load_energy_parity_model(model_key),
      ])
      if (!is_current()) return
      base = base_asset
      parity_model = model_asset
      // Keep status=loading while the expensive derived series and plot DOM render.
      await tick()
    })
  }

  $effect(() => {
    const model_key = model.model_key
    untrack(() => void load_plot_data(model_key))
  })

  function update_popup_placement() {
    if (!plot_wrap || !selected_point) return
    const rect = plot_wrap.getBoundingClientRect()
    popup_placement = structure_popup_placement({
      viewport_width: globalThis.innerWidth,
      plot_left: rect.left,
      plot_width: rect.width,
      plot_height: rect.height,
      popup_width: structure_popup_size.outer_width,
      gap: structure_popup_gap,
    })
  }

  function clear_selection() {
    selected_point = null
    selected_structure = null
    structure_error = ``
    structure_loading = false
  }

  function energy_parity_point_data(
    point_id: string | number | undefined,
  ): EnergyParityPointData | null {
    const row_idx = Number(point_id)
    if (!base || !Number.isInteger(row_idx)) return null

    const material_id = base.material_ids[row_idx]
    const formula = base.formulas[row_idx]
    const n_sites = base.n_sites[row_idx]
    if (!is_finite_number(n_sites)) return null
    const measure_text = formula
      ? `${material_id}\n${compact_formula(formula)}`
      : material_id
    return { material_id, formula, n_sites, measure_text }
  }

  async function show_structure(point_idx: number) {
    if (!base || !parity_model || !Number.isInteger(point_idx)) return
    const point = get_energy_parity_point(base, parity_model, point_idx, energy_kind)
    if (!point) return
    const selection_is_current = () => selected_point?.row_idx === point.row_idx
    selected_point = point
    selected_structure = null
    structure_error = ``
    structure_loading = true
    void tick().then(update_popup_placement)
    try {
      const [structure] = await Promise.all([
        load_wbm_structure(base, point.row_idx, point.material_id),
        StructurePopup ??
          import(`matterviz/convex-hull`).then(
            (mod) => (StructurePopup = mod.StructurePopup),
            (error: unknown) => {
              structure_module_failed = true
              throw error
            },
          ),
      ])
      if (selection_is_current()) selected_structure = structure
    } catch (error) {
      if (selection_is_current()) {
        structure_error = to_error(error).message
      }
    } finally {
      if (selection_is_current()) structure_loading = false
    }
  }
</script>

<svelte:window onresize={update_popup_placement} />

<!-- the plot has no visible heading of its own: the model page's tab bar acts as its
title, so label the section for screen readers instead -->
<section
  aria-label="ML vs DFT {energy_label} parity plot"
  bind:this={plot_wrap}
  {...rest}
  class={[`energy-parity-plot`, rest.class]}
  {@attach (node) => {
    const observer = new ResizeObserver(update_popup_placement)
    observer.observe(node)
    return () => observer.disconnect()
  }}>
  {#if load_controller.status === `error`}
    <LoadError
      error={load_controller.error_message}
      retry={[`Retry energy plot`, () => load_plot_data(model.model_key)]}>
      Could not load {model.model_name}'s energy plot.
    </LoadError>
  {:else if !parity || parity_model?.model_key !== model.model_key}
    <div class="plot-state">
      <Spinner
        text="Loading {energy_label} parity data..."
        style={loading_spinner_style} />
    </div>
  {:else}
    {#snippet energy_point_label({ point_data }: EnergyParityPayload)}
      {#if point_data}
        <span style="font-weight: 650">{point_data.material_id}</span>
        {#if point_data.formula}
          <br /><span style="font-weight: 400">
            <FormulaText text={compact_formula(point_data.formula)} />
          </span>
        {/if}
      {/if}
    {/snippet}

    <EnergyParityScatter
      {series}
      style="height: 520px"
      padding={{ l: 75 }}
      x_axis={{ label: x_label, format: `.2f` }}
      y_axis={{ label: y_label, format: `.2f` }}
      shared_xy_range
      range_padding={0.04}
      density={{ color_scale: { type: `log`, scheme: `interpolateMagma` } }}
      color_bar={{ title: `Density` }}
      size_scale={{ radius_range: [2, 18], pick_radius: `auto` }}
      overlays={parity_overlays}
      on_point_click={({ point }) => void show_structure(Number(point.point_id))}
      on_density_zoom={clear_selection}
      selected_point_id={selected_point?.row_idx ?? null}
      point_data={({ point }) => energy_parity_point_data(point.point_id)}
      point_labels={{
        render: energy_point_label,
        measure_text: ({ point, point_data }: EnergyParityPayload) =>
          point_data?.measure_text ?? String(point.point_id ?? ``),
      }}>
      {#snippet tooltip({ x, y, x_formatted, y_formatted, point_data })}
        {@html x_label}: {x_formatted} <small>eV/atom</small><br />
        {@html y_label}: {y_formatted} <small>eV/atom</small><br />
        MLFF - DFT error: {format_num(y - x, `+.3~`)} <small>eV/atom</small>
        {#if Math.abs(y - x) > 4.9999}<small>(or more, capped for scoring)</small>{/if}
        {#if point_data}
          <br />Points sized by N<sub>atoms</sub>: {format_num(point_data.n_sites, `.0f`)}
        {/if}
      {/snippet}

      {#snippet annotation()}
        {#if pairs}
          <div class="metric-annotation">
            MAE = {format_num(mae * 1000, `.3~`)} <small>meV/atom</small><br />
            R<sup>2</sup> = {format_num(PARITY_METRICS.R2(pairs), `.3~`)}
          </div>
        {/if}
      {/snippet}
    </EnergyParityScatter>

    {#if selected_point}
      {const point = $derived(selected_point)}
      <div
        class="popup-anchor {popup_placement.side}"
        style:left="{popup_placement.left}px"
        style:top="{popup_placement.top}px"
        style:--popup-gap="{structure_popup_gap}px">
        {#if selected_structure && StructurePopup}
          <StructurePopup
            structure={selected_structure}
            place_right={popup_placement.side === `right`}
            width={structure_popup_size.view_width}
            height={structure_popup_size.view_height}
            stats={{ formula: point.formula }}
            on_close={clear_selection}>
            {#snippet top_left({ formula_html })}
              <strong>{point.material_id}</strong>
              {#if formula_html}
                ({@html formula_html})<br />
              {:else}
                <br />
              {/if}
              PBE {@html axis_label}: {format_num(point.x, `.3~`)}
              <small>eV/atom</small><br />
              {model.model_name}
              {@html axis_label}: {format_num(point.y, `.3~`)}
              <small>eV/atom</small><br />
              MLFF - DFT error: {format_num(point.error, `+.3~`)}
              <small>eV/atom</small>
            {/snippet}
            {const has_geometry = $derived(model.metrics?.geo_opt?.index_file?.url)}
            <a
              href="/materials/geo-opt?id={point.material_id}{has_geometry
                ? `&model=${model.model_key}`
                : ``}"
              style="display: block; padding: 0.4em; text-align: center">
              {has_geometry
                ? `Compare relaxed structures`
                : `Compare other models’ relaxations`}
              →
            </a>
          </StructurePopup>
        {:else}
          <div
            class="structure-status {popup_placement.side}"
            role={structure_error ? `alert` : undefined}>
            {#if structure_loading}
              <Spinner
                text="Loading structure for {energy_label} point..."
                style={loading_spinner_style} />
            {:else}
              <p>Could not load the structure for {point.material_id}.</p>
              <button
                onclick={() => {
                  if (structure_module_failed) location.reload()
                  else void show_structure(point.row_idx)
                }}>
                {structure_module_failed ? `Reload page` : `Retry structure`}
              </button>
              <details>
                <summary>Asset details</summary>
                {structure_error}
              </details>
            {/if}
          </div>
        {/if}
      </div>
    {/if}
  {/if}
</section>

<style>
  .energy-parity-plot {
    position: relative;
  }
  .popup-anchor {
    height: 0;
    position: absolute;
    width: 0;
    z-index: 3;
  }
  .structure-status {
    background: var(--surface-bg);
    border: 1px solid var(--border);
    border-radius: 4px;
    box-shadow: 0 16px 24px var(--shadow);
    width: 220px;
    overflow-wrap: anywhere;
    padding: 0.75em 1em;
    position: absolute;
    top: 50%;
    transform: translateY(-50%);
  }
  .structure-status.left {
    right: calc(100% + var(--popup-gap));
  }
  .structure-status.right {
    left: calc(100% + var(--popup-gap));
  }
  :global(.energy-parity-plot .structure-popup:not(:hover) .control-buttons) {
    opacity: 0 !important;
    pointer-events: none !important;
  }
  :global(.energy-parity-plot .structure-popup:hover .control-buttons) {
    opacity: 1;
    pointer-events: auto;
  }
</style>
