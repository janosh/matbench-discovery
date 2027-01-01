<script lang="ts">
  import DATASETS from '$pkg/datasets.yml'
  import type { LoadStatus } from '#lib/asset-loader.ts'
  import { has_energy_parity_model, type EnergyKind } from '#lib/parity/energy-parity.ts'
  import { per_element_each_errors as per_elem_each_errors } from '#lib/per-element-errors.ts'
  import EnergyParityPlot from '#lib/plot/EnergyParityPlot.svelte'
  import type { ModelData } from '#lib/types.ts'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { PeriodicTable, TableInset } from 'matterviz/periodic-table'
  import { ColorBar } from 'matterviz/plot'
  import { ButtonGroup, Icon } from 'svelte-widgets'
  import { tooltip } from 'svelte-widgets/attachments'
  import { format_num } from 'svelte-widgets/format'
  import { MissingMetadata } from 'svelte-widgets/icons'

  // tab bar: only the active plot is visible; a tab's plot mounts on
  // first activation and stays mounted (hidden) after, so toggling never reloads
  const energy_parity_options = [
    { value: `e-form`, label: `ML vs DFT Formation Energies` },
    { value: `each`, label: `ML vs DFT Convex Hull Distance` },
  ] as const

  let { model }: { model: ModelData } = $props()
  let energy_tab = $state<EnergyKind>(`e-form`)
  bind_url_params(
    (params) => {
      energy_tab = params.get(`energy_tab`) === `each` ? `each` : `e-form`
    },
    () => [[`energy_tab`, energy_tab, `e-form`]],
  )
  // per-tab load status, reported by each EnergyParityPlot (drives button spinners)
  let energy_parity_statuses = $state<Partial<Record<EnergyKind, LoadStatus>>>({})
  let missing_preds = $derived(model.metrics?.discovery?.full_test_set?.missing_preds)
</script>

<!-- segmented tab bar controls the parity plot; the active button shows a
spinner while its plot's data is still loading -->
<div class="energy-parity-controls">
  {#if has_energy_parity_model(model.model_key)}
    <ButtonGroup
      class="energy-parity-tabs"
      bind:value={energy_tab}
      label="Energy parity diagnostics"
      options={energy_parity_options.map((option) => ({
        ...option,
        loading:
          (energy_tab === option.value &&
            energy_parity_statuses[option.value] !== `ready` &&
            energy_parity_statuses[option.value] !== `error`) ||
          undefined,
      }))} />
  {/if}
  {#if missing_preds !== undefined && DATASETS.WBM.n_structures !== null}
    <span
      class="missing-preds"
      {@attach tooltip({
        content: `Out of ${format_num(DATASETS.WBM.n_structures, `,`)} WBM structures, ${format_num(missing_preds, `,`)} have no discovery prediction. Each counts as unstable and 5 eV/atom off.`,
      })}>
      <Icon icon={MissingMetadata} />
      Missing preds: {format_num(missing_preds, `,.0f`)}
      {#if missing_preds !== 0}
        <small>({format_num(missing_preds / DATASETS.WBM.n_structures, `.3~%`)})</small>
      {/if}
    </span>
  {/if}
</div>
{#if has_energy_parity_model(model.model_key)}
  {#each energy_parity_options as { value: energy_kind } (energy_kind)}
    {#if energy_kind === energy_tab || energy_parity_statuses[energy_kind]}
      <EnergyParityPlot
        hidden={energy_tab !== energy_kind}
        {model}
        {energy_kind}
        onstatus={(status) => (energy_parity_statuses[energy_kind] = status)} />
    {/if}
  {/each}
{/if}

{#if model.model_key in per_elem_each_errors}
  {const heatmap_values = $derived(
    Object.fromEntries(
      Object.entries(per_elem_each_errors[model.model_key]).filter(
        (entry): entry is [string, number] => entry[1] !== null,
      ),
    ),
  )}
  {const color_scale = $derived({
    scheme: `interpolateViridis` as const,
    value_range: [0, Math.max(0, ...Object.values(heatmap_values))] as [number, number],
  })}
  <h3 id="per-element-convex-hull-distance-errors" class="toc-exclude">
    Per-element convex hull distance errors
  </h3>
  <PeriodicTable
    {heatmap_values}
    {color_scale}
    tile_props={{ float_fmt: `.2f` }}
    show_photo={false}
    missing={{ color: `var(--ptable-missing-bg)` }}>
    {#snippet inset({ active_element })}
      <TableInset style="align-content: center">
        <strong style="height: 2em; text-align: center">
          {#if active_element}
            {const elem_error = $derived(heatmap_values[active_element.symbol])}
            {active_element.name}:
            {elem_error === undefined ? `n/a` : format_num(elem_error)}
            <small style="font-weight: lighter">eV/atom</small>
          {/if}
        </strong>
        <ColorBar
          title="Fraction-weighted mean |E<sub>ML,hull</sub> - E<sub>DFT,hull</sub>| (eV/atom)"
          title_side="top"
          {color_scale}
          style="width: 80%; margin: 0 2em" />
      </TableInset>
    {/snippet}
  </PeriodicTable>
{/if}

<style>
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
    cursor: pointer;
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
</style>
