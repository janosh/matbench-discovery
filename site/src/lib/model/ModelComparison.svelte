<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import { page } from '$app/state'
  import { ALL_METRICS, HYPERPARAMS, scatter_options } from '#lib/labels.ts'
  import { is_finite_number } from 'matterviz/utils'
  import {
    COMPARE_GROUPS,
    COST_ROWS,
    compare_cells,
    comparison,
  } from '#lib/model-comparison.svelte.ts'
  import { ACTIVE_MODELS, MODELS } from '#lib/models.svelte.ts'
  import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
  import { rank_color, RANKED_METRICS } from '#lib/rankings.ts'
  import type { ModelData } from '#lib/types.ts'
  import { tick, untrack } from 'svelte'
  import { Dialog, Icon, MultiSelect, Popover } from 'svelte-widgets'
  import { tooltip } from 'svelte-widgets/attachments'
  import { Close } from 'svelte-widgets/icons'

  let models = $derived(comparison.models)
  let n_models = $derived(models.length)
  // hide rows no compared model has a value for (all cells `–`), then groups left empty
  let groups = $derived(
    COMPARE_GROUPS.map((group) => ({
      ...group,
      rows: group.rows
        .map((row) => ({ row, cells: compare_cells(row, models) }))
        .filter(({ cells }) => cells.some((cell) => cell.text !== `–`)),
    })).filter((group) => group.rows.length > 0),
  )

  // MultiSelect matches options by value, so chips may be rebuilt from the selection.
  // Unscored models get -Infinity so they sort last (and still fail is_finite_number)
  const option_for = ({ model_key, model_name, lifecycle, CPS, dates }: ModelData) => ({
    value: model_key,
    label: `${model_name}${lifecycle === `active` ? `` : ` (${lifecycle})`}`,
    cps: is_finite_number(CPS) ? CPS : -Infinity,
    added: dates.benchmark_added ?? ``,
  })
  type ModelOption = ReturnType<typeof option_for>
  // dropdown order: best CPS first or most recently added first. CPS is live-reweighted,
  // so options are derived rather than built once
  let option_sort = $state<`cps` | `added`>(`cps`)
  let model_options = $derived(
    MODELS.map(option_for).toSorted((opt_1, opt_2) =>
      option_sort === `cps`
        ? opt_2.cps - opt_1.cps
        : opt_2.added.localeCompare(opt_1.added),
    ),
  )
  let selected_options = $derived(models.map(option_for))
  // opened with nothing to compare yet (empty or a single model), the picker is the next
  // step, so it takes focus (which also drops its option list open). n_models is untracked
  // so removing models while the dialog is open doesn't yank focus to the picker
  let picker_input = $state<HTMLInputElement | null>(null)
  $effect(() => {
    if (comparison.open && untrack(() => n_models) <= 1) {
      void tick().then(() => picker_input?.focus())
    }
  })

  // --- cost vs accuracy scatter: whole leaderboard dimmed, compared models on top ---
  // cost rows lead the axis menus and carry lower=better so the Pareto frontier can be
  // traced against them; the rest of the usual scatter options follow
  const scatter_axis_options = [
    ...COST_ROWS,
    ...scatter_options.filter((opt) => !COST_ROWS.some((row) => row.key === opt.key)),
  ]
  let x_key = $state(HYPERPARAMS.model_params.key)
  // the y-axis follows the task page the dialog was opened on until the user picks one
  const default_y_key = $derived(
    RANKED_METRICS.find((metric) => metric.rank_href === page.url.pathname)?.key ??
      ALL_METRICS.CPS.key,
  )
  let y_key = $derived(default_y_key)
</script>

<Dialog
  bind:open={comparison.open}
  aria-label="Model comparison"
  style="--dialog-width: min(68rem, calc(100vw - 2rem)); --dialog-section-padding: 0.5rem 1rem 0; --dialog-content-padding: 0 1rem 1rem;">
  {#snippet header({ close })}
    <div class="head">
      <h2 id="compare-models">Compare models</h2>
      <MultiSelect
        options={model_options}
        placeholder="Add models…"
        style="flex: 1 1 20rem; min-width: 0; margin: 0; --sms-max-width: none"
        bind:input={picker_input}
        bind:value={
          () => selected_options,
          (options: ModelOption[]) => comparison.set(options.map((opt) => opt.value))
        }>
        {#snippet children({ option: opt, type })}
          {opt.label}
          {#if type === `option`}
            <small class="option-detail">
              {#if is_finite_number(opt.cps)}{format_num(opt.cps, `.3f`)}{/if}
              {#if option_sort === `added`}· {opt.added}{/if}
            </small>
          {/if}
        {/snippet}
      </MultiSelect>
      <label class="option-sort">
        Sort
        <select bind:value={option_sort}>
          <option value="cps">by CPS</option>
          <option value="added">by newest</option>
        </select>
      </label>
      <button aria-label="Close model comparison" onclick={close}>
        <Icon icon={Close} />
      </button>
    </div>
  {/snippet}

  {#if n_models === 0}
    <p class="empty">
      Pick models above. In any leaderboard table you can also right-click or double-click
      a row to add its model.
    </p>
  {:else}
    <table>
      <thead>
        <tr>
          <th></th>
          {#each models as model (model.model_key)}
            <th>
              <span style:color={model.color} aria-hidden="true">●</span>
              <a href="/models/{model.model_key}">{model.model_name}</a>
            </th>
          {/each}
        </tr>
      </thead>
      {#each groups as group (group.title)}
        <tbody>
          <tr class="group">
            <th colspan={n_models + 1}>
              {#if group.href}
                <a href={group.href}>
                  {group.title}
                </a>
              {:else}
                {group.title}
              {/if}
            </th>
          </tr>
          {#each group.rows as { row, cells } (row.key)}
            <tr>
              <th>
                <Popover
                  trigger_mode="hover"
                  trap_focus={false}
                  aria-label="Metric description"
                  style="white-space: normal; overflow-wrap: anywhere">
                  {#snippet trigger(trigger_props)}
                    <span role="button" tabindex="0" {...trigger_props}>
                      {@html row.label}
                    </span>
                  {/snippet}
                  {@html row.description ?? ``}
                </Popover>
              </th>
              {#each cells as cell, idx (models[idx].model_key)}
                <td class={{ best: cell.best, text: !row.better }}>
                  {#each
                    cell.parts ?? [
                      { text: cell.text, title: cell.title },
                    ] as part, part_idx (part_idx)
                  }
                    <!-- only our own numeric-cell/row titles carry HTML (<br>, <sub>) -->
                    {#if part.href}
                      <a
                        href={part.href}
                        title={part.title}
                        {...
                          part.href.startsWith(`http`)
                            ? { target: `_blank`, rel: `noopener` }
                            : {}
                        }
                        {@attach tooltip()}>
                        {part.text}
                      </a>
                    {:else if part.title}
                      <Popover
                        trigger_mode="hover"
                        trap_focus={false}
                        aria-label="Metric details"
                        style="white-space: normal; overflow-wrap: anywhere">
                        {#snippet trigger(trigger_props)}
                          <span
                            role="button"
                            tabindex="0"
                            class={{ muted: part.muted }}
                            aria-label={part.muted === undefined ? undefined : part.title}
                            {...trigger_props}>
                            {part.text}
                          </span>
                        {/snippet}
                        {#if cell.parts}{part.title}{:else}{@html part.title}{/if}
                      </Popover>
                    {:else}
                      {part.text}
                    {/if}
                  {/each}
                  {#if cell.rank && cell.n}
                    <small
                      style:color={rank_color(cell.rank, cell.n)}
                      title="Global rank {cell.rank} of {cell.n} models with this metric (this model and active models); independent of table filters">
                      #{cell.rank}
                    </small>
                  {/if}
                </td>
              {/each}
            </tr>
          {/each}
        </tbody>
      {/each}
    </table>

    <h3>Cost vs accuracy</h3>
    <p>
      Every leaderboard model dimmed, compared models highlighted; the dashed line traces
      the Pareto frontier. Click a point to add or remove its model.
    </p>
    <DynamicScatter
      url_prefix="compare_plot"
      url_defaults={{ x: HYPERPARAMS.model_params.key, y: default_y_key }}
      models={[...new Set([...ACTIVE_MODELS, ...models])]}
      options={scatter_axis_options}
      show_pareto_frontier
      bleed={false}
      style="height: 420px"
      bind:x_key
      bind:y_key />
  {/if}
</Dialog>

<style>
  .muted {
    opacity: 0.35;
  }
  .head {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 0.5rem 1rem;
  }
  .head h2 {
    margin: 0;
    font-size: 1.2rem;
  }
  /* the icon-only close button sits flat on the page background */
  button {
    background: transparent;
    padding: 3pt;
    vertical-align: middle;
  }
  /* the open list fits its options, centered under the wide field by both insets + auto
     margins (the open animation owns transform) */
  .head :global(ul.options) {
    right: 0;
    margin-inline: auto;
    width: max-content;
    min-width: 16rem;
    max-width: min(100%, 32rem);
  }
  .empty {
    margin: 3rem auto;
    max-width: 30rem;
    text-align: center;
    color: var(--text-secondary);
  }
  /* undo the global block+scroll table reset: the dialog body is the scroll container so
     the sticky header row and metric column stay put while scrolling */
  table {
    display: table;
    overflow: visible;
    width: 100%;
    margin: 0 0 2rem;
    font-size: 0.9em;
  }
  tbody tr {
    background: none; /* no global zebra stripes: sticky cells need an opaque bg */
  }
  th,
  td {
    padding: 3pt 8pt;
    border: 0;
    border-bottom: 1px solid var(--border);
    text-align: left;
    vertical-align: top;
    white-space: nowrap;
    font-variant-numeric: tabular-nums;
  }
  th:first-child {
    position: sticky;
    left: 0;
    background: var(--page-bg);
  }
  thead th {
    position: sticky;
    top: 0;
    z-index: 1;
    background: var(--page-bg);
    font-size: 1.05em;
  }
  thead th:first-child {
    z-index: 2;
  }
  tbody th {
    font-weight: normal;
    color: var(--text-secondary);
  }
  tr.group th {
    padding-top: 1.2em;
    font-weight: 600;
    color: var(--text-color);
  }
  tbody:first-of-type tr.group th {
    padding-top: 0.4em;
  }
  /* selected chips: smaller plain text, the shading moves onto a circular remove button */
  .head :global(ul.selected > li) {
    font-size: 0.85em;
  }
  .head :global(ul.selected > li button.remove) {
    background: light-dark(rgba(100, 120, 140, 0.15), rgba(120, 170, 255, 0.2));
  }
  .option-detail {
    margin-left: 0.5em;
    color: var(--text-secondary);
    font-variant-numeric: tabular-nums;
  }
  .option-sort {
    font-size: 0.85em;
    color: var(--text-secondary);
  }
  td.text {
    white-space: normal;
    min-width: 11rem;
  }
  td.best {
    font-weight: 600;
    background: color-mix(in srgb, var(--link-color) 12%, transparent);
  }
  td small {
    margin-left: 4pt;
    font-size: 0.75em;
  }
  h3 {
    margin: 0 0 0.3em;
  }
  h3 + p {
    margin: 0 0 0.5em;
    font-size: 0.9em;
    color: var(--text-secondary);
  }
</style>
