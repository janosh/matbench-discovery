<script lang="ts">
  import ModelCard from '#lib/model/ModelCard.svelte'
  import type { Label } from '#lib/types.ts'
  import { Icon, LazyMount, Popover } from 'svelte-widgets'
  import { InfoOutline } from 'svelte-widgets/icons'
  import { ALL_METRICS, MD_METRICS, METADATA_COLS } from '#lib/labels.ts'
  import { get_nested_number, label_data_path, sort_models } from '#lib/metrics.ts'
  import { MODELS } from '#lib/models.svelte.ts'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import type { TableSort } from 'svelte-widgets/table'
  import { sort_from_param, sort_url_entry } from 'svelte-widgets/table'
  import { clamp_integer } from 'svelte-widgets/utils'
  import { ColorBar } from 'matterviz/plot'
  import { is_finite_number } from 'matterviz/utils'
  import { make_cell_color_scale } from 'matterviz/table'
  import { flip } from 'svelte/animate'
  import { fade } from 'svelte/transition'
  import github_activity_data from './mlip-github-activity.json'

  let sort_by: Label = $state(ALL_METRICS.CPS)
  let order: `asc` | `desc` = $state(`desc`)
  const min_models = 2
  const clamp_model_count = (count: number) =>
    clamp_integer(count, min_models, MODELS.length)
  let show_n_best = $state<number | null>(MODELS.length)
  const model_limit = $derived(clamp_model_count(show_n_best ?? min_models))
  // label_data_path honors `property` (e.g. CDS is stored as metrics.diatomics.combined_score)
  let sort_by_path = $derived(label_data_path(sort_by))

  // One headline metric per task plus the overall CPS keeps the sort list balanced.
  const metrics = [
    ALL_METRICS.CPS,
    ALL_METRICS.F1,
    ALL_METRICS.RMSD,
    ALL_METRICS.κ_SRME,
    MD_METRICS.md_combined_score,
    ALL_METRICS.diatomics_combined_score,
  ]
  const sort_options = [{ ...METADATA_COLS.model_name, label: `Model Name` }, ...metrics]

  const sort_options_by_key = new Map(sort_options.map((option) => [option.key, option]))
  const default_sort: TableSort[] = [{ column: ALL_METRICS.CPS.key, dir: `desc` }]
  const read_url_params = (params: URLSearchParams) => {
    // cards sort by one key: the first of a multi-key `?sort`, the default for an empty one
    const [{ column, dir }] = [
      ...sort_from_param(
        params,
        `sort`,
        default_sort,
        new Set(sort_options_by_key.keys()),
      ),
      ...default_sort,
    ]
    sort_by = sort_options_by_key.get(column) ?? ALL_METRICS.CPS
    order = dir
    // Missing, non-numeric, or below-minimum limits reset to all models.
    const n_best = Number(params.get(`n_best`) ?? ``)
    show_n_best = n_best >= min_models ? clamp_model_count(n_best) : MODELS.length
  }
  bind_url_params(read_url_params, () => [
    sort_url_entry(`sort`, [{ column: sort_by.key, dir: order }], default_sort),
    [`n_best`, `${model_limit}`, `${MODELS.length}`],
  ])

  let lower_is_better = $derived(sort_by.better === `lower`)

  // superseded/aborted models follow every active one so they don't read as current
  let models = $derived(
    sort_models(MODELS, sort_by_path, order).toSorted(
      (left, right) =>
        Number(left.lifecycle !== `active`) - Number(right.lifecycle !== `active`),
    ),
  )

  // range of the sort metric across models (NaN when it has no direction, e.g. names)
  let [min_val, max_val] = $derived.by(() => {
    if (!sort_by.better) return [NaN, NaN]
    const vals = models
      .map((model) => get_nested_number(model, sort_by_path))
      .filter(is_finite_number)
    return vals.length ? [Math.min(...vals), Math.max(...vals)] : [0, 1]
  })
  // RdBu from red (worst) to blue (best); names and missing values stay uncolored
  let card_color = $derived(
    make_cell_color_scale(
      { min: min_val, max: max_val, min_positive: null },
      sort_by.better ?? undefined,
      sort_by.better ? `interpolateRdBu` : null,
    ),
  )
</script>

<h1 id="models">Models</h1>
<p style="text-align: center"><a href="#github-activity">GitHub activity ↓</a></p>

<!-- minmax(0, 1fr) prevents the full-bleed 100vw list from inflating its grid
track, which would miscenter it and overflow at wider browser zoom levels. -->
<div style="display: grid; grid-template-columns: minmax(0, 1fr)">
  <span>
    Sort
    <input
      type="number"
      min={min_models}
      max={models.length}
      bind:value={show_n_best}
      aria-label="Number of best models to show"
    />
    best models
    <span>
      {#each [`asc`, `desc`] as value (value)}
        <label>
          <input type="radio" name="order" {value} bind:group={order} />
          {value}
        </label>
      {/each}
    </span> by:
  </span>

  <ul>
    {#each sort_options as prop (prop.key)}
      {@const { key, label, description } = prop}
      <li class:active={prop.key == sort_by.key}>
        {#snippet sort_button(trigger_props: Record<string, unknown> = {})}
          <button
            {...trigger_props}
            id={prop.key}
            onclick={() => {
              sort_by = prop
              // ascending for model name (alphabetical) and lower=better metrics
              order = key === `Model` || prop.better === `lower` ? `asc` : `desc`
            }}
            style="position: relative"
          >
            {@html label}
            {#if description}
              <!-- page-bg disc hides the button corner behind the glyph's cutouts. It stops
              inside the glyph's outer edge (radius 10 of 12 viewBox units), so no ring shows -->
              <span
                aria-hidden="true"
                style="width: 10.4pt; height: 10.4pt; position: absolute; top: -5.2pt; right: -5.2pt; background: radial-gradient(circle closest-side, var(--page-bg) 80%, transparent 81%)"
              >
                <Icon icon={InfoOutline} />
              </span>
            {/if}
          </button>
        {/snippet}
        {#if description}
          <Popover
            trigger_mode="hover"
            trap_focus={false}
            aria-label="Metric description"
            trigger={sort_button}
          >
            {@html description}
          </Popover>
        {:else}
          {@render sort_button()}
        {/if}
      </li>
    {/each}
  </ul>

  <div
    class="legend"
    style:opacity={sort_by.key === METADATA_COLS.model_name.key ? 0 : 1}
  >
    <span>
      {lower_is_better ? `best` : `worst`}
    </span>
    <ColorBar
      title="Card titles colored by {sort_by.label}"
      title_style="font-size: 1.5em;"
      color_scale={{
        scheme: `interpolateRdBu`,
        value_range: [min_val, max_val],
        palette_range: lower_is_better ? [1, 0] : [0, 1],
      }}
      style="min-width: 0; flex: 1"
      bar_style="height: 14pt;"
    />
    <span>
      {lower_is_better ? `worst` : `best`}
    </span>
  </div>

  <ol class="models full-bleed">
    {#each models.slice(0, model_limit) as model (model.model_key)}
      {@const { bg, text } = card_color(get_nested_number(model, sort_by_path))}
      <li
        animate:flip={{ duration: 400 }}
        in:fade={{ delay: 100 }}
        out:fade={{ delay: 100 }}
      >
        <ModelCard
          {model}
          {metrics}
          sort_by={sort_by.key}
          title_style={bg ? `background-color: ${bg}; color: ${text};` : ``}
        />
      </li>
    {/each}
  </ol>
</div>

<section aria-labelledby="github-activity" style="margin-block-start: 2.5em">
  <h2 id="github-activity" style="text-align: center">GitHub Activity</h2>
  <p style="text-align: center">
    Activity across model repositories. Larger dots mean more contributors; color shows
    commits in the preceding year at the last data update.
  </p>
  <LazyMount
    label="GitHub activity plot"
    height="600px"
    load={() => import(`#lib/plot/GitHubActivityScatter.svelte`)}
    props={{ github_data: github_activity_data }}
  />
</section>

<style>
  .legend {
    display: flex;
    gap: 8pt;
    place-content: center;
    margin: 2em auto;
    font-weight: lighter;
    align-items: end;
    transition: opacity 0.4s;
    width: min(100%, 32em);
    span {
      transform: translateY(4px);
    }
  }
  :is(ul, ol) {
    padding: 0;
    list-style: none;
  }
  ul {
    display: flex;
    flex-wrap: balance;
    gap: 9pt;
    margin: 2.5ex auto 3ex;
    place-content: center;
    > li button {
      transition: 0.2s;
      padding: 0.15em 0.45em;
    }
    /* plain --btn-bg was invisible here since it's already every button's default
    background; blue tint + inset ring (theme link color) marks the active sort */
    > li.active button {
      background-color: color-mix(in srgb, var(--link-color) 25%, transparent);
      box-shadow: inset 0 0 0 1px var(--link-color);
    }
  }
  ol {
    display: grid;
    gap: 1em;
    grid-template-columns: repeat(auto-fit, minmax(min(100%, 420px), 1fr));
  }
  ol > li {
    background-color: light-dark(#eee, rgba(255, 255, 255, 0.05));
    border: 1px solid light-dark(rgba(0, 0, 0, 0.12), rgba(255, 255, 255, 0.1));
    padding: 6pt 10pt 14pt;
    border-radius: 3pt;
    display: grid;
    grid-template-rows: subgrid;
    grid-row: span 4;
    position: relative;
    gap: 1em;
    min-width: 0;
  }
  span {
    display: flex;
    gap: 5pt;
    place-items: center;
    place-content: center;
    flex-wrap: wrap;
  }
  input[type='number'] {
    text-align: center;
    padding: 2pt;
  }
  input[type='number']::-webkit-inner-spin-button {
    display: none;
  }
</style>
