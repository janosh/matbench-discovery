<script lang="ts">
  import {
    covered,
    count_votes,
    load_symmetry_parity,
    material_filter,
    model_keys,
    votes_part,
    type SymmetryParity,
  } from '#lib/parity/symmetry-parity.ts'
  import { MODELS } from '#lib/models.svelte.ts'
  import { spacegroup_text } from '#lib/labels.ts'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { FormulaText } from 'matterviz/composition'
  import { spacegroup_symbol_html } from 'matterviz/symmetry'
  import { untrack } from 'svelte'
  import { Spinner } from 'svelte-widgets'
  import { format_num } from 'svelte-widgets/format'
  import { to_error } from 'svelte-widgets/utils'

  const models = MODELS.filter(
    (model) =>
      model_keys.includes(model.model_key) || model.metrics?.geo_opt?.index_file?.url,
  ).toSorted((left, right) => left.model_name.localeCompare(right.model_name))
  // The vote columns follow the asset's order, not the alphabetized selector.
  const active = model_keys.map((key) => {
    const entry = models.find((model) => model.model_key === key)
    if (!entry) throw new Error(`Missing geometry for ${key}`)
    return entry
  })
  const page_size = 50
  const views = {
    consensus: [
      `Consensus vs DFT`,
      `At both tolerances, at least 90% of models agree on a space group different from DFT.`,
    ],
    split: [`Split votes`, `Every covered material, the most divided votes first.`],
    outliers: [
      `Model outliers`,
      `At least 90% of models find DFT’s space group, but the selected model does not.`,
    ],
  } as const
  type View = keyof typeof views
  const is_view = (value: string | null): value is View =>
    Object.hasOwn(views, value ?? ``)
  const columns = [`material`, `dft`, `top`, `votes`, `n_groups`] as const

  let material_id = $state(``)
  let model_key = $state(``)
  let symprec = $state<`1e-2` | `1e-5`>(`1e-2`)
  let view = $state<View>(`consensus`)
  let search = $state(``)
  let precision = $derived(symprec === `1e-5` ? 1 : 0)
  let filters = $derived(`cases=${view}&symprec=${symprec}`)
  // Each view starts on its ranking. A header click sorts by that column instead.
  type Sort = `${(typeof columns)[number]}-${`asc` | `desc`}`
  const ranking = (of_view: View): Sort =>
    of_view === `split` ? `votes-asc` : `votes-desc`
  let sort = $state<Sort>(ranking(`consensus`))
  let sort_key = $derived(columns.find((key) => sort.startsWith(`${key}-`)) ?? `votes`)
  let sort_descends = $derived(sort.endsWith(`-desc`))
  // A page number belongs to one listing. Any other listing starts on its first page.
  let listing = $derived([view, search, sort, symprec, model_key].join(` `))
  let place = $state({ page_num: 1, listing: `` })
  let page_num = $derived(place.listing === listing ? place.page_num : 1)
  const turn_to = (num: number) => (place = { page_num: num, listing })

  // Links into the table and to one material both need the votes, but the structures
  // of a linked model show without waiting for them.
  let part = $derived(
    material_id ? votes_part(material_id) : view === `consensus` ? view : `all`,
  )
  let table = $state.raw<SymmetryParity>()
  let table_error = $state(``)
  let loaded_part = ``
  const no_votes = { id_ranges: [], formulas: [], groups: [] }
  async function load_table() {
    const wanted = part
    if ([`all`, wanted].includes(loaded_part)) return // `all` has every material
    if (material_id && untrack(() => table?.ids.includes(material_id))) return
    ;[table, table_error, loaded_part] = [undefined, ``, ``]
    try {
      const loaded = await load_symmetry_parity(wanted)
      if (wanted === part) [table, loaded_part] = [loaded, wanted]
    } catch (error) {
      if (wanted !== part) return
      const { message } = to_error(error)
      // no file has an ID like this: an empty table makes the material unknown
      if (material_id && message.endsWith(`HTTP 404`)) table = count_votes(no_votes)
      else table_error = message
    }
  }

  // Models by the group they found for a material, most common first, the smaller
  // number on a tie (as in the table's top vote). 0 marks a model without a result.
  const ballot = (votes: SymmetryParity, row: number, prec: number) =>
    [...Map.groupBy(active, (_, idx) => votes.model_group(row, prec, idx))]
      .filter(([number]) => number)
      .toSorted(([low, left], [high, right]) => right.length - left.length || low - high)

  let outlier = $derived(
    active.find((model) => model.model_key === model_key) ?? active[0],
  )
  // Rows of the current view in display order. Ties follow WBM order.
  let rows = $derived.by(() => {
    if (!table) return new Uint32Array()
    const { dft, counts, model_group, agreed } = table
    const outlier_idx = active.indexOf(outlier)
    const listed = Uint32Array.from(table.ids.keys()).filter((row) => {
      if (view === `split`) return counts[0].top[row] > 0
      if (view === `consensus`) return agreed(row, 0, false) && agreed(row, 1, false)
      const found = model_group(row, precision, outlier_idx)
      return agreed(row, precision, true) && found !== dft(row, precision)
    })
    if (sort_key === `material`) return sort_descends ? listed.toReversed() : listed
    const value = (row: number) => {
      if (sort_key === `dft`) return dft(row, precision)
      if (sort_key === `top` && view === `outliers`)
        return model_group(row, precision, outlier_idx)
      return counts[precision][sort_key][row]
    }
    const sign = sort_descends ? -1 : 1
    return listed.toSorted((left, right) => sign * (value(left) - value(right)))
  })
  let matches = $derived.by(() => {
    if (!table || !search.trim()) return rows
    const { ids, formulas } = table
    const matching = material_filter(search)
    return rows.filter((row) => matching(ids[row], formulas[row]))
  })
  let n_pages = $derived(Math.max(1, Math.ceil(matches.length / page_size)))
  let shown_page = $derived(Math.min(page_num, n_pages))

  bind_url_params(
    (params) => {
      material_id = params.get(`id`) ?? ``
      model_key = params.get(`model`) ?? ``
      symprec = params.get(`symprec`) === `1e-5` ? `1e-5` : `1e-2`
      const cases = params.get(`cases`)
      view = is_view(cases) ? cases : `consensus`
      search = params.get(`q`) ?? ``
      const wanted = params.get(`sort`)
      sort =
        columns
          .flatMap((key): Sort[] => [`${key}-asc`, `${key}-desc`])
          .find((option) => option === wanted) ?? ranking(view)
      const page = Number(params.get(`page`))
      turn_to(Number.isInteger(page) && page > 0 ? page : 1)
    },
    () => [
      [`id`, material_id, ``],
      [`model`, material_id || view === `outliers` ? model_key : ``, ``],
      [`symprec`, symprec, `1e-2`],
      [`cases`, view, `consensus`],
      // The table's place, which Back restores. Links to a material carry none.
      [`q`, search, ``],
      [`sort`, sort, ranking(view)],
      [`page`, `${page_num}`, `1`],
    ],
  )
  $effect(() => void load_table()) // after the URL has set the view or material
</script>

<svelte:head>
  <title>{material_id || `Model disagreements`} • Matbench Discovery</title>
</svelte:head>

{#snippet group(number: number)}
  <span style="white-space: nowrap">
    {@html spacegroup_symbol_html(number)} <small>#{number}</small>
  </span>
{/snippet}

{#snippet tolerance()}
  <label>
    Symmetry tolerance
    <select bind:value={symprec}>
      <option value="1e-2">10⁻² Å</option>
      <option value="1e-5">10⁻⁵ Å</option>
    </select>
  </label>
{/snippet}

{#snippet votes_pending()}
  {#if table_error}
    <p role="alert">
      No votes: {table_error} <button onclick={load_table}>Retry</button>
    </p>
  {:else}
    <Spinner text="Loading votes…" />
  {/if}
{/snippet}

{#if material_id}
  {const row = $derived(table?.ids.indexOf(material_id) ?? -1)}
  {const ballots = $derived(
    table && row >= 0 ? [ballot(table, row, 0), ballot(table, row, 1)] : [],
  )}
  <!-- Without a model in the URL, the first of the largest group at the looser
  tolerance, whichever one is shown: the tolerance menu must not swap the model. -->
  {const model = $derived(
    model_key
      ? models.find((entry) => entry.model_key === model_key)
      : (ballots[0]?.[0]?.[1][0] ?? (table || table_error ? active[0] : undefined)),
  )}
  <a
    href="/materials/geo-opt?{filters}{view === `outliers` ? `&model=${model_key}` : ``}">
    ← Model disagreements
  </a>
  <h1>
    {material_id}
    {#if table && row >= 0}<FormulaText text={table.formulas[row]} />{/if}
  </h1>
  <div class="controls">
    <label>
      Model
      <select bind:value={() => model?.model_key ?? ``, (key) => (model_key = key)}>
        {#each models as entry (entry.model_key)}
          {const model_idx = $derived(active.indexOf(entry))}
          {const number = $derived(
            table && row >= 0 && model_idx >= 0
              ? table.model_group(row, precision, model_idx)
              : 0,
          )}
          <option value={entry.model_key}>
            {entry.model_name}{model_idx < 0
              ? ` · ${entry.lifecycle}`
              : number
                ? ` · ${spacegroup_text(number)}`
                : ``}
          </option>
        {/each}
      </select>
    </label>
    {@render tolerance()}
  </div>
  {#if !table}
    {@render votes_pending()}
  {:else if row >= 0}
    <div class="controls">
      DFT {@render group(table.dft(row, precision))}
      {#each ballots[precision] as [number, members] (number)}
        <button
          title={members.map((entry) => entry.model_name).join(`, `)}
          aria-pressed={members.some((entry) => entry === model)}
          onclick={() => (model_key = members[0].model_key)}>
          {@render group(number)} · {members.length}
          {members.length === 1 ? `model` : `models`}
        </button>
      {/each}
    </div>
  {/if}
  {#if (table && row < 0) || (model_key && !model)}
    <p role="alert">Unknown material or model. Choose another comparison.</p>
  {:else if model && !model.metrics?.geo_opt?.index_file?.url}
    <p>Relaxed structures for {model.model_name} have not been published yet.</p>
  {:else if model}
    {#await import(`./RelaxationComparison.svelte`) then { default: Comparison }}
      <Comparison
        {model}
        {material_id}
        symprec={Number(symprec)}
        scored_groups={
          table
            ? [
                table.initial(row, precision),
                table.dft(row, precision),
                active.includes(model)
                  ? table.model_group(row, precision, active.indexOf(model))
                  : 0,
              ]
            : table_error
              ? []
              : undefined
        } />
    {:catch error}
      <p role="alert">{String(error)}</p>
    {/await}
  {/if}
{:else}
  <a href="/benchmarks/geo-opt">← Geometry optimization</a>
  <h1>Model disagreements</h1>
  <p>
    Compare the relaxed structures of {active.length} active models with DFT, for any of
    the {format_num(covered, `,`)} WBM materials with results from every model at both
    tolerances.
  </p>
  <div class="controls">
    {#each Object.entries(views) as [key, [label]] (key)}
      <button
        aria-pressed={view === key}
        onclick={() => {
          if (!is_view(key) || key === view) return
          view = key
          sort = ranking(key)
        }}>
        {label}
      </button>
    {/each}
    {#if view === `outliers`}
      <label>
        Model
        <select bind:value={() => outlier.model_key, (key) => (model_key = key)}>
          {#each
            models.filter((model) => active.includes(model)) as entry (entry.model_key)
          }
            <option value={entry.model_key}>{entry.model_name}</option>
          {/each}
        </select>
      </label>
    {/if}
    {@render tolerance()}
  </div>
  <p>{views[view][1]}</p>
  {#if !table}
    <!-- as tall as the loaded search, pages and table, so the footer stays put -->
    <div style="min-height: calc(65vh + 5.5em)">{@render votes_pending()}</div>
  {:else}
    {const { ids, formulas, dft, model_group } = $derived(table)}
    {const { top, votes, tied, n_groups } = $derived(table.counts[precision])}
    {const typed_id = $derived(search.trim().toLowerCase())}
    <div class="controls">
      <input
        type="search"
        size="30"
        placeholder="ID, Ni3Al or Li-Fe-O"
        aria-label="Filter materials"
        bind:value={search} />
      {#if /^wbm-[1-5]-\d+$/u.test(typed_id)}
        <a href="?id={typed_id}&{filters}">Compare {typed_id} →</a>
      {/if}
    </div>
    <div class="controls">
      <span aria-live="polite">
        {format_num(matches.length, `,`)} of {format_num(rows.length, `,`)} materials
      </span>
      {#if n_pages > 1}
        <button disabled={shown_page === 1} onclick={() => turn_to(shown_page - 1)}>
          ‹ Previous
        </button>
        <label>
          Page
          <input
            type="number"
            min="1"
            max={n_pages}
            style="width: 5em"
            value={shown_page}
            onchange={({ currentTarget }) => {
              const num = Math.trunc(currentTarget.valueAsNumber) || 1
              turn_to(Math.min(Math.max(num, 1), n_pages))
              currentTarget.value = `${shown_page}`
            }} />
          of {format_num(n_pages, `,`)}
        </label>
        <button disabled={shown_page === n_pages} onclick={() => turn_to(shown_page + 1)}>
          Next ›
        </button>
      {/if}
    </div>
    {#if matches.length}
      {const labels = $derived([
        `Material`,
        `DFT`,
        view === `outliers` ? outlier.model_name : `Top vote`,
        `Votes`,
        `Groups`,
      ])}
      <table>
        <thead>
          <tr>
            {#each columns as key, idx (key)}
              {const sorted = $derived(sort_key === key)}
              {const order = $derived(sort_descends ? `descending` : `ascending`)}
              <th aria-sort={sorted ? order : undefined}>
                <button
                  onclick={() =>
                    (sort = `${key}-${sorted && !sort_descends ? `desc` : `asc`}`)
                  }>
                  {labels[idx]}
                </button>
              </th>
            {/each}
          </tr>
        </thead>
        <tbody>
          {#each
            matches.subarray(
              (shown_page - 1) * page_size,
              shown_page * page_size,
            ) as row (row)
          }
            <tr>
              <td>
                <a
                  href="?id={ids[row]}{view === `outliers`
                    ? `&model=${outlier.model_key}`
                    : ``}&{filters}">
                  {ids[row]}
                </a>
                <span><FormulaText text={formulas[row]} /></span>
              </td>
              <td>{@render group(dft(row, precision))}</td>
              <td>
                {#if view === `outliers`}
                  {@render group(model_group(row, precision, active.indexOf(outlier)))}
                {:else}
                  {@render group(top[row])} {tied[row] ? `(tie)` : ``}
                {/if}
              </td>
              <td>
                <meter
                  value={votes[row]}
                  max={active.length}
                  aria-label="Model agreement"></meter>
                {votes[row]}/{active.length}
              </td>
              <td>{n_groups[row]}</td>
            </tr>
          {/each}
        </tbody>
      </table>
    {/if}
  {/if}
{/if}

<style>
  .controls {
    display: flex;
    flex-wrap: wrap;
    justify-content: center;
    align-items: center;
    margin: 1em auto;
    gap: 0.6em;
  }
  button,
  input {
    font: inherit;
    line-height: 1.2; /* the body's 1.5 overflows this height, pushing text off center */
    box-sizing: border-box;
    height: var(--sms-min-height); /* as tall as the selects beside them */
    padding: 0 0.6em;
    border: 1px solid var(--border);
    border-radius: 0.4em;
  }
  button[aria-pressed='true'] {
    color: var(--link-color);
    border-color: currentColor;
    background: var(--btn-group-btn-active-bg);
  }
  table {
    width: 100%;
    max-height: 65vh;
    font-variant-numeric: tabular-nums;
    text-align: left;
    white-space: nowrap;
  }
  th {
    position: sticky;
    top: 0;
    z-index: 1; /* above the meters scrolling under it */
    background: var(--page-bg);
  }
  th button {
    all: unset;
    cursor: pointer;
  }
  th button:focus-visible {
    outline: revert;
  }
  th[aria-sort='ascending'] button::after {
    content: ' ▲';
  }
  th[aria-sort='descending'] button::after {
    content: ' ▼';
  }
  td,
  th {
    padding: 0.55em;
  }
  meter {
    width: 4em;
    vertical-align: middle;
  }
  td:first-child span {
    margin-left: 1em;
  }
  @media (max-width: 720px) {
    table {
      font-size: 0.85em;
    }
    td,
    th {
      padding: 0.4em;
    }
    td:first-child span,
    td small {
      display: block;
      margin: 0;
    }
    meter,
    th:last-child,
    td:last-child {
      display: none;
    }
  }
</style>
