<script lang="ts">
  import data from '#figs/relaxation-examples.json.gz'
  import { MODELS } from '#lib/models.svelte.ts'
  import { spacegroup_text } from '#lib/labels.ts'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { compact_formula, FormulaText } from 'matterviz/composition'
  import { spacegroup_symbol_html } from 'matterviz/symmetry'
  import { format_num } from 'svelte-widgets/format'

  const keys = Object.keys(data.models)
  const models = MODELS.filter(
    (model) => model.model_key in data.models || model.metrics?.geo_opt?.index_file?.url,
  ).toSorted((left, right) => left.model_name.localeCompare(right.model_name))
  // The vote columns follow the payload order, not the alphabetized selector.
  const active = keys.map((key) => {
    const entry = models.find((model) => model.model_key === key)
    if (!entry) throw new Error(`Missing geometry for ${key}`)
    return entry
  })
  const votes = (groups: number[]) =>
    [...Map.groupBy(active, (_, idx) => groups[idx])].toSorted(
      ([, left], [, right]) => right.length - left.length,
    )
  function is_wbm_id(id: string) {
    if (!/^wbm-\d-[1-9]\d*$/u.test(id)) return false
    const [, batch, num] = id.split(`-`).map(Number)
    return data.id_ranges.some(
      ([group, first, last]) => group === batch && first <= num && num <= last,
    )
  }
  let material_id = $state(``)
  let model_key = $state(``)
  let symprec = $state<`1e-2` | `1e-5`>(`1e-2`)
  let consensus = $state(true)
  let search = $state(``)
  let query = $derived(search.trim().toLowerCase().replaceAll(` `, ``))
  let precision = $derived(symprec === `1e-5` ? 1 : 0)
  let filters = $derived(`cases=${consensus ? `consensus` : `split`}&symprec=${symprec}`)
  let example = $derived(data.examples.find((row) => row.material_id === material_id))
  let ballot = $derived(example ? votes(example.groups[precision]) : [])
  let model_idx = $derived(keys.indexOf(model_key))
  let scored_groups = $derived(
    example && model_idx >= 0
      ? [
          example.initial[precision],
          example.dft[precision],
          example.groups[precision][model_idx],
        ]
      : undefined,
  )
  let model = $derived(models.find((entry) => entry.model_key === model_key))
  let rows = $derived(
    data.examples
      .filter((row) => row.consensus === consensus)
      .map((row) => ({ ...row, counts: votes(row.groups[precision]) }))
      .toSorted(
        (left, right) =>
          (consensus ? -1 : 1) * (left.counts[0][1].length - right.counts[0][1].length),
      ),
  )
  let matches = $derived(
    rows.filter(
      (row) =>
        row.material_id.includes(query) ||
        compact_formula(row.formula).toLowerCase().includes(query),
    ),
  )

  bind_url_params(
    (params) => {
      material_id = params.get(`id`) ?? ``
      symprec = params.get(`symprec`) === `1e-5` ? `1e-5` : `1e-2`
      consensus = params.get(`cases`) !== `split`
      model_key = params.get(`model`) || (ballot[0]?.[1][0] ?? active[0]).model_key
    },
    () => [
      [`id`, material_id, ``],
      [`model`, material_id ? model_key : ``, ``],
      [`symprec`, symprec, `1e-2`],
      [`cases`, consensus ? `consensus` : `split`, `consensus`],
    ],
  )
</script>

<svelte:head>
  <title>{material_id || `Model disagreements`} · Matbench Discovery</title>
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

{#if material_id}
  <a href="/materials/geo-opt?{filters}"> ← Model disagreements </a>
  <h1>
    {material_id}
    {#if example}<FormulaText text={compact_formula(example.formula)} />{/if}
  </h1>
  <div class="controls">
    <label>
      Model
      <select bind:value={model_key}>
        {#each models as entry (entry.model_key)}
          {@const idx = keys.indexOf(entry.model_key)}
          <option value={entry.model_key}>
            {entry.model_name}{idx < 0
              ? ` · ${entry.lifecycle}`
              : example
                ? ` · ${spacegroup_text(example.groups[precision][idx])}`
                : ``}
          </option>
        {/each}
      </select>
    </label>
    {@render tolerance()}
  </div>
  {#if example}
    <div class="controls">
      DFT {@render group(example.dft[precision])}
      {#each ballot as [number, members] (number)}
        <button
          title={members.map((entry) => entry.model_name).join(`, `)}
          aria-pressed={members.some((entry) => entry === model)}
          onclick={() => (model_key = members[0].model_key)}
        >
          {@render group(number)} · {members.length}
          {members.length === 1 ? `model` : `models`}
        </button>
      {/each}
    </div>
  {/if}
  {#if !model || !is_wbm_id(material_id)}
    <p role="alert">Unknown material or model. Choose another comparison.</p>
  {:else if !model.metrics?.geo_opt?.index_file?.url}
    <p>Relaxed structures for {model.model_name} have not been published yet.</p>
  {:else}
    {#await import(`./RelaxationComparison.svelte`) then { default: Comparison }}
      <Comparison {model} {material_id} symprec={Number(symprec)} {scored_groups} />
    {:catch error}
      <p role="alert">{String(error)}</p>
    {/await}
  {/if}
{:else}
  <a href="/benchmarks/geo-opt">← Geometry optimization</a>
  <h1>Model disagreements</h1>
  <p>
    Compare the relaxed structures of {keys.length} active models with DFT. These examples come
    from
    {format_num(data.covered, `,`)} WBM materials with results from every model at both tolerances.
  </p>
  <div class="controls">
    <button aria-pressed={consensus} onclick={() => (consensus = true)}>
      Consensus vs DFT
    </button>
    <button aria-pressed={!consensus} onclick={() => (consensus = false)}>
      Split votes
    </button>
    {@render tolerance()}
  </div>
  <p>
    {consensus
      ? `At each tolerance, at least 90% of models agree on a space group different from DFT. The majority group can change with tolerance.`
      : `The list combines the 50 most divided votes at each tolerance, ranked by the votes for the most common group. Ties follow WBM order.`}
  </p>
  <div class="controls">
    <input
      type="search"
      placeholder="Formula or WBM ID"
      aria-label="Filter materials"
      bind:value={search}
    />
    <span aria-live="polite">{matches.length} of {rows.length} materials</span>
    {#if is_wbm_id(query)}
      <a href="?id={query}&{filters}">Compare {query} →</a>
    {/if}
  </div>
  <div style="overflow: auto; max-height: 65vh">
    <table>
      <thead>
        <tr>
          <th>Material</th><th>DFT</th><th>Top vote</th><th>Votes</th><th>Groups</th>
        </tr>
      </thead>
      <tbody>
        {#each matches as row (row.material_id)}
          {@const [number, { length: count }] = row.counts[0]}
          <tr>
            <td>
              <a href="?id={row.material_id}&{filters}">
                {row.material_id}
              </a>
              <span><FormulaText text={compact_formula(row.formula)} /></span>
            </td>
            <td>{@render group(row.dft[precision])}</td>
            <td>
              {@render group(number)}{row.counts[1]?.[1].length === count ? ` (tie)` : ``}
            </td>
            <td>
              <meter value={count} max={keys.length} aria-label="Model agreement"></meter>
              {count}/{keys.length}
            </td>
            <td>{row.counts.length}</td>
          </tr>
        {/each}
      </tbody>
    </table>
  </div>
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
    padding: 0.35em 0.65em;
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
    font-variant-numeric: tabular-nums;
    text-align: left;
    white-space: nowrap;
  }
  th {
    position: sticky;
    top: 0;
    background: var(--page-bg);
  }
  td,
  th {
    padding: 0.55em;
    border-bottom: 1px solid var(--border);
  }
  tbody tr:hover {
    background: var(--table-odd);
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
