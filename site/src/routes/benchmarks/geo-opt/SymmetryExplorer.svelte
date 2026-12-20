<script lang="ts">
  import data from '#figs/relaxation-transitions.json.gz'
  import sensitivity from '#figs/symmetry-sensitivity.jsonl'
  import { spacegroup_text } from '#lib/labels.ts'
  import { ScatterPlot } from 'matterviz/plot'
  import { format_num } from 'svelte-widgets/format'

  const { selected }: { selected: ReadonlySet<string> } = $props()
  const labels: Record<string, string> = {
    all: `All DFT changes`,
    stable: `Both reference groups stable across tolerances`,
    sensitive: `Either reference group varies with tolerance`,
    more: `Higher point-group order after DFT`,
    fewer: `Lower point-group order after DFT`,
    equal: `Same point-group order after DFT`,
  }
  const transition_label = (key: string) =>
    labels[key] ?? key.split(`-`).map(Number).map(spacegroup_text).join(` → `)
  const outcomes = [`Recovered`, `Kept initial`, `Third group`]
  const colors = [`#139783`, `#5884df`, `#dc8641`]
  const percent = (fraction: number) => format_num(fraction, `.1%`)
  const keys = Object.keys(data.models)
  const { tolerances } = sensitivity
  const metrics = {
    match: `Overall agreement`,
    recover: `Recovery`,
    preserve: `Preservation`,
    stable: `Agreement on stable references`,
    first: `First agreement`,
  }
  let metric = $state<keyof typeof metrics>(`match`)
  let symprec = $state<`1e-2` | `1e-5`>(`1e-2`)
  let precision = $derived(symprec === `1e-5` ? 1 : 0)
  let subsets = $derived(data.transitions[precision])
  let subset = $derived(subsets[0])
  let rows = $derived(
    sensitivity.models
      .filter((model) => selected.has(model.model_key))
      .map((model) => {
        const idx = keys.indexOf(model.model_key)
        if (idx === -1) throw new Error(`Missing transitions for ${model.model_key}`)
        const results = subset.outcomes.map(({ counts, examples }) => ({
          count: counts[idx],
          id: examples[idx],
          fraction: counts[idx] / subset.total,
        }))
        return { model, results }
      })
      .toSorted((left, right) => right.results[0].count - left.results[0].count),
  )

  let series = $derived(
    rows.map(({ model }) => {
      const { n_stable, changed, recovered, preserved, stable_matches, first_match } =
        model
      const values = tolerances.map((_, idx) => {
        if (metric === `recover`) return recovered[idx] / changed[idx]
        if (metric === `preserve`) return preserved[idx] / (model.n - changed[idx])
        if (metric === `stable`) return stable_matches[idx] / n_stable
        if (metric === `first`) return first_match[idx] / model.n
        return (recovered[idx] + preserved[idx]) / model.n
      })
      const never = 1 - first_match.reduce((sum, count) => sum + count, 0) / model.n
      const size = metric === `stable` ? n_stable : model.n
      const detail = metric === `first` ? ` · ${percent(never)} never agree` : ``
      return {
        x: tolerances,
        y: values,
        label: `${model.label} · n=${format_num(size, `,`)}${detail}${model.overlapping ? ` · ${model.overlapping} overlapping` : ``}`,
        line_style: { color: model.color, curve: `linear` as const },
        point_style: { fill: model.color },
        markers: `line+points` as const,
      }
    }),
  )
</script>

<div class="symmetry-controls">
  <label>
    Tolerance
    <select bind:value={symprec}>
      <option value="1e-2">10⁻² Å</option>
      <option value="1e-5">10⁻⁵ Å</option>
    </select>
  </label>
  <label>
    Initial → DFT
    <select bind:value={subset}>
      {#each subsets as option (option.key)}
        <option value={option}>
          {transition_label(option.key)} · {format_num(option.total, `,`)}
        </option>
      {/each}
    </select>
  </label>
</div>
<p>
  DFT changed the starting space group for <strong>
    {format_num(subsets[0].total, `,`)}
  </strong>
  of {format_num(data.covered, `,`)} materials covered by all {keys.length} models at both tolerances.
  Keeping every starting group would score
  <strong>{percent(1 - subsets[0].total / data.covered)}</strong> overall.
</p>
<p>
  For the {format_num(subset.total, `,`)} selected changes, each model ends in the DFT group,
  the initial group, or a third group. Select a percentage to inspect an example.
</p>
<div style="overflow-x: auto">
  <table aria-label="Space-group changes">
    <thead>
      <tr>
        <th>Model</th><th aria-label="Outcome distribution"></th>
        {#each outcomes as outcome, idx (outcome)}<th>
            <i style:background={colors[idx]}></i>{outcome}
          </th>{/each}
      </tr>
    </thead>
    <tbody>
      {#each rows as { model, results } (model.model_key)}
        <tr>
          <th scope="row">{model.label}</th>
          <td>
            <div class="bar">
              {#each results as { fraction }, idx (idx)}
                <span style="background: {colors[idx]}; width: {100 * fraction}%"></span>
              {/each}
            </div>
          </td>
          {#each results as { count, fraction, id }, idx (idx)}
            <td>
              {#if id}
                <a
                  href={`/materials/geo-opt?id=${id}&model=${model.model_key}&symprec=${symprec}`}
                  aria-label={`${percent(fraction)}, ${format_num(count, `,`)} of ${format_num(subset.total, `,`)}, inspect ${id}`}
                  title={`${format_num(count, `,`)} of ${format_num(subset.total, `,`)} · Inspect ${id}`}
                >
                  {percent(fraction)}
                </a>
              {:else}
                0%
              {/if}
            </td>
          {/each}
        </tr>
      {/each}
    </tbody>
  </table>
</div>
<small>
  The menu includes the {subsets.length - Object.keys(labels).length} most frequent transitions.
  Stable means that each of the initial and DFT groups is unchanged across both tolerances.
</small>

<h3 style="text-align: center">How sensitive is agreement to tolerance?</h3>
<div class="symmetry-controls">
  <label>
    Measure
    <select bind:value={metric}>
      {#each Object.entries(metrics) as [key, label] (key)}
        <option value={key}>{label}</option>
      {/each}
    </select>
  </label>
</div>
<ScatterPlot
  {series}
  x_axis={{ label: `Requested MoyoPy tolerance (Å)`, scale_type: `log` }}
  y_axis={{ label: metrics[metric], format: `.0%`, range: [0, 1] }}
  legend={{ style: `max-height: 34%; overflow: auto; font-size: 0.8em` }}
  style="height: 400px"
/>
<p>
  The same {format_num(sensitivity.identity.parameters.sample_size, `,`)} randomly sampled WBM
  IDs are used for each model, excluding missing predictions and cells with sites within 0.2
  Å of one another. The latter can produce ambiguous site assignments at the largest tolerance.
  {#if metric === `first`}
    Each material counts only at the first tested tolerance where the model and DFT agree.
    The gap to 100% across the {tolerances.length} points is the fraction that never agree.
    Agreement can disappear again.
  {:else if metric === `stable`}
    Both the initial and DFT space groups must each remain constant across all {tolerances.length}
    tolerances.
  {:else}
    MoyoPy analyzes each endpoint independently at every tolerance. Changing the tolerance
    can change the DFT label too.
  {/if}
</p>

<style>
  .symmetry-controls {
    display: flex;
    flex-wrap: wrap;
    justify-content: center;
    gap: 1em;
    label {
      min-width: 0;
      font-size: 0.9em;
    }
    select {
      max-width: 100%;
      padding: 0.35em;
      display: block;
    }
  }
  table {
    width: 100%;
    font-size: 0.9em;
    font-variant-numeric: tabular-nums;
    white-space: nowrap;
    th,
    td {
      text-align: right;
      padding: 0.4em;
    }
    th:first-child {
      text-align: left;
    }
    td:nth-child(2) {
      width: 100%;
      min-width: 7em;
    }
    @media (max-width: 640px) {
      white-space: normal;
      th,
      td {
        padding: 0.4em 0.2em;
        text-align: center;
        &:nth-child(2) {
          display: none;
        }
      }
      th:first-child {
        overflow-wrap: anywhere;
      }
    }
  }
  .bar {
    display: flex;
    height: 0.9em;
    border-radius: 3px;
    overflow: hidden;
  }
  i {
    display: inline-block;
    width: 0.7em;
    height: 0.7em;
    margin-right: 0.4em;
    border-radius: 2px;
  }
</style>
