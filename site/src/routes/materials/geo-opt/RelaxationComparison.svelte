<script lang="ts">
  import { displacement_diff, model_structure, wbm_structure } from '#lib/relaxations.ts'
  import type { ModelData } from '#lib/types.ts'
  import {
    Structure,
    type AnyStructure,
    type StructureHandlerData,
    type StructureSettings,
  } from 'matterviz/structure'
  import { StructureDiff } from 'matterviz/structure-diff'
  import { analyze_structure_symmetry, spacegroup_symbol_html } from 'matterviz/symmetry'
  import { format_num } from 'svelte-widgets/format'
  import { to_error } from 'svelte-widgets/utils'
  import { Spinner } from 'svelte-widgets'

  const {
    material_id,
    model,
    symprec,
    scored_groups,
  }: {
    material_id: string
    model: ModelData
    symprec: number
    // of the three panels, 0 or absent where the benchmark has none. Unset while loading.
    scored_groups?: number[]
  } = $props()
  const export_formats = [`png`, `webp`, `svg`, `poscar`, `cif_symmetrized`, `glb`, `obj`]
  // Models of one material share an orientation. Another material gets a fresh fit.
  // Each viewer keeps one settings proxy and a sync writes only its camera fields: a new
  // settings object per move made every viewer rebuild its scene (~0.5 s per drag).
  let views = $derived.by(() => {
    void material_id
    const fresh = $state(
      [0, 1, 2].map((): StructureSettings => ({ camera_projection: `perspective` })),
    )
    return fresh
  })
  const sync = ({ camera_position, camera_target }: StructureHandlerData) => {
    for (const view of views) Object.assign(view, { camera_position, camera_target })
  }
  let names = $derived([`Initial`, `DFT`, model.model_name])
  const comparisons = {
    'Side by side': null,
    'DFT → model': [1, 2],
    'Initial → model': [0, 2],
    'Initial → DFT': [0, 1],
  } as const
  let view = $state<keyof typeof comparisons>(`Side by side`)
  let pair = $derived(comparisons[view])
  // The references depend on the material alone, so a model switch or a failed
  // prediction keeps their viewers.
  const load_references = () =>
    Promise.all([
      wbm_structure(material_id, `initial`),
      wbm_structure(material_id, `relaxed`),
    ])
  const load_prediction = () => model_structure(material_id, model)
  let references = $derived(load_references())
  let prediction = $derived(load_prediction())
  // Overlaying the two references needs no prediction.
  let loaded = $derived(
    Promise.all([references, pair?.[1] === 1 ? undefined : prediction]),
  )
</script>

{#snippet failed(error: unknown, retry: () => void)}
  <p role="alert">
    {to_error(error).message}
    <button onclick={retry}>Retry</button>
  </p>
{/snippet}

{#snippet panel(structure: AnyStructure, idx: number)}
  <section>
    <strong>{names[idx]}</strong>
    <div>
      {#if scored_groups?.[idx]}
        {@html spacegroup_symbol_html(scored_groups[idx])} #{scored_groups[idx]}
      {:else if scored_groups}
        {#await
          analyze_structure_symmetry(structure, { symprec, algo: `Spglib` }) then group
        }
          {@html spacegroup_symbol_html(group.number)} #{group.number}
        {:catch error}
          <small title={to_error(error).message}>Symmetry unavailable</small>
        {/await}
      {/if}
    </div>
    <Structure
      {structure}
      style="height: 340px; --struct-min-width: 0"
      allow_file_drop={false}
      scene_props={views[idx]}
      on_camera_move={sync}
      on_camera_reset={sync}
      persist_settings={false}
      {export_formats}
      export_filename="{material_id}-{idx === 2 ? model.model_key : names[idx]}" />
  </section>
{/snippet}

<div class="summary">
  <label>
    View
    <select bind:value={view}>
      {#each Object.entries(comparisons) as [label, overlay] (label)}
        <option value={label}>{overlay ? `Overlay ` : ``}{label}</option>
      {/each}
    </select>
  </label>
  {#if !pair}
    {#await loaded then [[, dft], predicted]}
      {#if predicted}
        {const diff = $derived(displacement_diff(dft, predicted))}
        {#if typeof diff === `string`}
          <span role="alert">{diff}</span>
        {:else}
          <span>
            Displacement RMSD <strong>{format_num(diff.rmsd, `.3~g`)} Å</strong>
          </span>
          {#if diff.lattice}
            <span>
              ΔV <strong>{format_num(diff.lattice.percent.volume, `+.3~g`)}%</strong>
            </span>
          {/if}
        {/if}
      {/if}
    {:catch}
      <!-- The panels below report what failed. Without this branch Svelte rethrows. -->
    {/await}
  {/if}
</div>

{#if pair}
  {#await loaded}
    <Spinner text="Loading structures for {material_id}…" />
  {:then [cells, predicted]}
    {const target = $derived(pair[1] === 2 ? predicted : cells[1])}
    {#if target}
      <StructureDiff
        reference={cells[pair[0]]}
        {target}
        structure_props={{
          style: `height: 460px`,
          allow_file_drop: false,
          export_formats,
        }} />
    {:else}
      <p>{model.model_name} has no prediction for {material_id}.</p>
    {/if}
  {:catch error}
    {@render failed(error, () => {
      references = load_references()
      prediction = load_prediction()
    })}
  {/await}
{:else}
  <div class="structures bleed-1400">
    {#await references}
      <Spinner text="Loading structures for {material_id}…" />
    {:then cells}
      {#each cells as cell, idx (idx)}{@render panel(cell, idx)}{/each}
    {:catch error}
      {@render failed(error, () => (references = load_references()))}
    {/await}
    {#await prediction}
      <Spinner text="Loading {model.model_name}…" />
    {:then predicted}
      {#if predicted}
        {@render panel(predicted, 2)}
      {:else}
        <p>{model.model_name} has no prediction for {material_id}.</p>
      {/if}
    {:catch error}
      {@render failed(error, () => (prediction = load_prediction()))}
    {/await}
  </div>
{/if}
<p>
  {#if !pair}
    Rotate any view to orient the others.
    {#if !scored_groups || scored_groups[2]}
      Space groups come from the MoyoPy benchmark analysis.
    {:else}
      Space groups the MoyoPy benchmark analysis lacks are computed in the browser with
      Spglib from the displayed coordinates.
    {/if}
  {/if}
  The displacement RMSD measures the selected pair’s displacement arrows in Å, with mean
  drift removed by default. The
  <a href="/benchmarks/geo-opt#cumulative-distribution-of-rmsd">leaderboard RMSD</a>
  instead uses pymatgen’s structure match, normalized by the cube root of volume per atom,
  and gives no credit without a match.
</p>

<style>
  .summary {
    display: flex;
    flex-wrap: wrap;
    justify-content: center;
    align-items: center;
    gap: 1em;
    margin-block: 1em;
  }
  .structures {
    display: grid;
    grid-auto-rows: minmax(342px, auto); /* a panel's height, held while it loads */
    gap: 1em;
    grid-template-columns: repeat(auto-fit, minmax(min(310px, 100%), 1fr));
    @media (max-width: 960px) {
      grid-template-columns: minmax(0, 1fr);
    }
    section {
      position: relative;
      border: 1px solid var(--border);
      border-radius: 0.6em;
      overflow: hidden;
      > strong,
      > div {
        position: absolute;
        left: 0.7em;
        z-index: 1;
        pointer-events: none;
      }
      > strong {
        top: 0.5em;
      }
      > div {
        top: 1.9em;
        color: var(--text-secondary);
        font-size: 0.9em;
        small {
          pointer-events: auto; /* keeps the symmetry error's tooltip */
        }
      }
    }
  }
</style>
