<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import { benchmarks, type BenchmarkTask } from './data.ts'
  import summary from '#figs/benchmark-reference-summary.json'
  import clips from '#figs/md-reference-clips.json'
  import hull_dist from '#figs/hist-wbm-hull-dist.json.gz'
  import spacegroups from '#figs/spacegroup-sunbursts.json.gz'
  import ElementHeatmap from './ElementHeatmap.svelte'
  import LazyBarPlot from '#lib/plot/LazyBarPlot.svelte'
  import { format_formula_html } from 'matterviz/composition'
  import { Icon, LazyMount } from 'svelte-widgets'
  import type { Snippet } from 'svelte'

  let { task, children }: { task: BenchmarkTask; children?: Snippet } = $props()
  let selected_system = $state<string | null>(null)
  let current_step_idx = $state(0)
  const clip_by_name = new Map(Object.entries(clips))
  // Load both the viewer and the full post-equilibration clip on demand.
  const load_clip = async (name: string) => {
    const clip = clip_by_name.get(name)
    if (!clip) throw new Error(`No reference clip for ${name}`)
    const [{ Trajectory }, response] = await Promise.all([
      import(`matterviz/trajectory`),
      fetch(clip.url),
    ])
    if (!response.ok) throw new Error(`Fetching ${name} failed: HTTP ${response.status}`)
    const data = await response.arrayBuffer()
    if (data.byteLength !== clip.size) throw new Error(`Unexpected file size for ${name}`)
    return { clip, Trajectory, source: { data, filename: `${name}.extxyz.gz` } }
  }
  const toggle_system = (name: string) => {
    current_step_idx = 0
    selected_system = selected_system === name ? null : name
  }
  const dataset = $derived(benchmarks[task].dataset)
  const crystal_systems = spacegroups.wbm.labels.flatMap((label, idx) =>
    spacegroups.wbm.parents[idx] === ``
      ? [{ label, count: spacegroups.wbm.values[idx] }]
      : [],
  )
  const structure_distributions = [
    {
      title: `WBM structure sizes`,
      axis_label: `Atoms per unit cell`,
      scale_type: `log` as const,
      ...summary.wbm_n_sites,
    },
    {
      title: `WBM initial crystal systems`,
      axis_label: `Initial crystal system`,
      scale_type: `linear` as const,
      x: crystal_systems.map(({ label }) => label),
      y: crystal_systems.map(({ count }) => count),
    },
  ]
</script>

<section aria-labelledby="test-set">
  <h2 id="test-set">Test set: {dataset.name}</h2>
  <div class="test-set-summary">
    <div>
      <p class="coverage">{dataset.coverage}</p>
      {#if dataset.credit}
        <p class="credit">Data by <a href={dataset.credit[1]}>{dataset.credit[0]}</a></p>
      {/if}
      <p>{dataset.description}</p>
      <p class="availability">{dataset.availability}</p>
      {#if dataset.id === `wbm`}
        <p>
          Shared by <a href="/benchmarks/discovery#test-set">discovery</a> and
          <a href="/benchmarks/geo-opt#test-set">geometry optimization</a>. These
          summaries describe the full WBM set.
        </p>
      {/if}
      <div class="links">
        {#each dataset.links as [label, href, icon] (label)}
          <a {href}><Icon {icon} /> {label}</a>
        {/each}
      </div>
    </div>
    <figure aria-label="{dataset.name} element occurrences">
      <ElementHeatmap {dataset} />
      <figcaption>
        Each element is counted once per {dataset.count_unit.toLowerCase().slice(0, -1)}.
      </figcaption>
    </figure>
  </div>

  {#if task === `discovery`}
    <figure aria-label="WBM reference hull-distance distribution">
      <LazyBarPlot
        label="hull-distance distribution"
        height="300px"
        series={[
          {
            ...hull_dist.stable,
            label: `Stable`,
            color: `#4c78a8`,
            bar_width: hull_dist.bar_width,
          },
          {
            ...hull_dist.unstable,
            label: `Unstable`,
            color: `#e45756`,
            bar_width: hull_dist.bar_width,
          },
        ]}
        x_axis={{ label: `DFT energy above MP convex hull (eV/atom)` }}
        y_axis={{ label: `Structures`, format: `~s` }}
        show_controls={false}
        style="height: 300px" />
      <figcaption>
        DFT reference energies within two standard deviations of the mean. Negative values
        lie below the fixed MP hull.
      </figcaption>
    </figure>
  {:else if task === `geo-opt`}
    <div class="distributions">
      {#each structure_distributions as { title, axis_label, scale_type, ...series } (title)}
        <figure aria-label={title}>
          <LazyBarPlot
            label={title}
            height="300px"
            series={[series]}
            x_axis={{ label: axis_label }}
            y_axis={{ label: `Structures`, format: `~s`, scale_type }}
            show_controls={false}
            style="height: 300px" />
        </figure>
      {/each}
    </div>
  {:else if task === `phonons`}
    <figure aria-label="PhononDB reference conductivity distribution">
      <LazyMount
        label="conductivity distribution"
        height="300px"
        load={() => import(`#lib/plot/histogram.ts`)}
        props={{
          series: [{ values: summary.phonondb_kappa }],
          bins: 30,
          x_axis: {
            label: `DFT thermal conductivity at 300 K (W/m/K)`,
            scale_type: `log` as const,
          },
          y_axis: { label: `Structures` },
          show_controls: false,
          style: `height: 300px`,
        }} />
      <figcaption>
        Direction-averaged reference conductivity, with logarithmic bins to show the range
        across materials.
      </figcaption>
    </figure>
  {:else if task === `md`}
    <!-- svelte-ignore a11y_no_noninteractive_tabindex (Keyboard users must be able to scroll the table.) -->
    <div
      class="systems"
      tabindex="0"
      role="region"
      aria-label="DynaMat reference systems">
      <table>
        <thead>
          <tr>
            <th>Composition</th><th>Atoms</th><th>Temperature (K)</th><th>
              Reference duration (ps)
            </th>
          </tr>
        </thead>
        <tbody>
          {#each summary.md_systems as system (system.name)}
            <tr
              class={{ selected: selected_system === system.name }}
              tabindex="0"
              aria-expanded={selected_system === system.name}
              onclick={() => toggle_system(system.name)}
              onkeydown={(event) => {
                if (event.key === `Enter` || event.key === ` `) {
                  event.preventDefault()
                  toggle_system(system.name)
                }
              }}>
              <td title={system.name}>{@html format_formula_html(system.formula)}</td><td>
                {system.n_atoms}
              </td><td>{format_num(system.temperature)}</td><td>
                {format_num(system.duration_ps, `.2f`)}
              </td>
            </tr>
          {/each}
        </tbody>
      </table>
    </div>
    {#if selected_system}
      {#await load_clip(selected_system)}
        <p>Loading {selected_system}…</p>
      {:then { clip, source, Trajectory }}
        {const time_fs = $derived(
          clip.start_fs + current_step_idx * clip.frame_interval_fs,
        )}
        <figure class="trajectory" aria-label="{selected_system} reference trajectory">
          <Trajectory
            {source}
            bind:current_step_idx
            display_mode="structure"
            style="height: 500px" />
          <figcaption>
            <strong>{format_num(time_fs / 1000, `.3f`)} ps</strong>
            {#if time_fs > clip.scoring_end_fs}
              <mark>Beyond scoring window</mark>
            {/if}
            · Scored from {clip.start_fs / 1000} to {clip.scoring_end_fs / 1000} ps. The clip
            shows {clip.n_frames} frames every {clip.frame_interval_fs} fs.
            <a href={clip.url} download>Download extXYZ</a>
            ({format_num(clip.size / 1e6, `.1f`)} MB)
          </figcaption>
        </figure>
      {:catch error}
        <p class="error">{error.message}</p>
      {/await}
    {/if}
  {/if}
  {@render children?.()}
</section>

<style>
  section {
    margin-block: 2.5em;
  }
  .test-set-summary,
  .distributions {
    display: grid;
    grid-template-columns: repeat(2, minmax(0, 1fr));
    align-items: start;
    gap: 2em;
  }
  .coverage {
    font-weight: 600;
  }
  .credit,
  .availability,
  figcaption {
    color: var(--text-secondary);
    font-size: 0.9em;
  }
  figure {
    min-width: 0;
    margin: 1em 0;
  }
  figcaption {
    margin-top: 0.5em;
    text-align: center;
  }
  .links {
    display: flex;
    flex-wrap: wrap;
    gap: 0.5em 1em;
  }
  .links a {
    display: inline-flex;
    align-items: center;
    gap: 0.3em;
  }
  .systems {
    overflow-x: auto;
  }
  table {
    display: table;
    width: 100%;
    border-collapse: collapse;
    font-size: 0.9em;
  }
  th,
  td {
    padding: 0.4em 0.6em;
    text-align: left;
  }
  th {
    white-space: nowrap;
  }
  tbody tr:nth-child(odd) {
    background: var(--card-bg);
  }
  tbody tr {
    cursor: pointer;
    &:hover,
    &.selected {
      background: color-mix(in oklab, currentColor 12%, transparent);
    }
  }
  @media (max-width: 700px) {
    .test-set-summary,
    .distributions {
      grid-template-columns: 1fr;
      gap: 0.5em;
    }
  }
</style>
