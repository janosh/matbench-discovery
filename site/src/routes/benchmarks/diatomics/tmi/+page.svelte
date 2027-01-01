<script lang="ts">
  import { ButtonGroup } from 'svelte-widgets'
  import { tooltip } from 'svelte-widgets/attachments'
  import { element_tooltip } from '#lib/plot/DiatomicCurve.svelte'
  import { bind_url_params } from '#lib/url-state.svelte.ts'
  import { ScatterPlot } from 'matterviz/plot'
  import { element_data } from 'matterviz/element'
  import { DEFAULT_CATEGORY_COLORS } from 'matterviz/colors'
  import { SvelteSet } from 'svelte/reactivity'
  import type { PageData } from './$types'
  import {
    DFT_REF_COLORS,
    ELEMENT_GROUPS,
    ElementGroupParam,
    make_plot_observer,
    tint_element_groups,
  } from '../diatomics.svelte.ts'

  let { data }: { data: PageData } = $props()
  let magmom_curves = $derived(data.magmom_curves)

  const visible_functionals = new SvelteSet(Object.keys(DFT_REF_COLORS))

  type PointMeta = { functional: string; atom_idx: number; spin_candidate: string | null }

  const element_group = new ElementGroupParam()
  let formulas = $derived(
    element_data
      .filter(element_group.includes)
      .map((element) => ({ formula: `${element.symbol}-${element.symbol}`, element }))
      .filter(({ formula }) => formula in magmom_curves),
  )

  const visible_plots = new SvelteSet<string>()
  const observe_plot = make_plot_observer(visible_plots)

  bind_url_params(element_group.read, () => [element_group.url_entry])

  const series_for = (formula: string) =>
    Object.entries(magmom_curves[formula] ?? {})
      .filter(([functional]) => visible_functionals.has(functional))
      .flatMap(([functional, curve]) =>
        [0, 1].map((atom_idx) => ({
          id: `${formula}-${functional}-atom${atom_idx + 1}`,
          label: `${functional} atom ${atom_idx + 1}`,
          x: curve.distances,
          y: curve.magmoms.map((moments) => moments?.[atom_idx] ?? Number.NaN),
          markers: `line+points` as const,
          metadata: curve.distances.map((_, point_idx): PointMeta => ({
            functional,
            atom_idx: atom_idx + 1,
            spin_candidate: curve.spin_candidates[point_idx],
          })),
          point_style: {
            fill: DFT_REF_COLORS[functional] ?? `gray`,
            radius: 2.5,
            stroke_width: 0,
            ...(atom_idx === 1 ? { fill_opacity: 0.5 } : {}),
          },
          line_style: {
            color: DFT_REF_COLORS[functional] ?? `gray`,
            // atom 2 dashed so overlapping FM branches (m1 == m2) stay legible
            ...(atom_idx === 1 ? { dash: `4 3` } : {}),
          },
        })),
      )
</script>

<h1 id="diatomics-tmi-dft-reference-spin-states">
  Diatomics TMI: DFT Reference Spin States
</h1>

<p>
  Site-projected magnetic moment of each atom (<code>LORBIT=11</code> convention, in μB)
  versus dimer separation for the
  <a href="/benchmarks/diatomics">bundled PBE/r2SCAN DFT reference curves</a>. Solid lines
  show atom 1, dashed lines atom 2 (they overlap for ferromagnetically coupled branches
  and mirror each other for broken-symmetry AFM ones). The per-distance spin-ladder winner
  is shown in the tooltip. Discontinuities in these atom-wise moments flag SCF spin-state
  hops that the total energy curve can hide &mdash; a debugging view suggested by
  <a href="https://cbe.princeton.edu/people/andrew-rosen">Andrew Rosen</a>. Full
  provenance in the
  <a
    href="https://github.com/janosh/matbench-discovery/blob/main/site/src/lib/diatomics-dft.readme.md">
    DFT reference readme
  </a>.
</p>

<div class="legend">
  {#each Object.entries(DFT_REF_COLORS) as [functional, color] (functional)}
    {const visible = $derived(visible_functionals.has(functional))}
    <button
      aria-pressed={visible}
      onclick={() =>
        visible
          ? visible_functionals.delete(functional)
          : visible_functionals.add(functional)
      }>
      <span class="swatch" style="background: {color}"></span>{functional}
    </button>
  {/each}
</div>

<ButtonGroup
  label="Element group filter"
  class="element-group-filter"
  {@attach tint_element_groups}
  options={ELEMENT_GROUPS}
  bind:value={element_group.key}
  style="margin-block: 1em" />

<div class="diatomics-grid bleed-1400">
  {#each formulas as { formula, element } (formula)}
    <div
      class={[
        `diatomic-plot-shell`,
        {
          'diatomic-plot': visible_plots.has(formula),
          'diatomic-plot-placeholder': !visible_plots.has(formula),
        },
      ]}
      {@attach observe_plot(formula)}>
      {#if visible_plots.has(formula)}
        <h2
          class="diatomic-plot-title toc-exclude"
          {@attach tooltip({ content: element_tooltip(element), placement: `top` })}
          style:--category-color={DEFAULT_CATEGORY_COLORS[element.category]}>
          {element.number}
          {formula}
        </h2>
        <ScatterPlot
          series={series_for(formula)}
          x_axis={{
            label: `Distance (Å)`,
            format: `.1f`,
            range: [0.2, 6],
            label_shift: { y: 0 },
          }}
          y_axis={{ label: `Magmom (μB)`, format: `.1f`, label_shift: { x: 12 } }}
          legend={null}
          point_tween={{ duration: 0 }}
          line_tween={{ duration: 0 }}>
          {#snippet tooltip({ x_formatted, y_formatted, metadata })}
            <strong>{metadata?.functional} atom {metadata?.atom_idx}</strong><br />
            Distance = {x_formatted} Å<br />
            Magmom = {y_formatted} μB<br />
            {#if metadata?.spin_candidate != null}
              Spin candidate =
              {metadata.spin_candidate === `afm`
                ? `AFM`
                : `NUPDOWN=${metadata.spin_candidate}`}
            {/if}
          {/snippet}
        </ScatterPlot>
      {:else}
        <h2 class="diatomic-plot-title toc-exclude">{formula}</h2>
      {/if}
    </div>
  {/each}
</div>

<style>
  .legend {
    display: flex;
    gap: 1.5em;
    justify-content: center;
    margin: 1em 0;
    button {
      display: inline-flex;
      align-items: center;
      gap: 0.4em;
      padding: 2pt 5pt;
      background: transparent;
      opacity: 0.45;
      &[aria-pressed='true'] {
        opacity: 1;
      }
    }
  }
  .swatch {
    width: 1em;
    height: 0.35em;
    border-radius: 2px;
  }
  .diatomic-plot {
    height: 300px;
  }
</style>
