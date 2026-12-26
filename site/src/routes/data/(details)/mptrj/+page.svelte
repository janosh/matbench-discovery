<script lang="ts">
  import mp_trj_hists from '#figs/mp-trj-hists.json.gz'
  import data_files from '$pkg/data-files.yml'
  import { series_blue } from '#lib/fig-helpers.ts'
  import LazyBarPlot from '#lib/plot/LazyBarPlot.svelte'
  import ElemCountsPtable from '../ElemCountsPtable.svelte'
  import MpTrjNSitesHist from '../MpTrjNSitesHist.svelte'

  const targets = [
    [`e-form`, `Formation Energy`, `E<sub>form</sub> (eV/atom)`],
    [`forces`, `Forces`, `|Forces| (eV/Å)`],
    [`stresses`, `Stresses`, `1/3 Tr(σ) (eV/Å³)`],
    [`magmoms`, `Magnetic Moments`, `Magmoms (μ<sub>B</sub>)`],
  ] as const
</script>

<h2 id="target-distributions">Target Distributions</h2>
{@html data_files.mp_trj_original.html}

<ul>
  {#each targets as [key, title, x_label] (key)}
    <li>
      <h3>{title}</h3>
      <LazyBarPlot
        label="{title} distribution"
        height="300px"
        series={[{ ...mp_trj_hists[key], color: series_blue }]}
        x_axis={{ label: x_label }}
        y_axis={{
          label: `Number of Structures`,
          // log-like for long tails, but keeps a valid 0 baseline for bars
          scale_type: key === `e-form` ? `linear` : `arcsinh`,
        }}
        show_controls={false}
        style="height: 300px; width: 100%; max-width: 700px" />
    </li>
  {/each}
  <li>
    <h3 id="number-of-sites">Number of Sites</h3>
    <MpTrjNSitesHist style="height: 320px; width: 100%; max-width: 700px" />
  </li>
</ul>

<h2 id="elemental-prevalence">Elemental Prevalence</h2>

<ElemCountsPtable dataset="mp-trj" />

<style>
  h2 {
    text-align: center;
  }
  ul {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(400px, 1fr));
    gap: 1em;
    list-style: none;
  }
  ul h3 {
    text-transform: capitalize;
    text-align: center;
    margin: 1em auto 0;
  }
</style>
