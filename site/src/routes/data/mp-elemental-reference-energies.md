<script lang="ts">
  import ref_energies from '#figs/mp-elemental-ref-energies.json.gz'
  import { LazyMount } from 'svelte-widgets'
</script>

## MP Elemental Reference Energies

<LazyMount
label="Reference energy by atomic number"
height="420px"
load={() => import(`#lib/plot/scatter-plot.ts`)}
props={{
series: [{
...ref_energies,
markers: `line+points`,
line_style: { color: `#636efa` },
point_style: { fill: `#636efa` },
}],
x_axis: { label: `Atomic number`, range: [0, null] },
y_axis: { label: `Energy (eV/atom)` },
legend: null,
style: `height: 420px`,
}}
/>

These MP elemental reference energies are the lowest energies of each element's unary structures in MP. WBM formation energy targets are computed by subtracting from each WBM material's DFT energy the sum of these reference energies multiplied by their stoichiometric coefficients.<br>These database entries were [queried on 2023-02-07](https://figshare.com/files/40387775).
