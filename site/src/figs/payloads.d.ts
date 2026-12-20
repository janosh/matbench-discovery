// Types for the data-only figure payloads in this directory. One exact ambient
// declaration per payload — these take precedence over the generic '*.json.gz' / '*.jsonl'
// fallbacks in app.d.ts, so each `import data from '#figs/<name>...'` is fully typed.
//
// Static payloads are committed as gzipped `<name>.json.gz`; multi-model payloads as
// line-delimited `<name>.jsonl` (one model per line, reassembled into the aggregate
// shape) so concurrent model submissions git-merge cleanly. Both are loaded at build by
// the json_payload plugin (vite.config.ts) and import as a parsed default export. The
// plugin pipes each .jsonl payload through attach_style, so models arrive in leaderboard
// (discovery-F1-desc) order with the `color` it injects, typed on KeyedModel.
//
// This file must stay import/export-free at the top level so the helper interfaces below
// are global and the module declarations stay ambient.

// The geo-opt explorer payloads share one model order: the keys of `models` name the
// columns of every per-model array.
declare module '#figs/relaxation-transitions.json.gz' {
  const data: {
    models: Record<string, string>
    covered: number
    transitions: {
      key: string
      total: number
      outcomes: { counts: number[]; examples: (string | null)[] }[]
    }[][]
  }
  export default data
}

declare module '#figs/relaxation-examples.json.gz' {
  const data: {
    id_ranges: [batch: number, first: number, last: number][]
    models: Record<string, string>
    covered: number
    examples: {
      material_id: string
      formula: string
      consensus: boolean | null // null for examples linked only from the transition table
      initial: number[]
      dft: number[]
      groups: number[][]
    }[]
  }
  export default data
}

declare module '#figs/relaxation-blocks.json.gz' {
  // First ID, half-open byte range and SHA-256 of each deflated extXYZ member.
  type Block = [string, number, number, string]
  const data: { wbm: Record<string, string>; initial: Block[]; relaxed: Block[] }
  export default data
}

interface XY<TX = number> {
  x: TX[]
  y: number[]
}

// a per-model series: x/y arrays plus the model's display label
interface LabeledXY<TX = number> extends XY<TX> {
  label: string
}

// pre-binned histogram: x = bin centers, y = counts
interface HistBins extends XY {
  bar_width: number
}

interface ArtifactManifest {
  role: string
  sha256: string
  size: number
}

interface PayloadBase {
  schema_version: 2
  identity: {
    benchmark_inputs: ArtifactManifest[]
    recipe: {
      sources: (ArtifactManifest & { path: string })[]
      sha256: string
    }
    parameters: Record<string, unknown>
  }
  audit: {
    runtime: { python: string; packages: Record<string, string> }
  }
}

// Per-model payload entry. model_key is the immutable identity; label is display-only.
interface KeyedModel {
  model_key: string
  label: string
  input_artifacts: ArtifactManifest[]
  color: string | undefined
}

// === tasks/discovery/tmi metrics ===
declare module '#figs/box-hull-dist-errors.jsonl' {
  const data: PayloadBase & {
    // quantiles = [q05, q25, median, q75, q95] of each model's hull distance error
    models: (KeyedModel & { quantiles: number[] })[]
  }
  export default data
}

declare module '#figs/cumulative-precision-recall.jsonl' {
  const data: PayloadBase & {
    n_stable: number // number of stable materials in the WBM test set
    models: (KeyedModel & {
      x: number[] // number of materials validated, ranked most to least stable
      precision: number[]
      recall: number[]
      // each model's end of ranking: [n predicted stable, precision, recall] there
      end: [number, number, number]
    })[]
  }
  export default data
}

declare module '#figs/roc-models.jsonl' {
  const data: PayloadBase & {
    models: (KeyedModel & {
      auc: number
      fpr: number[]
      tpr: number[]
    })[]
  }
  export default data
}

declare module '#figs/rolling-mae-vs-hull-dist.jsonl' {
  const data: PayloadBase & {
    x: number[] // shared E above hull values (eV/atom)
    models: (KeyedModel & {
      y: number[]
    })[]
    density: XY // rolling count of test-set structures per hull-dist bin (on y2)
  }
  export default data
}

declare module '#figs/hist-clf-pred-hull-dist.jsonl' {
  const data: PayloadBase & {
    bin_centers: number[] // shared hull-dist bins (eV/atom)
    // per-model stability-classification counts per bin
    models: (KeyedModel & { f1: number } & Record<`tp` | `fn` | `fp` | `tn`, number[]>)[]
  }
  export default data
}

// === benchmarks/discovery/tmi extras ===
declare module '#figs/element-prevalence-vs-error.jsonl' {
  const data: PayloadBase & {
    elements: string[] // element symbols, same order as occurrences
    occurrences: (number | null)[] // MP training-set occurrence count per element
    // mean error per element (color read by the per-element scatter)
    models: (KeyedModel & { y: (number | null)[] })[]
  }
  export default data
}

// per-element hull-distance MAE heatmaps on the models page; values map element
// symbol to error (null where the element is absent)
declare module '#figs/per-element-each-errors.jsonl' {
  const data: PayloadBase & {
    mp_occurrences: Record<string, number | null>
    test_set_standard_deviation: Record<string, number | null>
    models: (KeyedModel & { values: Record<string, number | null> })[]
  }
  export default data
}

// === data pages ===
declare module '#figs/hist-wbm-e-form-per-atom.json.gz' {
  const data: HistBins
  export default data
}

declare module '#figs/hist-wbm-hull-dist.json.gz' {
  const data: {
    bar_width: number
    stable: XY
    unstable: XY
    mean: number // mean WBM hull distance (eV/atom)
    std: number
  }
  export default data
}

declare module '#figs/spacegroup-sunbursts.json.gz' {
  // flat plotly sunburst arrays; matterviz sunburst_from_labels_parents nests them
  interface SunburstArrays {
    labels: string[]
    parents: string[]
    values: number[]
    ids?: string[] // sunburst_data only emits ids when the plotly trace has them
  }
  const data: { mp: SunburstArrays; wbm: SunburstArrays }
  export default data
}

declare module '#figs/mp-vs-mp-trj-vs-wbm-arity-hist.json.gz' {
  // fraction of structures per number of elements in formula, by dataset
  const data: { datasets: (LabeledXY & { color: string })[] }
  export default data
}

declare module '#figs/mp-trj-hists.json.gz' {
  const data: {
    'e-form': HistBins
    forces: HistBins
    stresses: HistBins
    magmoms: HistBins
    'n-sites': HistBins & { cumulative: number[] } // cumulative share of structures
  }
  export default data
}

declare module '#figs/mp-elemental-ref-energies.json.gz' {
  // x = atomic number, y = lowest energy of any unary structure for that element
  const data: XY
  export default data
}

declare module '#figs/element-counts-mp-vs-wbm.json.gz' {
  // x = element symbols sorted by count, one series per dataset (WBM, MP)
  const data: {
    raw: LabeledXY<string>[]
    normalized: LabeledXY<string>[]
  }
  export default data
}

// === phonons ===
declare module '#figs/kappa-103-analysis.jsonl' {
  // per-material kappa-103 diagnostics vs the phononDB-PBE reference. All
  // per-material arrays are aligned to material_ids; null = material missing from
  // the model's predictions (or the value couldn't be computed)
  const data: PayloadBase & {
    material_ids: string[]
    formulas: string[]
    spg_nums: number[] // spacegroup numbers (client derives crystal system)
    kappa_dft: (number | null)[] // DFT kappa_L at 300K (W/mK)
    models: (KeyedModel & {
      kappa_ml: (number | null)[] // ML kappa_L at 300K (W/mK)
      srme: (number | null)[] // per-material SRME in [0, 2]
      srme_censored: (boolean | null)[] // SRME replaced by 2 after validation failure, imaginary modes, or broken symmetry
      imag_modes: (boolean | null)[] // imaginary phonon modes after relaxation
      broken_sym: (boolean | null)[] // symmetry broken during relaxation
      max_steps: (boolean | null)[] // relaxation hit max steps (non-converged)
      kappa_min: (number | null)[] // Agne diffuson minimum kappa from the ML spectrum (W/mK)
      below_floor: (boolean | null)[] // ML kappa below parameters.diffuson_floor_fraction x kappa_min
      freq_w1: (number | null)[] // phonon spectrum Wasserstein-1 dist vs DFT (THz)
      freq_w1_mean: number | null
      // ML vs DFT phonon frequency quantile-quantile parity pairs (THz), 17
      // quantile levels per material concatenated over all comparable materials
      freq_pairs: { dft: number[]; ml: number[] }
    })[]
  }
  export default data
}

// === geo-opt ===
declare module '#figs/struct-rmsd-cdf.jsonl' {
  const data: PayloadBase & { models: (KeyedModel & LabeledXY & { auc: number })[] }
  export default data
}

declare module '#figs/sym-ops-diff-bar.jsonl' {
  // histogram of symmetry-operation count changes during relaxation (symprec=1e-5)
  const data: PayloadBase & { models: (KeyedModel & LabeledXY & { sigma: number })[] }
  export default data
}

declare module '#figs/symmetry-sensitivity.jsonl' {
  const data: PayloadBase & {
    identity: { parameters: { sample_size: number } }
    tolerances: number[]
    models: (KeyedModel & {
      n: number
      overlapping: number
      n_stable: number
      stable_matches: number[]
      changed: number[]
      recovered: number[]
      preserved: number[]
      first_match: number[]
    })[]
  }
  export default data
}
