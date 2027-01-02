import { type CpsConfig, DEFAULT_CPS_CONFIG } from '#lib/combined-scores.svelte.ts'
import { attach_style, model_mae, order_models } from '#lib/fig-helpers.ts'
import { ALL_METRICS } from '#lib/labels.ts'
import {
  ACTIVE_MODELS,
  calculate_training_sizes,
  get_pred_file_urls,
  make_table_filters,
  MODEL_METADATA_PATHS,
  find_model,
  MODELS,
  successor_chain,
  update_models_cps,
} from '#lib/models.svelte.ts'
import type { FileRef } from '#lib/schema/model.d.ts'
import type { ModelData, Openness } from '#lib/types.ts'
import { per_element_each_errors as per_elem_each_errors } from '#lib/per-element-errors.ts'
import { parse_yaml } from 'svelte-widgets/yaml'
import { readdirSync, readFileSync } from 'node:fs'
import path from 'node:path'
import { describe, expect, it } from 'vite-plus/test'

const OPEN: Openness = { S: true, D: true, W: true }

describe(`calculate_training_sizes`, () => {
  it.each([
    { training_sets: [], total_materials: 0, total_structures: 0 },
    { training_sets: [`MP 2022`], total_materials: 154_718, total_structures: 154_718 },
    {
      training_sets: [`MP 2022`, `MPtrj`],
      total_materials: 300_641,
      total_structures: 1_735_113,
    },
    { training_sets: [`MPF`], total_materials: 62_783, total_structures: 188_349 },
    {
      training_sets: [`MPF`, `MAD-1.6`],
      total_materials: null,
      total_structures: 550_995,
    },
    {
      training_sets: [`MAD-1.6`, `MPF`],
      total_materials: null,
      total_structures: 550_995,
    },
    { training_sets: [`MPF`, `OCx24`], total_materials: 82_189, total_structures: null },
  ])(
    `sums $training_sets to $total_materials materials / $total_structures structures`,
    ({ training_sets, total_materials, total_structures }) => {
      expect(calculate_training_sizes(training_sets)).toStrictEqual({
        total_materials,
        total_structures,
      })
    },
  )

  it(`throws for unknown training sets`, () => {
    expect(() => calculate_training_sizes([`NonExistentDataset`, `MP 2022`])).toThrow(
      `Training set NonExistentDataset not found in DATASETS`,
    )
  })
})

describe(`MODELS array`, () => {
  it(`includes logos from non-lead author affiliations`, () => {
    const mirror_physics_model = MODELS.find((model) =>
      model.authors?.some((author) => author.affiliation === `Mirror Physics`),
    )
    if (!mirror_physics_model) throw new Error(`missing Mirror Physics model`)

    expect(mirror_physics_model.authors[0]?.affiliation).not.toBe(`Mirror Physics`)
    expect(mirror_physics_model.org_logos?.map((logo) => logo.name)).toContain(
      `Mirror Physics`,
    )
  })

  it(`sums training GPU hours over all devices and runs`, () => {
    const model = MODELS.find(({ model_key }) => model_key === `dpa-4.1-max-oam-pft`)
    // 16 GPUs for 210.38375 h, 2 for 80.055 h and 4 for 7.86 h
    expect(model?.training_gpu_hours).toBeCloseTo(3557.69, 2)
  })
})

describe(`get_pred_file_urls`, () => {
  it.each([
    [false, `1e-2`],
    [true, `1e-2 and 1e-5`],
    // a separate harmonic rerun and phonon files beside pred_file are mutually exclusive
  ])(`lists each download and size once (paired=%s)`, (paired, precisions) => {
    const [base_model] = MODELS
    if (!base_model) throw new Error(`no models`)
    const url = (id: number) => `https://figshare.com/files/${id}`
    const file = (id: number, size?: number): FileRef => {
      const ref = { name: `f${id}`, url: url(id) }
      return size === undefined ? ref : { ...ref, size, md5: `0`.repeat(32) }
    }
    const download = (id: number, name: string, size?: number) => ({
      name,
      url: url(id),
      size,
    })
    const analysis = {
      n_sym_ops_mae: 2,
      symmetry_decrease: 0.1,
      symmetry_match: 0.8,
      symmetry_preservation: 0.9,
      symmetry_recovery: 0.4,
      n_symmetry_changes: 51393,
      symmetry_increase: 0.1,
      symmetry_lateral: 0,
      n_structures: 256963,
      analysis_file: file(7, 1349063),
    }
    const kappa_scores = {
      κ_SRME: 0.1,
      κ_SRE: 0.1,
      κ_SRD: 0,
      κ_failure_rate: 0,
      imaginary_mode_rate: 0,
      spectrum_w1: 0.1,
    }
    const model: ModelData = {
      ...base_model,
      metrics: {
        discovery: { pred_file: file(1, 1315780) },
        geo_opt: {
          pred_file: file(8),
          index_file: file(9),
          format_version: 2,
          rmsd_auc: 0.8,
          'symprec=1e-2': analysis,
          ...(paired && { 'symprec=1e-5': analysis }),
        },
        phonons: {
          kappa_103: {
            ...kappa_scores,
            pred_file: file(2),
            ...(paired
              ? {
                  harmonic: {
                    phonon_file: file(4),
                    force_file: file(5),
                    run_info_file: file(6),
                  },
                }
              : { force_file: file(3, 49427958), phonon_file: file(4) }),
          },
        },
        md: { pred_file: file(10), rollout_file: file(11, 45_000_000) },
      },
    }
    expect(get_pred_file_urls(model)).toEqual([
      download(1, `Discovery: WBM formation energies`, 1315780),
      download(8, `Geometry Optimization: relaxed WBM structures`),
      download(9, `Geometry Optimization: material ID index`),
      download(
        7,
        `Geometry Optimization: symmetry analysis at symprec=${precisions}`,
        1349063,
      ),
      download(10, `Molecular Dynamics: per-system metrics`),
      download(11, `Molecular Dynamics: compact trajectories`, 45_000_000),
      download(2, `Phonons: κ-103 thermal conductivities and frequencies`),
      ...(paired
        ? [
            download(4, `Phonons: harmonic band structures and DOS`),
            download(5, `Phonons: harmonic FC2 HDF5 force sets`),
          ]
        : [
            download(3, `Phonons: κ-103 FC2/FC3 HDF5 force sets`, 49427958),
            download(4, `Phonons: κ-103 band structures and DOS`),
          ]),
    ])
  })
})

describe(`MODEL_METADATA_PATHS`, () => {
  it(`covers every model key in the per-element error data`, () => {
    const model_keys = new Set(
      Object.values(MODEL_METADATA_PATHS).map((model) => model.model_key),
    )
    const data_keys = Object.keys(per_elem_each_errors).filter(
      (key) => ![`MP Occurrences`, `Test set standard deviation`].includes(key),
    )
    expect(data_keys.every((key) => model_keys.has(key))).toBe(true)
    expect(per_elem_each_errors).toHaveProperty(`mace-mp-0`)
    expect(per_elem_each_errors).not.toHaveProperty(`MACE-MP-0`)
  })
})

describe(`make_table_filters`, () => {
  it(`default filters only hide energy-only models`, () => {
    const filters = make_table_filters()
    expect(filters.n_active).toBe(0) // the default require-F isn't counted as active
    for (const model of MODELS) {
      expect(filters.matches(model), model.model_name).toBe(model.targets !== `E`)
    }
  })

  const closed_data = { ...OPEN, D: false }
  it.each([
    // the default requires forces, which hides energy-only models
    [{}, { targets: `E` }, false],
    [{}, { targets: `EFS_G` }, true],
    // require = trained on the dataset, exclude = not, several constraints AND together
    [{ training: { MPtrj: `require` } }, { training_sets: [`OMat24`] }, false],
    [{ training: { OMat24: `exclude` } }, { training_sets: [`MPtrj`] }, true],
    [{ training: { OMat24: `exclude` } }, { training_sets: [`MPtrj`, `OMat24`] }, false],
    [
      { training: { MPtrj: `require`, sAlex: `require` } },
      { training_sets: [`MPtrj`, `sAlex`, `OMat24`] },
      true,
    ],
    [
      { training: { MPtrj: `require`, sAlex: `require` } },
      { training_sets: [`MPtrj`] },
      false,
    ],
    // require = the part is open, exclude = closed
    [{ openness: { S: `require` } }, { openness: OPEN }, true],
    [{ openness: { S: `require` } }, { openness: { ...OPEN, S: false } }, false],
    [{ openness: { W: `exclude` } }, { openness: { ...OPEN, W: false } }, true],
    [{ openness: { W: `exclude` } }, { openness: OPEN }, false],
    [{ openness: { S: `require`, D: `exclude` } }, { openness: closed_data }, true],
    // magmoms and stress
    [{ targets: { F: `require`, M: `exclude` } }, { targets: `EFS_GM` }, false],
    [{ targets: { F: `require`, M: `exclude` } }, { targets: `EFS_G` }, true],
    [{ targets: { S: `require` } }, { targets: `EF_G` }, false],
    [{ targets: { S: `require` } }, { targets: `EFSH_G` }, true],
    // direct or gradient also drops models without forces
    [{ fs_mode: `direct` }, { targets: `EFS_G` }, false],
    [{ fs_mode: `direct` }, { targets: `EFS_DM` }, true],
    [{ fs_mode: `gradient`, targets: {} }, { targets: `E` }, false],
  ] as const)(`filters %j match a model with %j: %s`, (config, model, expected) => {
    const filters = make_table_filters()
    filters.apply({ training: {}, openness: {}, ...config })
    expect(
      filters.matches({
        openness: OPEN,
        targets: `EFS_G`,
        ...model,
        training_sets: [...(`training_sets` in model ? model.training_sets : [])],
      }),
    ).toBe(expected)
  })

  it(`round-trips the targets URL param incl. the cleared (empty) state`, () => {
    const filters = make_table_filters()
    filters.read(new URLSearchParams(`targets=-M,gradient,direct`)) // last mode wins
    expect(filters.targets).toStrictEqual({ M: `exclude` })
    expect(filters.fs_mode).toBe(`direct`)
    expect(filters.targets_param).toBe(`-M,direct`)

    // absent param = default (require F); present-but-empty = no targets filter
    filters.read(new URLSearchParams(``))
    expect(filters.targets).toStrictEqual({ F: `require` })
    filters.read(new URLSearchParams(`targets=`))
    expect(filters.targets).toStrictEqual({})
    expect(filters.targets_param).toBe(``)
    // prototype keys are not outputs: they must not become constraints hiding every model
    filters.read(new URLSearchParams(`targets=toString,-constructor,__proto__,S`))
    expect(filters.targets).toStrictEqual({ S: `require` })
    expect(filters.matches({ training_sets: [], openness: OPEN, targets: `EFS_G` })).toBe(
      true,
    )
  })

  it.each([
    // default require-F: energy-only models count separately from other filters
    { targets: undefined, openness: {}, expected: { energy_only: 3, other: 0 } },
    {
      targets: undefined,
      openness: { W: `require` },
      expected: { energy_only: 2, other: 2 },
    },
    // no forces constraint, or excluding forces, never blames the forces filter
    { targets: {}, openness: { W: `require` }, expected: { energy_only: 0, other: 2 } },
    { targets: { F: `exclude` }, openness: {}, expected: { energy_only: 0, other: 2 } },
  ] as const)(
    `hidden_counts with targets=$targets, openness=$openness -> $expected`,
    ({ targets, openness, expected }) => {
      const filters = make_table_filters(targets)
      filters.openness = { ...openness }
      const model = (model_targets: string, W: boolean) => ({
        training_sets: [],
        openness: { ...OPEN, W },
        targets: model_targets,
      })
      const models = [
        model(`E`, true),
        model(`E`, true),
        model(`E`, false), // hidden by both F and W
        model(`EFS_G`, true),
        model(`EFS_G`, false),
      ]
      expect(filters.hidden_counts(models)).toStrictEqual(expected)
    },
  )

  it(`per-page default targets drive URL defaults, n_active and clear()`, () => {
    const filters = make_table_filters({})
    expect(filters.targets).toStrictEqual({})
    expect(filters.matches({ training_sets: [], openness: OPEN, targets: `E` })).toBe(
      true,
    )
    filters.read(new URLSearchParams(``))
    expect(filters.targets).toStrictEqual({})
    expect(filters.n_active).toBe(0)
    expect(filters.url_entries).toContainEqual([`targets`, ``, ``])
    filters.read(new URLSearchParams(`targets=F`))
    expect(filters.targets).toStrictEqual({ F: `require` })
    expect(filters.n_active).toBe(1)
    filters.clear()
    expect(filters.targets).toStrictEqual({})
  })

  it(`round-trips the openness URL param in canonical S, D, W order`, () => {
    const filters = make_table_filters()
    filters.read(new URLSearchParams(`openness=-W,S,toString,X`))
    expect(filters.openness).toStrictEqual({ W: `exclude`, S: `require` })
    expect(filters.url_entries).toContainEqual([`openness`, `S,-W`])
    expect(filters.n_active).toBe(2)
    filters.read(new URLSearchParams(`openness=D,-D`)) // last token wins
    expect(filters.openness).toStrictEqual({ D: `exclude` })
    // empty, absent and pre-derivation labels like OSODOW leave openness unfiltered
    for (const query of [`openness=`, ``, `openness=OSODOW,s`]) {
      filters.read(new URLSearchParams(query))
      expect(filters.openness).toStrictEqual({})
      expect(filters.n_active).toBe(0)
    }
  })

  it.each([
    [`mace-mp-0`, OPEN],
    [`gnome`, { S: true, D: false, W: false }],
    [`gxtnet-s-oam`, { S: false, D: true, W: false }],
    [`orb-v3`, { S: true, D: false, W: true }], // trained on an unreleased dataset
  ] as const)(`derives %s openness from licenses and training sets`, (key, expected) => {
    expect(MODELS.find((model) => model.model_key === key)?.openness).toStrictEqual(
      expected,
    )
  })
})

describe(`successor_chain`, () => {
  it.each(MODELS.filter(({ lifecycle }) => lifecycle !== `active`))(
    `follows superseded_by links from $model_key to an active model`,
    (model) => {
      const chain = successor_chain(model)
      // each entry is the superseded_by target of the one before it
      expect(chain.map(({ model_key }) => model_key)).toStrictEqual(
        [model, ...chain].map(({ superseded_by }) => superseded_by).slice(0, -1),
      )
      // superseded chains end at an active model, aborted ones without successor are empty
      if (model.superseded_by) expect(chain.at(-1)?.lifecycle).toBe(`active`)
      else expect(chain).toStrictEqual([])
    },
  )

  it(`walks a multi-hop chain in order`, () => {
    // the it.each above must not pass vacuously, and its invariants can't spot a
    // chain cut short at an intermediate model that is (wrongly) active
    expect(
      MODELS.filter(({ lifecycle }) => lifecycle !== `active`).length,
    ).toBeGreaterThan(0)
    const dpa3_v1 = MODELS.find(({ model_key }) => model_key === `dpa3-v1-mptrj`)
    const chain_keys = successor_chain(dpa3_v1 ?? {}).map(({ model_key }) => model_key)
    expect(chain_keys.slice(0, 3)).toStrictEqual([
      `dpa3-v2-mptrj`,
      `dpa-3.1-mptrj`,
      `dpa-4.0-pro-mptrj`,
    ])
  })

  it(`rejects unknown and cyclic superseded_by links`, () => {
    expect(() => successor_chain({ superseded_by: `no-such-model` })).toThrow(
      `Unknown model_key: no-such-model`,
    )
    const [model] = ACTIVE_MODELS
    model.superseded_by = model.model_key
    try {
      expect(() => successor_chain(model)).toThrow(
        `superseded_by cycle at ${model.model_key}`,
      )
    } finally {
      Reflect.deleteProperty(model, `superseded_by`)
    }
  })
})

it.each([
  [`F1`, 0.8, undefined],
  [`RMSD`, 0.6, 0.9],
  [`κ_SRME`, 0.75, 0.5],
] as const)(
  `update_models_cps with all weight on %s scores %s and %s`,
  (weighted, complete_cps, no_f1_cps) => {
    // CPS reads the task-level RMSD AUC the table displays, not a per-symprec one
    expect([ALL_METRICS.RMSD.path, ALL_METRICS.RMSD.key]).toEqual([
      `metrics.geo_opt`,
      `rmsd_auc`,
    ])
    const make_model = (F1: number | undefined, rmsd_auc: number, κ_SRME: number) => ({
      metrics: {
        discovery: { unique_prototypes: { F1 } },
        geo_opt: { rmsd_auc, 'symprec=1e-2': { rmsd: 0.2 } },
        phonons: { kappa_103: { κ_SRME } },
      },
    })
    const models = [
      make_model(0.8, 0.6, 0.5),
      make_model(undefined, 0.9, 1),
    ] as unknown as ModelData[]
    const config: CpsConfig = structuredClone(DEFAULT_CPS_CONFIG)
    for (const [key, metric] of Object.entries(config))
      metric.weight = Number(key === weighted)
    update_models_cps(models, config)
    expect(models.map(({ CPS }) => CPS)).toEqual([complete_cps, no_f1_cps])
  },
)

describe(`fig-helpers payload styling`, () => {
  it.each([
    [`ascending key`, (mdl: { v: number }) => mdl.v, [1, 2, 3]],
    [`descending via negation`, (mdl: { v: number }) => -mdl.v, [3, 2, 1]],
  ])(
    `order_models sorts by %s without mutating the input`,
    (_label, key_fn, expected) => {
      const input = [{ v: 2 }, { v: 3 }, { v: 1 }]
      expect(order_models(input, key_fn).map((mdl) => mdl.v)).toEqual(expected)
      expect(input.map((mdl) => mdl.v)).toEqual([2, 3, 1]) // input untouched
    },
  )

  it(`every model has its own line style, which later submissions don't change`, () => {
    const styles = new Set(MODELS.map(({ color, dash }) => `${color} ${dash}`))
    const { color, dash } = find_model(`mace-mp-0`)
    expect([color, dash]).toEqual([`#FF8C00`, `10 5`])
    expect(styles.size).toBe(MODELS.length)
  })

  it(`attach_style attaches MODELS line styles and sorts models by discovery F1 desc`, () => {
    const keys = [`esen-30m-oam`, `equiformer-v3-oam`, `chgnet-0.3.0`]
    const f1 = (key: string) =>
      MODELS.find((model) => model.model_key === key)?.metrics?.discovery
        ?.unique_prototypes?.F1 ?? -Infinity
    const styled = attach_style({
      shared: 1,
      models: keys.map((model_key) => ({ model_key, label: model_key })),
    })

    expect(styled.shared).toBe(1) // non-model shared fields are preserved
    const ordered_f1 = styled.models.map((model) => f1(model.model_key))
    expect(ordered_f1).toEqual([...ordered_f1].toSorted((row_a, row_b) => row_b - row_a))
    for (const model of styled.models) {
      const source = MODELS.find(({ model_key }) => model_key === model.model_key)
      expect([model.color, model.dash]).toEqual([source?.color, source?.dash])
      expect(model_mae(model)).toBe(source?.metrics?.discovery?.unique_prototypes?.MAE)
    }
  })
})

// js-yaml >= 4.2 (YAML 1.2 core schema) parses underscore-grouped integers like
// `154_719` as strings instead of numbers, silently breaking numeric consumers
// (dataset sizes, model_params, ...). Parse each model/data YAML and flag any
// scalar that stayed a string only because it looks like an underscore-grouped
// integer, catching the regression that hit CI on PR #331 in any context (mapping
// value, sequence item or flow collection). Use plain integers (`154719`) instead.
const repo_root = path.resolve(import.meta.dirname, `..`, `..`, `..`)

// model YAMLs live under matbench_discovery/models, next to the package's own YAMLs
const yaml_files = readdirSync(path.join(repo_root, `matbench_discovery`), {
  recursive: true,
})
  .map(String)
  .filter((name) => name.endsWith(`.yml`))
  .map((name) => path.join(`matbench_discovery`, name))

// a value js-yaml keeps as a string solely because YAML 1.2 forbids `_` in ints
const underscore_int = /^[-+]?\d{1,3}(?:_\d{3})+$/

function find_underscore_numbers(node: unknown, node_path: string): string[] {
  if (typeof node === `string`) {
    return underscore_int.test(node) ? [`${node_path} = ${node}`] : []
  }
  if (Array.isArray(node)) {
    return node.flatMap((item, idx) =>
      find_underscore_numbers(item, `${node_path}[${idx}]`),
    )
  }
  if (node && typeof node === `object`) {
    return Object.entries(node).flatMap(([key, value]) =>
      find_underscore_numbers(value, node_path ? `${node_path}.${key}` : key),
    )
  }
  return []
}

describe(`YAML data files use plain integers (no underscore separators)`, () => {
  it.each(yaml_files)(`%s`, (rel_path) => {
    const data = parse_yaml(readFileSync(path.join(repo_root, rel_path), `utf-8`))
    const offenders = find_underscore_numbers(data, ``)
    expect(offenders, `${rel_path} has underscore-separated numbers`).toEqual([])
  })
})
