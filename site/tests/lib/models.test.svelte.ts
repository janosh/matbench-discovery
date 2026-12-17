import DATASETS from '$pkg/datasets.yml'
import { CPS_CONFIG, DEFAULT_CPS_CONFIG } from '#lib/combined-scores.svelte.ts'
import { attach_style, order_models } from '#lib/fig-helpers.ts'
import { ALL_METRICS } from '#lib/labels.ts'
import {
  ACTIVE_MODELS,
  ALL_TRAINING_SETS,
  calculate_training_sizes,
  get_pred_file_urls,
  make_table_filters,
  MODEL_METADATA_PATHS,
  MODELS,
  successor_chain,
  update_models_cps,
} from '#lib/models.svelte.ts'
import type { ModelData, Openness } from '#lib/types.ts'
import { per_element_each_errors as per_elem_each_errors } from '#lib/per-element-errors.ts'
import { parse_yaml } from 'svelte-widgets/yaml'
import { readdirSync, readFileSync } from 'node:fs'
import path from 'node:path'
import { afterEach, describe, expect, it } from 'vite-plus/test'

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
})

describe(`get_pred_file_urls`, () => {
  it(`lists every task file with its size, incl. force sets, skipping missing urls`, () => {
    const [base_model] = MODELS
    if (!base_model) throw new Error(`no models`)
    const file = (id: number, size?: number) => ({
      name: `f${id}`,
      url: `https://figshare.com/files/${id}`,
      size,
    })
    const kappa_scores = {
      κ_SRME: 0.1,
      κ_SRE: 0.1,
      κ_SRD: 0,
      κ_failure_rate: 0,
      imaginary_mode_rate: 0,
      spectrum_w1: null,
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
          // only symprec=1e-2 has an analysis file, so 1e-5 must be skipped
          'symprec=1e-2': {
            n_sym_ops_mae: 2,
            symmetry_decrease: 0.1,
            symmetry_match: 0.8,
            symmetry_increase: 0.1,
            symmetry_lateral: 0,
            n_structures: 256963,
            analysis_file: file(7, 1349063),
          },
        },
        phonons: {
          kappa_103: {
            ...kappa_scores,
            pred_file: file(2),
            force_file: file(3, 49427958),
            harmonic: {
              phonon_file: file(4),
              force_file: file(5),
              run_info_file: file(6),
            },
          },
        },
      },
    }
    expect(get_pred_file_urls(model)).toEqual([
      { name: `Discovery: WBM formation energies`, url: file(1).url, size: 1315780 },
      {
        name: `Geometry Optimization: relaxed WBM structures`,
        url: file(8).url,
        size: undefined,
      },
      {
        name: `Geometry Optimization: material ID index`,
        url: file(9).url,
        size: undefined,
      },
      {
        name: `Geometry Optimization: symmetry analysis at symprec=1e-2`,
        url: file(7).url,
        size: 1349063,
      },
      {
        name: `Phonons: κ-103 thermal conductivities and frequencies`,
        url: file(2).url,
        size: undefined,
      },
      {
        name: `Phonons: κ-103 FC2/FC3 HDF5 force sets`,
        url: file(3).url,
        size: 49427958,
      },
      {
        name: `Phonons: harmonic band structures and DOS`,
        url: file(4).url,
        size: undefined,
      },
      {
        name: `Phonons: harmonic FC2 HDF5 force sets`,
        url: file(5).url,
        size: undefined,
      },
    ])
    const geo = model.metrics?.geo_opt
    if (!geo) throw new Error(`missing geometry metrics`)
    geo[`symprec=1e-5`] = geo[`symprec=1e-2`]
    expect(get_pred_file_urls(model).filter(({ url }) => url === file(7).url)).toEqual([
      {
        name: `Geometry Optimization: symmetry analysis at symprec=1e-2 and 1e-5`,
        url: file(7).url,
        size: 1349063,
      },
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

  it.each<{
    training: Record<string, `require` | `exclude`>
    training_sets: string[]
    expected: boolean
  }>([
    // require: only models trained on the dataset
    { training: { MPtrj: `require` }, training_sets: [`MPtrj`], expected: true },
    { training: { MPtrj: `require` }, training_sets: [`OMat24`], expected: false },
    // exclude: only models NOT trained on the dataset
    { training: { OMat24: `exclude` }, training_sets: [`MPtrj`], expected: true },
    {
      training: { OMat24: `exclude` },
      training_sets: [`MPtrj`, `OMat24`],
      expected: false,
    },
    // multiple requires AND together
    {
      training: { MPtrj: `require`, sAlex: `require` },
      training_sets: [`MPtrj`, `sAlex`, `OMat24`],
      expected: true,
    },
    {
      training: { MPtrj: `require`, sAlex: `require` },
      training_sets: [`MPtrj`],
      expected: false,
    },
  ])(
    `training filter $training matches $training_sets -> $expected`,
    ({ training, training_sets, expected }) => {
      const filters = make_table_filters()
      filters.training = training
      expect(filters.matches({ training_sets, openness: OPEN, targets: `EFS_G` })).toBe(
        expected,
      )
    },
  )

  it.each([
    { openness: { S: `require` }, model_openness: OPEN, expected: true },
    {
      openness: { S: `require` },
      model_openness: { ...OPEN, S: false },
      expected: false,
    },
    { openness: { W: `exclude` }, model_openness: { ...OPEN, W: false }, expected: true },
    { openness: { W: `exclude` }, model_openness: OPEN, expected: false },
    {
      openness: { S: `require`, D: `exclude` },
      model_openness: { ...OPEN, D: false },
      expected: true,
    },
  ] as const)(
    `openness filter $openness matches $model_openness -> $expected`,
    ({ openness, model_openness, expected }) => {
      const filters = make_table_filters()
      filters.openness = { ...openness }
      expect(
        filters.matches({
          training_sets: [`MPtrj`],
          openness: model_openness,
          targets: `EFS_G`,
        }),
      ).toBe(expected)
    },
  )

  it.each([
    // default targets filter (require F) hides energy-only models
    { model_targets: `E`, expected: false },
    { model_targets: `EFS_G`, expected: true },
    // exclude magmoms
    { targets: { F: `require`, M: `exclude` }, model_targets: `EFS_GM`, expected: false },
    { targets: { F: `require`, M: `exclude` }, model_targets: `EFS_G`, expected: true },
    // require stress
    { targets: { S: `require` }, model_targets: `EF_G`, expected: false },
    { targets: { S: `require` }, model_targets: `EFSH_G`, expected: true },
    // direct-only force/stress excludes gradient-based and force-less models
    { fs_mode: `direct`, model_targets: `EFS_G`, expected: false },
    { fs_mode: `direct`, model_targets: `EFS_DM`, expected: true },
    { fs_mode: `gradient`, targets: {}, model_targets: `E`, expected: false },
  ] as const)(
    `targets filter $targets/$fs_mode matches $model_targets -> $expected`,
    ({ targets, fs_mode, model_targets, expected }) => {
      const filters = make_table_filters()
      if (targets) filters.targets = { ...targets }
      if (fs_mode) filters.fs_mode = fs_mode
      expect(
        filters.matches({
          training_sets: [],
          openness: OPEN,
          targets: model_targets,
        }),
      ).toBe(expected)
    },
  )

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

  it(`set_training and set_openness cycle require -> exclude -> off`, () => {
    const filters = make_table_filters()
    filters.set_training(`MPtrj`, `require`)
    expect(filters.training.MPtrj).toBe(`require`)
    filters.set_training(`MPtrj`, `exclude`)
    expect(filters.training.MPtrj).toBe(`exclude`)
    filters.set_training(`MPtrj`, `exclude`) // same mode again clears it
    expect(filters.training.MPtrj).toBeUndefined()

    filters.set_openness(`W`, `exclude`)
    expect(filters.openness).toStrictEqual({ W: `exclude` })
    filters.set_openness(`W`, `exclude`)
    expect(filters.openness).toStrictEqual({})
    filters.set_openness(`D`, `require`)
    filters.clear()
    expect(filters.n_active).toBe(0)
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

  it(`walks a multi-hop chain to its newest model`, () => {
    // the it.each above must not pass vacuously, and its invariants can't spot a
    // chain cut short at an intermediate model that is (wrongly) active
    expect(
      MODELS.filter(({ lifecycle }) => lifecycle !== `active`).length,
    ).toBeGreaterThan(0)
    const dpa3_v1 = MODELS.find(({ model_key }) => model_key === `dpa3-v1-mptrj`)
    expect(
      successor_chain(dpa3_v1 ?? {}).map(({ model_key }) => model_key),
    ).toStrictEqual([
      `dpa3-v2-mptrj`,
      `dpa-3.1-mptrj`,
      `dpa-4.0-pro-mptrj`,
      `dpa-4.0.1-pro-mptrj`,
    ])
  })

  it(`rejects unknown and cyclic superseded_by links`, () => {
    expect(() => successor_chain({ superseded_by: `no-such-model` })).toThrow(
      `Unknown superseded_by model_key: no-such-model`,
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

describe(`ALL_TRAINING_SETS`, () => {
  it(`lists only datasets used by at least one model, in datasets.yml order`, () => {
    const used_keys = new Set<string>(MODELS.flatMap((model) => model.training_sets))
    const expected_keys = Object.keys(DATASETS).filter((key) => used_keys.has(key))
    const unknown_used_keys = [...used_keys].filter((key) => !(key in DATASETS))

    expect(ALL_TRAINING_SETS).toStrictEqual(expected_keys)
    expect(unknown_used_keys).toStrictEqual([])
  })
})

// NB: CPS_CONFIG defaults + reactivity are covered in combined-scores.test.ts
describe(`update_models_cps`, () => {
  // several tests below mutate the shared module-level CPS_CONFIG weights
  afterEach(() => {
    for (const [key, part] of Object.entries(DEFAULT_CPS_CONFIG)) {
      CPS_CONFIG[key as keyof typeof CPS_CONFIG].weight = part.weight
    }
    update_models_cps(MODELS, CPS_CONFIG)
  })

  it(`sets CPS to NaN for models missing a required metric`, () => {
    // weights requiring every metric to be present
    CPS_CONFIG.F1.weight = 0.3
    CPS_CONFIG.RMSD.weight = 0.3
    CPS_CONFIG.κ_SRME.weight = 0.4
    update_models_cps(MODELS, CPS_CONFIG)

    // models missing a metric get NaN CPS
    const models_with_nan_cps = MODELS.filter((model) => isNaN(Number(model.CPS)))
    expect(models_with_nan_cps.length).toBeGreaterThan(0)
  })

  it(`computes CPS from the task-level RMSD AUC the table displays`, () => {
    // RMSD is symprec-invariant, so its score lives once at metrics.geo_opt and the
    // table column and CPS read the same value
    expect(ALL_METRICS.RMSD.path).toBe(`metrics.geo_opt`)
    expect(ALL_METRICS.RMSD.key).toBe(`rmsd_auc`)

    const model = {
      metrics: {
        discovery: { unique_prototypes: { F1: 0.8 } },
        geo_opt: { rmsd_auc: 0.8, 'symprec=1e-2': { rmsd: 0.2 } },
        phonons: { kappa_103: { κ_SRME: 0.5 } },
      },
    } as unknown as ModelData
    const rmsd_only_config = {
      ...DEFAULT_CPS_CONFIG,
      F1: { ...DEFAULT_CPS_CONFIG.F1, weight: 0 },
      RMSD: { ...DEFAULT_CPS_CONFIG.RMSD, weight: 1 },
      κ_SRME: { ...DEFAULT_CPS_CONFIG.κ_SRME, weight: 0 },
    }
    update_models_cps([model], rmsd_only_config)
    expect(model.CPS).toBe(0.8)
  })

  // all-NaN arrays compare equal, so the inequalities also require some finite CPS
  it(`different weight configs yield different CPS`, () => {
    // only F1 matters
    CPS_CONFIG.F1.weight = 1.0
    CPS_CONFIG.RMSD.weight = 0.0
    CPS_CONFIG.κ_SRME.weight = 0.0
    update_models_cps(MODELS, CPS_CONFIG)

    const f1_cps_values = MODELS.map((model) => Number(model.CPS))

    // only RMSD matters
    CPS_CONFIG.F1.weight = 0.0
    CPS_CONFIG.RMSD.weight = 1.0
    CPS_CONFIG.κ_SRME.weight = 0.0
    update_models_cps(MODELS, CPS_CONFIG)

    const rmsd_cps_values = MODELS.map((model) => Number(model.CPS))

    expect(f1_cps_values).not.toStrictEqual(rmsd_cps_values)

    CPS_CONFIG.F1.weight = 0.5
    CPS_CONFIG.RMSD.weight = 0
    CPS_CONFIG.κ_SRME.weight = 0.5
    update_models_cps(MODELS, CPS_CONFIG)

    const f1_rmsd_cps_values = MODELS.map((model) => Number(model.CPS))
    expect(f1_rmsd_cps_values).not.toStrictEqual(f1_cps_values)
    expect(f1_rmsd_cps_values).not.toStrictEqual(rmsd_cps_values)
  })
})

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

  it(`attach_style attaches MODELS colors and sorts models by discovery F1 desc`, () => {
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
      expect(model.color).toBe(
        MODELS.find((metadata) => metadata.model_key === model.model_key)?.color,
      )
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
