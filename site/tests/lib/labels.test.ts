import { format_num } from 'svelte-widgets/format'
import { DEFAULT_CDS_CONFIG, DEFAULT_CMDS_CONFIG } from '#lib/combined-scores.svelte.ts'
import {
  ALL_METRICS,
  DIATOMICS_METRICS,
  GEO_OPT_SYMMETRY_METRICS,
  HYPERPARAMS,
  MD_METRICS,
  METADATA_COLS,
  format_property_path,
  format_relative_time,
  get_org_logo,
  MONOCHROME_LOGOS,
  plain_label,
} from '#lib/labels.ts'
import { MODELS } from '#lib/models.svelte.ts'
import { Meta, Microsoft } from 'svelte-widgets/icons'
import { describe, expect, it } from 'vite-plus/test'
import { parse_yaml } from 'svelte-widgets/yaml'
import { readdirSync, readFileSync } from 'node:fs'
import reference_summary from '#figs/benchmark-reference-summary.json'
import path from 'node:path'

it.each([
  [`E<sub>MAE</sub>`, `E_MAE`],
  [`R<sup>2</sup>`, `R^2`],
  [`t/t<sub>min</sub>`, `t/t_min`],
  [`Σ<sub>=</sub> 10<sup>-2</sup>`, `Σ_= 10^-2`],
  [`<span title="x">CPS</span>`, `CPS`],
  [`Params`, `Params`],
])(`plain_label(%s) = %s`, (label, expected) => {
  expect(plain_label(label)).toBe(expected)
})

// a tooltip that only repeats its label is noise: omit the description instead
it.each(
  [ALL_METRICS, METADATA_COLS, HYPERPARAMS].flatMap((group) =>
    Object.values(group).flatMap(({ label, description }) =>
      description ? [[plain_label(label), plain_label(description)]] : [],
    ),
  ),
)(`%s description adds information beyond its label`, (label, description) => {
  const norm = (text: string) =>
    text.toLowerCase().replace(/^(?:number|name) of (?:the )?/, ``)
  expect(norm(description)).not.toBe(norm(label))
})

// the optimizer and cell-filter tooltips list the allowed values, so they must track
// every enum the model schema declares for those keys
const model_schema = parse_yaml(
  readFileSync(
    path.resolve(import.meta.dirname, `../../../tests/model-schema.yml`),
    `utf8`,
  ),
)
const schema_enums = (node: unknown, key: string): unknown[][] => {
  if (!node || typeof node !== `object`) return []
  return Object.entries(node).flatMap(([child_key, child]) => {
    const own = child_key === key ? [(child as { enum?: unknown[] }).enum ?? []] : []
    return [...own, ...schema_enums(child, key)]
  })
}
it.each([
  [`struct_optimizer`, /\((?<values>.+)\)/],
  [`cell_filter`, /\((?<values>.+) for a fixed cell\)/],
] as const)(`%s description lists exactly the schema enum values`, (key, pattern) => {
  const listed = HYPERPARAMS[key].description
    ?.match(pattern)
    ?.groups?.values.split(/, | or /)
  const enums = schema_enums(model_schema, key)
  expect(enums.length).toBeGreaterThan(0)
  for (const values of enums) {
    expect(listed).toEqual(values.filter((value) => value !== null))
  }
})

describe(`format_property_path`, () => {
  it.each([
    // Direct properties
    [`model_params`, `Params`],
    [`dates.benchmark_added`, `dates > Added`],
    [`n_estimators`, `Estimators`],
    [`unknown_property`, `unknown property`],
    // Discovery metrics
    [`discovery.unique_prototypes.F1`, `Discovery > Unique Prototypes > F1`],
    [`discovery.full_test_set.RMSE`, `Discovery > Full Test Set > RMSE`],
    [`discovery.unique_prototypes.Precision`, `Discovery > Unique Prototypes > Prec`],
    // Hyperparams
    [`hyperparams.training.learning_rate`, `Hyperparams > training > LR`],
    [
      `hyperparams.architecture.graph_construction_radius`,
      `Hyperparams > architecture > r<sub>cut</sub>`,
    ],
    [
      `hyperparams.architecture.max_neighbors`,
      `Hyperparams > architecture > Max neighbors`,
    ],
    [
      `hyperparams.upstream_config.custom_param`,
      `Hyperparams > upstream config > custom param`,
    ],
    // Geo-opt metrics
    [`geo_opt.rmsd_auc`, `Geometry Optimization > RMSD AUC`],
    // Phonon metrics
    [`phonons.kappa_103.κ_SRME`, `Phonons > κ<sub>SRME</sub>`],
    [`phonons.other.property`, `Phonons > other > property`],
    // Generic paths
    [`category.subcategory.property`, `category > subcategory > property`],
    [`category.value_1e-5.property`, `category > value 10<sup>-5</sup> > property`],
    // Edge cases
    [``, ``],
    [`..`, ``],
    [`.`, ``],
  ])(`formats '%s' → '%s'`, (input: string, expected: string) => {
    expect(format_property_path(input)).toBe(expected)
  })
})

describe(`get_org_logo`, () => {
  const src_logo = (name: string, src: string, monochrome = false) => ({
    name,
    src,
    monochrome,
  })

  it.each([
    [`Google DeepMind`, src_logo(`Google DeepMind`, `/logos/google-deepmind.svg`, true)],
    [`FAIR at Meta`, { name: `FAIR at Meta`, icon: Meta }],
    // substring match returns the canonical org name, not the full affiliation
    [
      `Microsoft Research AI for Science`,
      { name: `Microsoft Research`, icon: Microsoft },
    ],
    [
      `Department of Energy Science, Sungkyunkwan University`,
      src_logo(`Sungkyunkwan University`, `/logos/sungkyunkwan-university.svg`),
    ],
    // case-insensitive match
    [`deepmd-kit team`, src_logo(`DeePMD`, `/logos/deepmd.svg`, true)],
    [`Some unknown university`, undefined],
    [``, undefined],
  ])(`returns correct logo data for '%s'`, (input: string, expected: unknown) => {
    expect(get_org_logo(input)).toStrictEqual(expected)
  })

  it(`resolves a logo for every model author's affiliation`, () => {
    const affiliations = MODELS.flatMap(({ authors }) =>
      authors.map(({ affiliation }) => affiliation ?? ``),
    )
    expect(affiliations.filter((aff) => aff && !get_org_logo(aff))).toEqual([])
  })

  // currentColor logos must be flagged so Logo.svelte inverts them on dark, and no
  // logo may be pure white, which is invisible when opened as a file
  it(`flags exactly the currentColor logos as monochrome`, () => {
    const logos = readdirSync(`static/logos`).map((file) => ({
      src: `/logos/${file}`,
      svg: readFileSync(`static/logos/${file}`, `utf8`),
    }))
    const uses_current_color = logos.filter(({ svg }) => svg.includes(`currentColor`))
    expect(new Set(uses_current_color.map(({ src }) => src))).toEqual(MONOCHROME_LOGOS)
    const white_only = logos.filter(({ svg }) => {
      const colors = new Set(
        [
          ...svg.matchAll(
            /(?:fill|stroke|stop-color)\s*[:=]\s*"?\s*(?<color>#[0-9a-f]{3,8}|[a-z]+)/gi,
          ),
        ]
          .map(({ groups }) => groups?.color.toLowerCase())
          .filter((color) => color !== `none`),
      )
      return (
        colors.size > 0 &&
        [...colors].every((color) => [`#fff`, `#ffffff`, `white`].includes(color ?? ``))
      )
    })
    expect(white_only.map(({ src }) => src)).toEqual([])
  })
})

it.each([
  [`2024-01-15T14:25:00Z`, `5m ago`],
  [`2024-01-01`, `2w 14h 30m ago`], // date-only strings parse as UTC midnight
  [`2022-11-20`, `1y 1mo 3w ago`],
  [`2024-02-01T08:05:00Z`, `2w 2d 17h from now`],
  [undefined, `N/A`],
  [`not a date`, `N/A`],
])(`format_relative_time(%s) relative to 2024-01-15T14:30Z is '%s'`, (date, expected) => {
  expect(format_relative_time(date, Date.parse(`2024-01-15T14:30:00Z`))).toBe(expected)
})

// descriptions quote the live default weights (rounded) and the CDS element roster size
const { vdos_error, adf_error, pressure_wasserstein, run_time_sec } = DEFAULT_CMDS_CONFIG
const { accuracy, geometry, physicality, speed } = DEFAULT_CDS_CONFIG
it.each([
  [
    MD_METRICS.md_combined_score,
    [
      [vdos_error, `ΔvDOS (%)`],
      [adf_error, `ΔADF (%)`],
      [pressure_wasserstein, `pressure W1 (%)`],
      [run_time_sec, `log-scaled, %)`],
    ],
  ],
  [
    DIATOMICS_METRICS.diatomics_combined_score,
    [
      [accuracy, `MAE, %)`],
      [geometry, `vs PBE, %)`],
      [physicality, `tortuosity, %)`],
      [speed, `log-scaled, %;`],
    ],
  ],
] as const)(`$label description quotes default weights`, (label, snippets) => {
  for (const [{ weight }, snippet] of snippets)
    expect(label.description).toContain(
      snippet.replace(`%`, `${Math.round(weight * 100)}%`),
    )
})
it(`CDS description quotes the scored element count`, () => {
  expect(DIATOMICS_METRICS.diatomics_combined_score.description).toContain(
    `fraction of 87 benchmark elements`,
  )
})

it.each(Object.values(MD_METRICS))(
  `$key label points at metrics.md and has correct direction`,
  (label) => {
    // t/t_min is computed per table view in assemble_row_data, not read from models
    const cost_keys = [`md_run_time_sec`, `md_max_gpu_mem_gb`, `md_max_rss_gb`]
    const expected_path =
      label.key === `md_time_multiplier`
        ? undefined
        : `metrics.md${cost_keys.includes(label.key) ? `.cost` : ``}`
    expect(label.path).toBe(expected_path)
    // combined_score (CMDS) is a score (higher=better); the rest are errors (lower)
    expect(label.better).toBe(label.key === `combined_score` ? `higher` : `lower`)
  },
)

// symmetry fractions show at most one decimal (YAMLs store 4, some more)
it.each([
  [0.74731771, `74.7%`],
  [0.0498, `5%`],
  [0.0009, `0.1%`],
])(`symmetry columns format %s as %s`, (value, expected) => {
  for (const { format } of Object.values(GEO_OPT_SYMMETRY_METRICS)) {
    expect(format_num(value, format)).toBe(expected)
  }
})

it(`MD cost descriptions state how many DynaMat systems are scored`, () => {
  const descriptions = [
    ...Object.values(MD_METRICS),
    DEFAULT_CMDS_CONFIG.run_time_sec,
  ].map(({ description }) => description ?? ``)
  const counts = descriptions.flatMap(
    (text) => text.match(/\d+(?= scored DynaMat)/g) ?? [],
  )
  expect(counts).toHaveLength(4)
  expect(new Set(counts)).toEqual(new Set([String(reference_summary.md_systems.length)]))
})
