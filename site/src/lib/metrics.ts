import type { CellVal } from 'svelte-widgets/table'
import { format_duration, format_num } from 'svelte-widgets/format'
import { capitalize } from 'matterviz/labels'
import { is_finite_number } from 'matterviz/utils'
import { sort_table_rows } from 'svelte-widgets/table'
import DATASETS from '$pkg/datasets.yml'
import {
  CDS_COMPONENTS,
  CDS_CONFIG,
  CMDS_CONFIG,
  CPS_CONFIG,
  type CdsPillar,
} from '#lib/combined-scores.svelte.ts'
import {
  ALL_METRICS,
  DISCOVERY_METRICS,
  DIATOMICS_METRICS,
  MD_METRICS,
} from '#lib/labels.ts'
import type {
  ArchitectureType,
  Cost,
  ModelMetadata,
  TargetType,
} from '#lib/schema/model.d.ts'
import {
  OPENNESS_PARTS,
  openness_keys,
  type DiscoverySet,
  type Label,
  type ModelData,
  type Openness,
} from '#lib/types.ts'
import MODELING_TASKS from '$pkg/modeling-tasks.yml'
import { escape_html, strip_html } from 'svelte-widgets/utils'
import { get_value_at_path } from 'svelte-widgets/json-tree/utils'

export const targets_tooltips: Record<TargetType, string> = {
  E: `Energy`,
  EF_G: `Energy with gradient-based forces`,
  EF_D: `Energy with direct forces`,
  EFS_G: `Energy with gradient-based forces and stress`,
  EFSH_G: `Energy with gradient-based forces, stress, and Hessian`,
  EFS_D: `Energy with direct forces and stress`,
  EFS_GM: `Energy with gradient-based forces, stress, and magmoms`,
  EFS_DM: `Energy with direct forces, stress, and magmoms`,
} as const

export const architecture_labels: Record<ArchitectureType, string> = {
  gnn: `GNN`,
  transformer: `Transformer`,
  random_forest: `Random forest`,
  fingerprint: `Fingerprint`,
  bayesian_optimization: `Bayesian optimization`,
  unknown: `Unknown`,
}

export const model_role_from_targets = (targets: TargetType) =>
  targets === `E`
    ? { label: `Energy predictor`, title: `Structure-to-energy predictor (no forces)` }
    : { label: `Interatomic potential`, title: `Force-capable interatomic potential` }

// e.g. `Open source code, open training data, closed weights`
export const openness_text = (openness: Openness): string =>
  capitalize(
    openness_keys
      .map((key) => `${openness[key] ? `open` : `closed`} ${OPENNESS_PARTS[key]}`)
      .join(`, `),
  )

export const discovery_task_tooltips: Record<
  ModelMetadata[`train_task`] | ModelMetadata[`test_task`],
  string
> = {
  RP2RE: `relaxed prototype to relaxed energy`,
  RS2RE: `relaxed structure to relaxed energy`,
  S2E: `structure to energy`,
  S2RE: `structure to relaxed energy`,
  S2EF: `structure to energy, force`,
  S2EFS: `structure to energy, force, stress`,
  S2EFSM: `structure to energy, force, stress, magmoms`,
  IP2E: `initial prototype to energy`,
  IS2E: `initial structure to energy`,
  IS2RE: `initial structure to relaxed energy`,
  'IS2RE-SR': `initial structure to relaxed energy with structure relaxation`,
} as const

// empty path returns undefined, not the whole model
export const get_nested_value = (model: object, dotted_path: string): unknown =>
  dotted_path ? get_value_at_path(model, dotted_path) : undefined

export function get_nested_number(
  model: ModelData,
  dotted_path: string,
): number | undefined {
  const value = get_nested_value(model, dotted_path)
  return typeof value === `number` ? value : undefined
}

// Build dot-separated data access path from a label, preferring `property` (actual
// data field name) over `key` when the two differ
export const label_data_path = (label: Label | undefined): string =>
  `${label?.path ?? ``}.${label?.property ?? label?.key ?? ``}`.replace(/^\./, ``)

export const metric_data_path = (
  label: Label,
  discovery_set: DiscoverySet = `unique_prototypes`,
): string =>
  label.path === DISCOVERY_METRICS.F1.path
    ? `metrics.discovery.${discovery_set}.${label.property ?? label.key}`
    : label_data_path(label)

export const metric_value = (
  model: ModelData,
  label: Label,
  discovery_set: DiscoverySet = `unique_prototypes`,
): unknown => get_nested_value(model, metric_data_path(label, discovery_set))

export type TaskKey = keyof NonNullable<ModelData['metrics']>

// The modeling task a metric column reports on (metrics.<task>.…); none for CPS
export function metric_task(label: Pick<Label, `key` | `path`>): TaskKey | undefined {
  const raw_task =
    label.path?.split(`.`)[1] ??
    (label.key === MD_METRICS.md_time_multiplier.key
      ? `md`
      : label.key === DIATOMICS_METRICS.diatomics_time_multiplier.key
        ? `diatomics`
        : undefined)
  return raw_task && Object.hasOwn(MODELING_TASKS, raw_task)
    ? (raw_task as TaskKey)
    : undefined
}

// Put shared availability notes after the task reasons, once per combined score.
export function missing_metric_reason(model: ModelData, metric: Label): string {
  const notes = new Set<string>()

  // Explain absent results using declared task status before inferring capability.
  function reasons_for(label: Label): string[] {
    const is_cps = label.key === ALL_METRICS.CPS.key
    const task_key = metric_task(label)
    if (!task_key && !is_cps) {
      return [`${strip_html(label.label)}: not reported.`]
    }

    const task_name = task_key ? MODELING_TASKS[task_key].label : `CPS`
    const task_data = task_key ? model.metrics?.[task_key] : undefined
    const detail = task_data?.reason ? ` ${task_data.reason}` : ``
    if (task_data?.status === `not_applicable`) {
      return [`${task_name}: unsupported.${detail}`]
    }
    const is_relaxation_cost = label.path === `metrics.discovery.cost`
    const requires_forces =
      is_relaxation_cost ||
      [`geo_opt`, `phonons`, `md`].includes(task_key ?? ``) ||
      (task_key === `diatomics` &&
        (label.key.includes(`force`) ||
          label.key === DIATOMICS_METRICS.diatomics_combined_score.key))
    if (model.targets === `E` && requires_forces) {
      const force_task = is_relaxation_cost ? MODELING_TASKS.geo_opt.label : task_name
      return [
        `${force_task} requires forces; this model predicts only energies.${detail}`,
      ]
    }

    const property = label.property ?? label.key
    const cost_name = label.key.endsWith(`time_multiplier`)
      ? `positive runtime`
      : property === `run_time_sec`
        ? `runtime`
        : [`max_rss_gb`, `max_gpu_mem_gb`].includes(property)
          ? `peak memory`
          : undefined
    const has_results =
      task_data &&
      Object.keys(task_data).some((key) => key !== `status` && key !== `reason`)
    let status = has_results ? `incomplete results` : `no results reported`
    if (cost_name) status = `${cost_name} not reported`
    else if (task_data?.status === `pending`) status = `evaluation pending`
    else if (task_data?.status === `not_available`) status = `results unavailable`
    else if (is_cps || (has_results && property === `combined_score`)) {
      const components: Label[] =
        is_cps || task_key === `md`
          ? Object.values(is_cps ? CPS_CONFIG : CMDS_CONFIG).filter(
              ({ weight }) => weight > 0,
            )
          : Object.entries(CDS_COMPONENTS).flatMap(([pillar, entries]) =>
              CDS_CONFIG[pillar as CdsPillar].weight > 0
                ? entries.map(({ key }) => ({
                    key,
                    label: key,
                    path: `metrics.diatomics${key === `run_time_sec` ? `.cost` : ``}`,
                    description: ``,
                  }))
                : [],
            )
      const missing = components.filter((component) => {
        const value = metric_value(model, component)
        return (
          !is_finite_number(value) ||
          ((component.property ?? component.key) === `run_time_sec` && value <= 0)
        )
      })
      return missing.length
        ? missing.flatMap(reasons_for)
        : [`${label.label}: invalid components or weights.${detail}`]
    }
    notes.add(
      model.license.checkpoint === `unreleased`
        ? `Model weights are not publicly available.`
        : `Contributions welcome to add missing ${cost_name ? `timing or memory data` : `model predictions`}.`,
    )
    return [`${task_name}: ${status}.${cost_name ? `` : detail}`]
  }

  return [...new Set(reasons_for(metric)), ...notes].join(` `)
}

// === Inference cost provenance ===
// Speeds are scored as reported on each model's own GPU (never hardware-normalized), so
// every displayed time or speed-weighted score names its GPU and timing source on hover.
const COST_SOURCES: Record<Cost[`source`], string> = {
  runner: `benchmark runner`,
  salvaged: `earlier cluster run`,
  author_reported: `author-reported`,
  retimed: `separate timing run`,
  estimated: `extrapolated from a shorter run`,
}
const TIMED_TASKS = [`md`, `diatomics`, `discovery`] as const
const TIMED_SUFFIXES = [`run_time_sec`, `time_multiplier`, `max_gpu_mem_gb`, `max_rss_gb`]

// `<GPU> (<timing source>)` of a task's metrics.<task>.cost, undefined when untimed
export function cost_tag(
  model: object,
  task: (typeof TIMED_TASKS)[number],
): string | undefined {
  const { source, hardware, run_time_sec }: Partial<Cost> =
    get_nested_value(model, `metrics.${task}.cost`) ?? {}
  if (!source || run_time_sec === undefined) return undefined
  return `${hardware} (${COST_SOURCES[source]})`
}

// A metric value as shown in cards and tables: durations for seconds, else the label's format
export const format_metric = (
  value: number,
  { unit, format }: Pick<Label, `unit` | `format`>,
): string => (unit === `s` ? format_duration(value) : format_num(value, format))

// Tooltip naming the timing GPU of a model's time/memory value or speed-weighted score
// (only while Speed has weight), undefined for metrics independent of inference speed
export function cost_annotation(
  model: object,
  { key }: Pick<Label, `key`>,
): string | undefined {
  const scored =
    key === MD_METRICS.md_combined_score.key && CMDS_CONFIG.run_time_sec.weight > 0
      ? `md`
      : key === DIATOMICS_METRICS.diatomics_combined_score.key &&
          CDS_CONFIG.speed.weight > 0
        ? `diatomics`
        : undefined
  const task =
    scored ??
    TIMED_TASKS.find((timed) =>
      TIMED_SUFFIXES.some((suffix) => key === `${timed}_${suffix}`),
    )
  const tag = task && cost_tag(model, task)
  return (
    tag &&
    `${scored ? `Speed subscore timed` : `Timed`} on ${tag}, not normalized across hardware`
  )
}

export function training_set_link(key: string) {
  if (!Object.hasOwn(DATASETS, key)) {
    throw new Error(`Training set ${key} not found in DATASETS`)
  }
  const { name, slug, n_structures, n_materials } = DATASETS[key]
  const structures =
    n_structures === null ? `unknown number of` : format_num(n_structures, `,`)
  const materials =
    n_materials == null
      ? `; material count not reported`
      : ` from ${format_num(n_materials, `,`)} materials`
  return {
    text: key,
    href: `/data/${slug}`,
    title: `${name}: ${structures} structures${materials}`,
  }
}

// the training data of 30+ models (their names' -OAM suffix): cells show it as one OAM
// label, with each dataset still listed in the tooltip
const OAM_SETS = [`OMat24`, `sAlex`, `MPtrj`]

export function format_train_set(
  model_train_sets: string[],
  model: Pick<ModelData, `n_training_structures` | `n_training_materials`>,
): string {
  const { n_training_structures, n_training_materials } = model

  const links = model_train_sets.map(training_set_link)
  const tooltip = links.map(({ title }) => escape_html(title))

  // render `_x` dataset-key suffixes as subscripts, e.g. ω_q -> ω<sub>q</sub>
  const sub = (key: string) =>
    key.replaceAll(/_(?<subscript>\w+)/g, `<sub>$<subscript></sub>`)
  const is_oam = OAM_SETS.every((key) => model_train_sets.includes(key))
  const dataset_links = [
    ...(is_oam ? [`OAM`] : []),
    ...links
      .filter(({ text }) => !is_oam || !OAM_SETS.includes(text))
      .map(
        ({ text, href }) =>
          `<a href="${escape_html(href)}">${sub(escape_html(text))}</a>`,
      ),
  ].join(`+`)
  const new_line = `&#013;` // Line break that works in title attribute
  const dataset_tooltip =
    tooltip.length > 1 ? `${new_line}• ${tooltip.join(`${new_line}• `)}` : ``
  if (n_training_materials == null || n_training_structures == null) {
    return `<span title="Training set size not fully reported${new_line}${tooltip.join(new_line)}">n/a <small>${dataset_links}</small></span>`
  }

  const same_count = n_training_materials === n_training_structures
  const title = same_count
    ? `${format_num(n_training_materials, `,`)} materials in training set${new_line}${dataset_tooltip}`
    : `${format_num(n_training_materials, `,`)} materials in training set ` +
      `(${format_num(n_training_structures, `,`)} structures counting all DFT relaxation ` +
      `frames per material)${dataset_tooltip}`
  const sort_value = same_count
    ? n_training_materials
    : n_training_materials || n_training_structures
  const structure_count = same_count
    ? ``
    : ` <small>(${format_num(n_training_structures)})</small>`

  return (
    `<span title="${title}" data-sort-value="${sort_value}">` +
    `${format_num(n_training_materials)}${structure_count} ` +
    `<small>${dataset_links}</small></span>`
  )
}

// Sort models by a dotted metric path (`Model` sorts by name); missing values sink either way
export const sort_models = (
  models: ModelData[],
  sort_by: string,
  order: `asc` | `desc`,
): ModelData[] =>
  sort_table_rows(
    models.map((model) => ({
      model,
      value: (sort_by === `Model`
        ? model.model_name
        : get_nested_value(model, sort_by)) as CellVal,
    })),
    [{ column: `value`, dir: order }],
  ).map(({ model }) => model)
