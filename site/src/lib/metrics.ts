import type { CellVal } from 'svelte-widgets/table'
import { format_duration, format_num } from 'svelte-widgets/format'
import { capitalize } from 'matterviz/labels'
import { is_finite_number } from 'matterviz/utils'
import { is_invalid, sort_table_rows } from 'svelte-widgets/table'
import DATASETS from '$pkg/datasets.yml'
import { format_date } from '#lib'
import {
  CDS_COMPONENTS,
  CDS_CONFIG,
  CMDS_CONFIG,
  CPS_CONFIG,
  type CdsPillar,
} from '#lib/combined-scores.svelte.ts'
import { ACTIVE_MODELS, get_pred_file_urls } from '#lib/models.svelte.ts'
import {
  ALL_METRICS,
  DISCOVERY_METRICS,
  DIATOMICS_METRICS,
  HYPERPARAMS,
  MD_METRICS,
  METADATA_COLS,
  REPRO_COLS,
} from '#lib/labels.ts'
import type {
  Cost,
  ModelMetadata,
  Reproducibility,
  TargetType,
} from '#lib/schema/model.d.ts'
import {
  OPENNESS_PARTS,
  openness_keys,
  type DiscoverySet,
  type Label,
  type ModelData,
  type Openness,
  type TimedTask,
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

// Wrap a numeric value (and optional unit) in a sortable span, or `n/a` when undefined
const sortable_span = (value: number | undefined, unit = ``): string =>
  value === undefined
    ? `n/a`
    : `<span data-sort-value="${value}">${value}${unit && ` ${unit}`}</span>`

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

// Why a model's score in this column (or, without a label, any of its scores) is not a
// blind test: its task's test set (results or materials) informed training, tuning or
// checkpoint selection. CPS is flagged when any of its weighted tasks is; runtimes and
// memory are not scores and are never flagged.
export function test_set_informed_note(
  model: { test_set_informed?: readonly { tasks: readonly TaskKey[] }[] },
  label?: Label,
): string | undefined {
  const informed = new Set(model.test_set_informed?.flatMap(({ tasks }) => tasks))
  if (
    informed.size === 0 ||
    label?.key.endsWith(`time_multiplier`) ||
    label?.path?.endsWith(`.cost`)
  ) {
    return undefined
  }
  const scored =
    label &&
    new Set(
      label.key === ALL_METRICS.CPS.key
        ? Object.values(CPS_CONFIG)
            .filter(({ weight }) => weight > 0)
            .map(metric_task)
        : [metric_task(label)],
    )
  // MODELING_TASKS order, not YAML order, so notes read the same for every model
  const tasks = (Object.keys(MODELING_TASKS) as TaskKey[]).filter(
    (task) => informed.has(task) && (!scored || scored.has(task)),
  )
  if (tasks.length === 0) return undefined
  const names = new Intl.ListFormat(`en`).format(
    tasks.map((task) => MODELING_TASKS[task].label),
  )
  return `${names} test set${tasks.length > 1 ? `s` : ``} informed this model's development`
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
    const requires_forces =
      [`geo_opt`, `phonons`, `md`].includes(task_key ?? ``) ||
      (task_key === `diatomics` &&
        (label.key.includes(`force`) ||
          label.key === DIATOMICS_METRICS.diatomics_combined_score.key))
    if (model.targets === `E` && requires_forces) {
      return [`${task_name} requires forces; this model predicts only energies.${detail}`]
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

// Append "(higher|lower)=better" hint to a column tooltip where applicable
export const append_better_hint = ({ description, better }: Label): string | undefined =>
  description && better ? `${description} (${better}=better)` : description

// === Inference cost provenance ===
// Speeds are scored as reported on each model's own GPU (never hardware-normalized), so
// every displayed time or speed-weighted score names its GPU and timing source on hover.
const COST_SOURCES: Record<Cost[`source`], string> = {
  runner: `benchmark runner`,
  salvaged: `earlier cluster run`,
  author_reported: `author-reported`,
}
const TIMED_TASKS = [`md`, `diatomics`] as const
const TIMED_SUFFIXES = [`run_time_sec`, `time_multiplier`, `max_gpu_mem_gb`, `max_rss_gb`]

// `<GPU> (<timing source>)` of a task's metrics.<task>.cost, undefined when untimed
export function cost_tag(model: object, task: TimedTask): string | undefined {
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

type MetricsRowData = Pick<ModelData, `org_logos` | `authors`> & {
  model_key: string
  model_name: string
  Model: string
  CPS: ModelData[`CPS`]
  model: ModelData
  class?: string
  Links: Record<`paper` | `repo` | `pr_url` | `checkpoint`, string | null> & {
    pred_files: { files: ReturnType<typeof get_pred_file_urls>; name: string }
  }
  [key: string]: CellVal | ModelData[`org_logos` | `authors`]
}

const metadata_labels = [...Object.values(HYPERPARAMS), ...Object.values(METADATA_COLS)]

export function assemble_row_data(
  discovery_set: DiscoverySet,
  model_filter: (model: ModelData) => boolean,
  filter_matches: (model: ModelData) => boolean = () => true,
  models: ModelData[] = ACTIVE_MODELS, // injectable for tests
): MetricsRowData[] {
  const license_str = (license: string, url: string | null | undefined) =>
    url?.startsWith(`http`)
      ? `<a href="${url}" target="_blank" rel="noopener noreferrer" title="View license">${license}</a>`
      : `<span title="License file not available">${license}</span>`

  const filtered_models = models.filter(
    (model) => model_filter(model) && filter_matches(model),
  )

  const metric_num = (model: ModelData, label: Label) =>
    get_nested_number(model, label_data_path(label))
  const finite_positive = (value: unknown): value is number =>
    is_finite_number(value) && value > 0
  // t/t_min columns: wall time relative to the fastest model in the current
  // filtered view (roster-dependent, so computed here rather than stored on models)
  const time_multiplier = (run_time_label: Label) => {
    const fastest = Math.min(
      ...filtered_models
        .map((model) => metric_num(model, run_time_label))
        .filter(finite_positive),
    )
    return (model: ModelData) => {
      const run_time = metric_num(model, run_time_label)
      return finite_positive(run_time) ? run_time / fastest : undefined
    }
  }
  const md_time_multiplier = time_multiplier(MD_METRICS.md_run_time_sec)
  const diatomics_time_multiplier = time_multiplier(
    DIATOMICS_METRICS.diatomics_run_time_sec,
  )
  const all_metrics = filtered_models.map((model) => {
    const { license, metrics } = model
    const targets = model.targets.replaceAll(/_(?<char>.)/g, `<sub>$<char></sub>`)
    const targets_str = `<span title="${targets_tooltips[model.targets]}">${targets}</span>`

    const code_license = license_str(license.code, license.code_url)
    const checkpoint_license = license_str(license.checkpoint, license.checkpoint_url)

    const r_cut = model.hyperparams?.architecture?.graph_construction_radius

    const { ase_optimizer, max_steps, max_force, cell_filter } =
      model.hyperparams?.evaluation ?? {}
    const { n_layers } = model.hyperparams?.architecture ?? {}
    const kappa_dx = model.hyperparams?.evaluation?.kappa?.displacement_distance
    const cell_filter_display = cell_filter?.replace(/CellFilter$/, ``)
    const diatomics_metrics = metrics?.diatomics ?? null
    const excluded_formula_reasons = diatomics_metrics?.excluded_formula_reasons ?? {}
    // group excluded formulas by reason for a compact tooltip like
    // "Diatomics metrics exclude A-A, B-B due to <reason>; C-C due to <other>"
    let name_markers = ``
    if (Object.keys(excluded_formula_reasons).length > 0) {
      const formulas_by_reason = Map.groupBy(
        Object.entries(excluded_formula_reasons),
        ([, reason]) => reason,
      )
      const exclusion_note = escape_html(
        `Diatomics metrics exclude ${[...formulas_by_reason]
          .map(
            ([reason, entries]) =>
              `${entries.map(([formula]) => formula).join(`, `)}${reason ? ` due to ${reason}` : ``}`,
          )
          .join(`; `)}`,
      )
      // the table sanitizer keeps only class/title/href/target/rel, so no role or aria-label
      name_markers = `<span class="excluded" title="${exclusion_note}">*</span>`
    }
    // one † per model, not per score: affected scores are set in italics instead
    const informed = test_set_informed_note(model)
    if (informed) {
      const note = escape_html(`${informed} (click for the evidence)`)
      name_markers += `<a class="informed" href="/models/${model.model_key}#test-set-informed" title="${note}">†</a>`
    }

    const row: MetricsRowData = {
      model_key: model.model_key,
      model_name: model.model_name,
      model,
      Model: `<a title="Version: ${model.model_version ?? `unknown`}" href="/models/${model.model_key}" data-sort-value="${model.model_name}">${model.model_name}</a>${name_markers}`,
      ...Object.fromEntries(
        Object.values(ALL_METRICS).map((label) => [
          label.key,
          metric_value(model, label, discovery_set),
        ]),
      ),
      CPS: model.CPS,
      // computed after the spreads so they override the (pathless) spread entries
      [MD_METRICS.md_time_multiplier.key]: md_time_multiplier(model),
      [DIATOMICS_METRICS.diatomics_time_multiplier.key]: diatomics_time_multiplier(model),
      'Training Set': format_train_set(model.training_sets, model),
      [REPRO_COLS.md.key]: repro_cell_html(model, `md`),
      [REPRO_COLS.diatomics.key]: repro_cell_html(model, `diatomics`),
      [HYPERPARAMS.model_params.key]:
        `<span title="${format_num(model.model_params, `,`)} trainable model parameters" data-sort-value="${model.model_params}">${format_num(model.model_params)}</span>`,
      [HYPERPARAMS.ase_optimizer.key]: ase_optimizer ?? `n/a`,
      [HYPERPARAMS.max_steps.key]: sortable_span(max_steps),
      [HYPERPARAMS.max_force.key]: sortable_span(max_force),
      [HYPERPARAMS.cell_filter.key]: cell_filter_display
        ? `<span data-sort-value="${cell_filter}">${cell_filter_display}</span>`
        : `n/a`,
      [HYPERPARAMS.n_layers.key]: sortable_span(n_layers),
      Targets: targets_str,
      [METADATA_COLS.benchmark_added.key]:
        `<span title="${model.dates.benchmark_added ? format_date(model.dates.benchmark_added) : `Unknown`}" data-sort-value="${new Date(model.dates.benchmark_added ?? ``).getTime()}">${model.dates.benchmark_added ?? `n/a`}</span>`,
      Links: {
        paper: model.paper ?? model.doi,
        repo: model.repo,
        pr_url: model.pr_url,
        checkpoint: model.checkpoint_url,
        pred_files: { files: get_pred_file_urls(model), name: model.model_name },
      },
      [METADATA_COLS.checkpoint_license.label]: checkpoint_license,
      [METADATA_COLS.code_license.label]: code_license,
      [HYPERPARAMS.graph_construction_radius.key]: sortable_span(r_cut, `Å`),
      [HYPERPARAMS.displacement_distance.key]: sortable_span(kappa_dx, `Å`),
      org_logos: model.org_logos,
      authors: model.authors,
    }
    for (const label of metadata_labels) {
      if (is_invalid(row[label.key]) || row[label.key] === `n/a`) {
        row[label.key] =
          `<span data-title="${escape_html(missing_metric_reason(model, label))}">n/a</span>`
      }
    }
    return row
  })

  // Sort by combined performance score (descending)
  return all_metrics.toSorted((row1, row2) => {
    const score1 = row1.CPS ?? Number.NaN
    const score2 = row2.CPS ?? Number.NaN
    // NaN scores sort to the bottom
    if (Number.isNaN(score1)) return Number.isNaN(score2) ? 0 : 1
    return Number.isNaN(score2) ? -1 : score2 - score1
  })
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

// === Reproducibility ===
// Leaderboard Reproducible cell for rerun checks of registered task results
// (metrics.<task>.reproducibility): status text, sort rank (unchecked last) and color
const REPRO_CELLS: Record<Reproducibility[`status`], [string, number, string]> = {
  reproduced: [`✓ Reproduced`, 0, `inherit`],
  inconclusive: [`? Inconclusive`, 1, `var(--text-secondary)`],
  drifted: [`≠ Drifted`, 2, `var(--warning)`],
}
export function repro_cell_html(model: ModelData, task: TimedTask): string {
  const repro = model.metrics?.[task]?.reproducibility
  if (!repro) {
    return `<span title="No rerun check yet" data-sort-value="3" style="color: var(--text-secondary)">not checked</span>`
  }
  const { status, cause, note } = repro
  const [text, rank, color] = REPRO_CELLS[status]
  const title = `Rerun ${status}${status === `reproduced` ? ` within 0.1%` : ``}${cause ? ` (${cause.replaceAll(`_`, ` `)})` : ``}${note ? `: ${note}` : ``}`
  return `<span title="${escape_html(title)}" data-sort-value="${rank}" style="white-space: nowrap; color: ${color}">${text}</span>`
}
