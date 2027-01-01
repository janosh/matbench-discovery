import type { CellVal } from 'svelte-widgets/table'
import { format_num } from 'svelte-widgets/format'
import { is_finite_number } from 'matterviz/utils'
import { is_missing } from 'svelte-widgets/table'
import { escape_html } from 'svelte-widgets/utils'
import MODELING_TASKS from '$pkg/modeling-tasks.yml'
import { format_date } from '#lib'
import { CMDS_CONFIG, cmds_tie_margin, CPS_CONFIG } from '#lib/combined-scores.svelte.ts'
import {
  ALL_METRICS,
  DIATOMICS_METRICS,
  HYPERPARAMS,
  MD_METRICS,
  MD_RANK,
  METADATA_COLS,
  REPRO_COLS,
  title_case,
} from '#lib/labels.ts'
import {
  format_train_set,
  get_nested_number,
  label_data_path,
  metric_task,
  metric_value,
  missing_metric_reason,
  targets_tooltips,
  type TaskKey,
} from '#lib/metrics.ts'
import { get_pred_file_urls } from '#lib/models.svelte.ts'
import type { Reproducibility } from '#lib/schema/model.d.ts'
import type { DiscoverySet, Label, ModelData, RerunTask } from '#lib/types.ts'

// Row assembly and cell HTML for the leaderboard MetricsTable

// Wrap a numeric value (and optional unit) in a sortable span
const sortable_span = (value: number | undefined, unit = ``): string | undefined =>
  value === undefined
    ? undefined
    : `<span data-sort-value="${value}">${value}${unit && ` ${unit}`}</span>`

// Append "(higher|lower)=better" hint to a column tooltip where applicable
export const append_better_hint = ({ description, better }: Label): string | undefined =>
  description && better ? `${description} (${better}=better)` : description

// Tooltip of the ? after names of models that never answered test_set_informed
export const UNANSWERED_NOTE = `Submitted before authors had to state whether test sets informed their model`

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
  filtered_models: ModelData[],
): MetricsRowData[] {
  const license_str = (license: string, url: string | null | undefined) =>
    url?.startsWith(`http`)
      ? `<a href="${url}" target="_blank" rel="noopener noreferrer" title="View license">${license}</a>`
      : `<span title="License file not available">${license}</span>`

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
    const { benchmark_added } = model.dates
    const targets = model.targets.replaceAll(/_(?<char>.)/g, `<sub>$<char></sub>`)
    const targets_str = `<span title="${targets_tooltips[model.targets]}">${targets}</span>`

    const code_license = license_str(license.code, license.code_url)
    const checkpoint_license = license_str(license.checkpoint, license.checkpoint_url)

    const { struct_optimizer, max_steps, max_force, cell_filter } =
      model.hyperparams?.evaluation?.geo_opt ?? {}
    const { n_layers, graph_construction_radius } = model.hyperparams?.architecture ?? {}
    const kappa_dx = model.hyperparams?.evaluation?.phonons?.displacement_distance
    const excluded_formula_reasons = metrics?.diatomics?.excluded_formula_reasons ?? {}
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
    // one † per model, not per score: affected score cells name the task in their tooltip
    const informed = test_set_informed_note(model)
    if (informed || !model.test_set_informed) {
      const [css_class, mark, note] = informed
        ? [`informed`, `†`, escape_html(`${informed} (click for the evidence)`)]
        : [`unanswered`, `?`, UNANSWERED_NOTE]
      name_markers += `<a class="${css_class}" href="/models/${model.model_key}#test-set-informed" title="${note}">${mark}</a>`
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
      [MD_RANK.key]: rank_cell_html(model, filtered_models),
      'Training Set': format_train_set(model.training_sets, model),
      [REPRO_COLS.md.key]: repro_cell_html(model, `md`),
      [REPRO_COLS.diatomics.key]: repro_cell_html(model, `diatomics`),
      [HYPERPARAMS.model_params.key]:
        `<span title="${format_num(model.model_params, `,`)} trainable model parameters" data-sort-value="${model.model_params}">${format_num(model.model_params)}</span>`,
      [HYPERPARAMS.struct_optimizer.key]: struct_optimizer,
      [HYPERPARAMS.max_steps.key]: sortable_span(max_steps),
      [HYPERPARAMS.max_force.key]: sortable_span(max_force),
      [HYPERPARAMS.cell_filter.key]:
        cell_filter &&
        `<span data-sort-value="${cell_filter}">${cell_filter.replace(/CellFilter$/, ``)}</span>`,
      [HYPERPARAMS.n_layers.key]: sortable_span(n_layers),
      Targets: targets_str,
      [METADATA_COLS.benchmark_added.key]:
        benchmark_added &&
        `<span title="${format_date(benchmark_added)}" data-sort-value="${new Date(benchmark_added).getTime()}">${benchmark_added}</span>`,
      Links: {
        paper: model.paper ?? model.doi,
        repo: model.repo,
        pr_url: model.pr_url,
        checkpoint: model.checkpoint_url,
        pred_files: { files: get_pred_file_urls(model), name: model.model_name },
      },
      [METADATA_COLS.checkpoint_license.label]: checkpoint_license,
      [METADATA_COLS.code_license.label]: code_license,
      [HYPERPARAMS.graph_construction_radius.key]: sortable_span(
        graph_construction_radius,
        `Å`,
      ),
      [HYPERPARAMS.displacement_distance.key]: sortable_span(kappa_dx, `Å`),
      org_logos: model.org_logos,
      authors: model.authors,
    }
    for (const label of metadata_labels) {
      if (is_missing(row[label.key])) {
        row[label.key] =
          `<span data-title="${escape_html(missing_metric_reason(model, label))}">n/a</span>`
      }
    }
    return row
  })

  // Sort by combined performance score (descending), unscored models last
  return all_metrics.toSorted((row1, row2) => (row2.CPS ?? -1) - (row1.CPS ?? -1))
}

// Ranks by CMDS the model could hold among `models`: it ties with those whose score differs
// by no more than run-to-run noise
function rank_cell_html(model: ModelData, models: ModelData[]): string {
  const score = model.metrics?.md?.combined_score
  if (!is_finite_number(score)) {
    const reason = missing_metric_reason(model, MD_METRICS.md_combined_score)
    return `<span data-title="${escape_html(reason)}">n/a</span>`
  }
  const margin = cmds_tie_margin(CMDS_CONFIG)
  // NaN, neither ahead nor tied, for models without a score
  const lead = (other: ModelData) =>
    (other.metrics?.md?.combined_score ?? Number.NaN) - score
  const low = 1 + models.filter((other) => lead(other) > margin).length
  const ties = models.filter(
    (other) => other !== model && Math.abs(lead(other)) <= margin,
  )
  const high = low + ties.length
  const names = new Intl.ListFormat(`en`).format(ties.map(({ model_name }) => model_name))
  const title = names ? `Ties with ${names}` : `No other model is within run-to-run noise`
  return `<span data-title="${escape_html(title)}" data-sort-value="${low + high / 1e3}">${low === high ? low : `${low}–${high}`}</span>`
}

// === Reproducibility ===
// Leaderboard Reproducible cell for rerun checks of registered task results
// (metrics.<task>.reproducibility): sort rank (unchecked last) and
// color of each status
const REPRO_CELLS: Record<Reproducibility[`status`], [number, string]> = {
  reproduced: [0, `inherit`],
  inconclusive: [1, `var(--text-secondary)`],
  drifted: [2, `var(--warning)`],
}
export function repro_cell_html(model: ModelData, task: RerunTask): string {
  const repro = model.metrics?.[task]?.reproducibility
  if (!repro) {
    return `<span title="No rerun check yet" data-sort-value="3" style="color: var(--text-secondary)">not checked</span>`
  }
  const { status, cause, note, checked } = repro
  const [rank, color] = REPRO_CELLS[status]
  const title = `Checked ${checked}. Rerun ${status}${status === `reproduced` ? ` within 0.1%` : ``}${cause ? ` (${cause.replaceAll(`_`, ` `)})` : ``}${note ? `: ${note}` : ``}`
  return `<span title="${escape_html(title)}" data-sort-value="${rank}" style="color: ${color}">${title_case(status)}</span>`
}
