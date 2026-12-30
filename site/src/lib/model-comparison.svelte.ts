import type { RowData } from 'svelte-widgets/table'
import { format_num } from 'svelte-widgets/format'
import { page } from '$app/state'
import {
  ALL_METRICS,
  GEO_OPT_SYMMETRY_METRICS,
  HYPERPARAMS,
  METADATA_COLS,
} from '#lib/labels.ts'
import {
  cost_annotation,
  cost_tag,
  discovery_task_tooltips,
  format_metric,
  metric_value,
  missing_metric_reason,
  targets_tooltips,
  training_set_link,
} from '#lib/metrics.ts'
import { is_finite_number } from 'matterviz/utils'
import { ACTIVE_MODELS, MODELS } from '#lib/models.svelte.ts'
import { competition_rank, RANKED_METRICS } from '#lib/rankings.ts'
import {
  OPENNESS_PARTS,
  openness_keys,
  type Author,
  type Label,
  type ModelData,
} from '#lib/types.ts'
import { bind_url_params } from '#lib/url-state.svelte.ts'
import { escape_html } from 'svelte-widgets/utils'
import { SvelteSet } from 'svelte/reactivity'

const model_by_key = new Map(MODELS.map((model) => [model.model_key, model]))

// Site-wide set of models picked for side-by-side comparison (any number); insertion
// order is display order. Lives at module level like CPS_CONFIG so tables, cards, model
// pages and the comparison dialog all share it without prop drilling.
class Comparison {
  keys = new SvelteSet<string>()
  open = $state(false)

  get models(): ModelData[] {
    return [...this.keys].flatMap((key) => model_by_key.get(key) ?? [])
  }
  // "selected only" with nothing selected shows every model, not an empty table (the
  // selection can be cleared from the plots, Esc or ⌘K, which don't reset the filter)
  keep_selected = <Model extends { model_key: string }>(
    models: Model[],
    selected_only: boolean,
  ): Model[] =>
    selected_only && this.keys.size
      ? models.filter(({ model_key }) => this.keys.has(model_key))
      : models
  toggle = (key: string): void => {
    if (!this.keys.delete(key)) this.keys.add(key)
  }
  // "Compare with…" entry points: make sure the model is selected, then open the dialog
  open_with = (key: string): void => {
    this.keys.add(key)
    this.open = true
  }
  // replace the selection (unknown keys dropped), skipping the write when nothing changed
  set = (keys: string[]): void => {
    const next = keys.filter((key) => model_by_key.has(key))
    if (next.join(`,`) === [...this.keys].join(`,`)) return
    this.keys.clear()
    for (const key of next) this.keys.add(key)
  }
}
export const comparison = new Comparison()

// Leaderboard table hooks: double-clicking
// a row toggles its model; `show_only` drops non-compared rows, else they get highlighted.
// HeatmapTable passes row data to click handlers but not to contextmenu, so the row menu
// resolves a <tr> to its model via the model-page link every row carries.
export const row_model_key = (row: Element | null | undefined): string | undefined =>
  row
    ?.querySelector(`a[href^="/models/"]`)
    ?.getAttribute(`href`)
    ?.slice(`/models/`.length)
export const toggle_row_model = (event: Event, row: RowData): void => {
  if (typeof row.model_key !== `string`) return
  event.preventDefault()
  comparison.toggle(row.model_key)
}
export const mark_compared_rows = <R extends { model_key: string; class?: string }>(
  rows: R[],
  show_only: boolean,
): R[] =>
  rows.map((row) => {
    row.class =
      !show_only && comparison.keys.has(row.model_key) ? `highlight compared` : undefined
    return row
  })

// Mirror the selection into a `compare` URL param (comma-joined model keys) so comparisons
// are shareable and survive reloads on leaderboard and model pages. Other pages keep
// the in-memory selection but omit it from their URLs. Call once during layout init.
export function bind_comparison_url(): void {
  const comparison_paths = new Set([
    `/models`,
    ...MODELS.map(({ model_key }) => `/models/${model_key}`),
    ...RANKED_METRICS.map(({ rank_href }) => rank_href),
  ])
  const supports_comparison = () => comparison_paths.has(page.url.pathname)
  bind_url_params(
    (params, { type }) => {
      const param = supports_comparison() ? params.get(`compare`) : null
      if (param !== null) comparison.set(param.split(`,`))
      // a shared link opens the dialog; in-app navigation (e.g. a model link inside the
      // dialog) closes it
      if (type !== `enter`) comparison.open = false
      else if (param !== null) comparison.open = comparison.keys.size > 1
    },
    // The page.url read also re-syncs same-path navigations that drop the query.
    () => [[`compare`, supports_comparison() ? [...comparison.keys].join(`,`) : ``]],
  )
}

// A piece of a text cell: plain text, optionally linked (site-relative or external) and/or
// with a hover tooltip carrying details that don't fit in the cell. `muted` greys out a
// part and makes its title the accessible name (e.g. a closed openness letter).
type CellPart = { text: string; href?: string; title?: string; muted?: boolean }
// A comparison row is a metric/metadata label, optionally with a custom accessor for
// values not addressable by a dotted path (protocol summaries). `parts`
// renders text cells richly (links, tooltips); `title` adds a tooltip to numeric cells.
export type CompareRow = Label & {
  value?: (model: ModelData) => unknown
  parts?: (model: ModelData) => CellPart[] | undefined
  title?: (model: ModelData) => string | undefined
}
type CompareGroup = { title: string; href?: string; rows: CompareRow[] }

const row_value = (row: CompareRow, model: ModelData): unknown =>
  row.value ? row.value(model) : metric_value(model, row)

const metrics = (...keys: (keyof typeof ALL_METRICS)[]): CompareRow[] =>
  keys.map((key) => ALL_METRICS[key])
// text rows sort/filter on their concatenated parts; `parts` returning nothing hides the cell
const text_row = (
  key: string,
  label: string,
  description: string,
  parts: (model: ModelData) => CellPart[] | undefined,
): CompareRow => ({
  key,
  label,
  description,
  parts,
  value: (model) =>
    parts(model)
      ?.map((part) => part.text)
      .join(``),
})
// a single plain text cell, or none when the value is missing
const text_part = (text: string | undefined): CellPart[] => (text ? [{ text }] : [])
// interleave parts with a plain separator, e.g. `MPtrj + OMat24`
const join_parts = (parts: CellPart[], separator: string): CellPart[] =>
  parts.flatMap((part, idx) => (idx > 0 ? [{ text: separator }, part] : [part]))
// person links in order of preference; affiliation as hover detail
const person_part = ({ name, url, github, orcid, affiliation }: Author): CellPart => ({
  text: name,
  href: url ?? github ?? orcid,
  title: affiliation,
})
const MAX_AUTHORS = 3

// device-hours per hardware entry plus how the total was estimated
const training_cost_title = ({ training_cost }: ModelData): string | undefined =>
  training_cost &&
  [
    ...training_cost.entries.map(
      ({ count, hardware, hours_per_device }) =>
        `${count}× ${hardware} × ${format_num(hours_per_device, `.3~s`)} h`,
    ),
    training_cost.reason,
  ]
    .filter(Boolean)
    .join(`<br>`)

// Cost rows also drive the cost-vs-accuracy scatter, hence lower=better on all of them.
export const COST_ROWS: CompareRow[] = [
  {
    ...HYPERPARAMS.model_params,
    better: `lower`,
    title: ({ n_estimators, model_params }) =>
      n_estimators > 1
        ? `Ensemble of ${n_estimators} models with ${format_num(model_params, `.3~s`)} parameters each`
        : undefined,
  },
  { ...METADATA_COLS.n_training_materials, better: `lower` },
  { ...METADATA_COLS.n_training_structures, better: `lower` },
  { ...METADATA_COLS.training_gpu_hours, title: training_cost_title },
  { ...ALL_METRICS.discovery_run_time_sec, label: `Discovery speed` },
  { ...ALL_METRICS.md_run_time_sec, label: `MD speed` },
  { ...ALL_METRICS.md_max_gpu_mem_gb, label: `MD VRAM` },
  { ...ALL_METRICS.diatomics_run_time_sec, label: `Diatomics speed` },
]

// Rows grouped by task; rows where no compared model has a value are hidden in the UI.
export const COMPARE_GROUPS: CompareGroup[] = [
  {
    title: `Model`,
    rows: [
      ALL_METRICS.CPS,
      text_row(
        `targets`,
        `Targets`,
        `Quantities the model predicts and how forces/stress are obtained`,
        ({ targets }) => [{ text: targets, title: targets_tooltips[targets] }],
      ),
      text_row(
        `openness`,
        `Openness`,
        `Whether source code (S), training data (D) and weights (W) are open. Closed parts are greyed out.`,
        ({ openness }) =>
          join_parts(
            openness_keys.map((key) => ({
              text: key,
              title: `${openness[key] ? `Open` : `Closed`} ${OPENNESS_PARTS[key]}`,
              muted: !openness[key],
            })),
            ` `,
          ),
      ),
      text_row(
        `training_sets`,
        `Training data`,
        `Datasets the model was trained on (linked to their data pages)`,
        ({ training_sets }) => join_parts(training_sets.map(training_set_link), ` + `),
      ),
      text_row(
        `authors`,
        `Authors`,
        `Model authors, linked to their website, GitHub or ORCID where available`,
        ({ authors }) => {
          const shown = authors.slice(0, MAX_AUTHORS).map(person_part)
          const rest = authors.slice(MAX_AUTHORS)
          if (rest.length > 0) {
            const text = `+${rest.length} more`
            shown.push({ text, title: rest.map((person) => person.name).join(`, `) })
          }
          return join_parts(shown, `, `)
        },
      ),
      text_row(
        `links`,
        `Links`,
        `Paper, code repository, documentation, checkpoint and package resources`,
        (model) =>
          join_parts(
            (
              [
                [`Paper`, model.paper],
                [`DOI`, model.doi],
                [`Repo`, model.repo],
                [`Docs`, model.docs],
                [`Checkpoint`, model.checkpoint_url],
                [`PyPI`, model.pypi],
              ] as const
            ).flatMap(([text, href]) => (href ? [{ text, href, title: href }] : [])),
            ` · `,
          ),
      ),
      text_row(
        `license`,
        `License`,
        `Licenses of the model code and checkpoint`,
        ({ license }) =>
          join_parts(
            [
              {
                text: license.code,
                href: license.code_url ?? undefined,
                title: `Code license`,
              },
              {
                text: license.checkpoint,
                href: license.checkpoint_url ?? undefined,
                title: `Checkpoint license`,
              },
            ],
            ` / `,
          ),
      ),
      {
        ...METADATA_COLS.benchmark_added,
        description: `Date the model was included on the benchmark leaderboard (linked to the pull request that added it)`,
        parts: ({ dates: { benchmark_added }, pr_url }) =>
          benchmark_added
            ? [
                {
                  text: benchmark_added,
                  href: pr_url ?? undefined,
                  title: pr_url
                    ? `Open the pull request that added this model`
                    : undefined,
                },
              ]
            : [],
      },
    ],
  },
  { title: `Cost`, rows: COST_ROWS },
  {
    title: `Discovery`,
    href: `/benchmarks/discovery`,
    rows: [
      ...metrics(`F1`, `DAF`, `Precision`, `Accuracy`, `MAE`, `RMSE`, `R2`),
      text_row(
        `test_task`,
        `Test task`,
        `How WBM stability was predicted: IS2RE-SR relaxes structures with the model first, IS2RE/IS2E predict from initial structures`,
        ({ test_task }) => [
          { text: test_task, title: discovery_task_tooltips[test_task] },
        ],
      ),
    ],
  },
  {
    title: `Geometry optimization`,
    href: `/benchmarks/geo-opt`,
    rows: [
      ALL_METRICS.RMSD,
      ...Object.values(GEO_OPT_SYMMETRY_METRICS).filter(
        ({ visible, symprec }) => visible && symprec === `1e-2`,
      ),
      text_row(
        `relaxation`,
        `Relaxation`,
        `ASE optimizer, force and stress thresholds and step limit used to relax structures`,
        ({ hyperparams }) => {
          const { struct_optimizer, max_force, max_stress, max_steps } =
            hyperparams?.evaluation?.geo_opt ?? {}
          return text_part(
            max_force
              ? `${struct_optimizer} · f_max ${max_force} eV/Å${max_stress ? ` · σ_max ${max_stress} GPa` : ``} · ${max_steps} steps`
              : struct_optimizer,
          )
        },
      ),
    ],
  },
  {
    title: `Phonons`,
    href: `/benchmarks/phonons`,
    rows: metrics(`κ_SRME`, `κ_SRE`, `κ_failure_rate`, `imaginary_mode_rate`),
  },
  {
    title: `Molecular dynamics`,
    href: `/benchmarks/md`,
    rows: [
      ...metrics(
        `md_combined_score`,
        `md_vdos_error`,
        `md_adf_error`,
        `md_pressure_score`,
      ),
      text_row(
        `md_hardware`,
        `Hardware`,
        `GPU and source of the MD rollout timing, not normalized across hardware`,
        (model) => text_part(cost_tag(model, `md`)),
      ),
    ],
  },
  {
    title: `Diatomics`,
    href: `/benchmarks/diatomics`,
    rows: [
      ...metrics(
        `diatomics_combined_score`,
        `pbe_energy_mae`,
        `pbe_force_mae`,
        `energy_jump`,
        `force_flips`,
      ),
      text_row(
        `diatomics_hardware`,
        `Hardware`,
        `GPU and source of the diatomic sweep timing, not normalized across hardware`,
        (model) => text_part(cost_tag(model, `diatomics`)),
      ),
    ],
  },
]

type CompareCell = {
  text: string
  parts?: CellPart[] // rich rendering of a text cell (links, per-part tooltips)
  title?: string // hover tooltip for a numeric cell
  rank?: number // 1-based competition rank among `field` models with a value
  n?: number // number of field models with a value
  best?: boolean // best among the compared models (ties share it)
}

// A numeric cell's value with its unit (durations already read as time)
const value_text = (row: CompareRow, value: number): string => {
  const text = format_metric(value, { unit: row.unit, format: row.format ?? `.3~g` })
  if (!row.unit || row.unit === `s`) return text
  return `${text}${[`%`, `×`].includes(row.unit) ? `` : ` `}${row.unit}`
}

// One cell per compared model: formatted value plus leaderboard rank in the active cohort
// and whether it's the best of the compared set. Text rows get neither.
export function compare_cells(
  row: CompareRow,
  models: readonly ModelData[],
  field: readonly ModelData[] = ACTIVE_MODELS,
): CompareCell[] {
  const values = models.map((model) => row_value(row, model))
  const sign = row.better === `lower` ? -1 : 1 // larger sign * value is always better
  const field_nums = row.better
    ? field.map((model) => row_value(row, model)).filter(is_finite_number)
    : []
  const numbers = values.filter(is_finite_number)
  const best =
    numbers.length > 1 ? Math.max(...numbers.map((num) => sign * num)) : Number.NaN
  return values.map((value, idx) => {
    const model = models[idx]
    if (!is_finite_number(value)) {
      const parts = row.parts?.(model) ?? []
      const text = parts.length > 0 ? parts.map((part) => part.text).join(``) : value
      if (typeof text !== `string` || !text)
        return { text: `–`, title: escape_html(missing_metric_reason(model, row)) }
      return parts.length > 0 ? { text, parts } : { text }
    }
    const text = value_text(row, value)
    // times and speed-weighted scores carry their GPU (titles render as HTML, so escape)
    const cost = cost_annotation(model, row)
    const title = row.title?.(model) ?? (cost && escape_html(cost))
    const cell: CompareCell = title ? { text, title } : { text }
    if (!row.better) return cell
    // a compared model outside the field (superseded/deprecated) ranks against the field
    // plus itself so rank never exceeds n
    const { rank, n_models } = competition_rank(value, field_nums, row.better)
    const cohort_size = n_models + Number(!field.includes(model))
    return { ...cell, rank, n: cohort_size, best: sign * value === best }
  })
}
