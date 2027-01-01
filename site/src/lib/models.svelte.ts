import { default as DATASETS } from '$pkg/datasets.yml'
import type { ModelData, OrgLogo, ServerOnlyModelKey } from '#lib/types.ts'
import type { ModelMetadata } from '#lib/schema/model.d.ts'
import MODELING_TASKS from '$pkg/modeling-tasks.yml'
import type { CpsConfig } from '#lib/combined-scores.svelte.ts'
import {
  calculate_cps,
  CPS_CONFIG,
  DEFAULT_CPS_CONFIG,
  CDS_CONFIG,
  DEFAULT_CDS_CONFIG,
  update_models_cds,
  CMDS_CONFIG,
  DEFAULT_CMDS_CONFIG,
  update_models_cmds,
} from './combined-scores.svelte.ts'
import { get_org_logo } from './labels.ts'
import {
  numbers_from_param,
  numbers_url_entry,
  type UrlParamEntry,
} from 'svelte-widgets/browser'
import { type TargetFilter, UrlTableFilters } from '#lib/table/url-filters.svelte.ts'
import { bind_url_params } from '#lib/url-state.svelte.ts'

// client bundles lack the ServerOnlyModelKey fields (see #lib/types.js)
export const MODEL_METADATA_PATHS = import.meta.glob<
  Omit<ModelMetadata, ServerOnlyModelKey>
>(`$pkg/models/[^_]**/[^_]*.yml`, { eager: true, import: 'default' })

// Visually distinct color palette
const MODEL_COLORS = [
  `#4285F4`, // Blue
  `#EA4335`, // Red
  `#FBBC05`, // Yellow
  `#34A853`, // Green
  `#8A2BE2`, // Blueviolet
  `#FF7F50`, // Coral
  `#808000`, // Olive
  `#FF1493`, // Deeppink
  `#32CD32`, // Limegreen
  `#FF8C00`, // Darkorange
  `#9370DB`, // Mediumpurple
  `#3CB371`, // Mediumseagreen
  `#DC143C`, // Crimson
  `#6495ED`, // Cornflowerblue
  `#FFD700`, // Gold
  `#8B008B`, // Darkmagenta
  `#00CED1`, // Darkturquoise
  `#FF4500`, // Orangered
  `#2E8B57`, // Seagreen
  `#BA55D3`, // Mediumorchid
]
// SVG dash patterns, solid first. Their number must divide the number of colors.
const LINE_DASHES = [undefined, `6 3`, `2 3`, `8 3 2 3`, `10 5`]

// Calculate the total number of materials and structures in a model's training set
export function calculate_training_sizes(model_train_sets: string[]): {
  total_materials: number | null
  total_structures: number | null
} {
  const datasets = model_train_sets.map((data_name) => {
    if (!(data_name in DATASETS)) {
      throw new Error(`Training set ${data_name} not found in DATASETS`)
    }
    return DATASETS[data_name]
  })
  const total = (field: `n_materials` | `n_structures`): number | null => {
    const counts = datasets.map((dataset) => dataset[field])
    return counts.every((count) => count != null)
      ? counts.reduce((sum, count) => sum + count, 0)
      : null
  }
  return {
    total_materials: total(`n_materials`),
    total_structures: total(`n_structures`),
  }
}

type ModelEntry = [string, Omit<ModelMetadata, ServerOnlyModelKey>]
const metadata_entries: ModelEntry[] = Object.entries(MODEL_METADATA_PATHS)
// Line styles go by submission date, so a new model doesn't change those of the others.
const submission_key = ([key, { dates }]: ModelEntry) => `${dates.benchmark_added} ${key}`
const style_order = metadata_entries.map(submission_key).toSorted()

function to_model_data(entry: ModelEntry): ModelData {
  const [key, metadata] = entry
  const style_idx = style_order.indexOf(submission_key(entry))
  const org_logos: OrgLogo[] = []
  for (const author of metadata.authors) {
    const org_logo = author.affiliation ? get_org_logo(author.affiliation) : undefined
    if (author.affiliation && !org_logo && !import.meta.env.PROD) {
      console.warn(`No logo found for affiliation: ${author.affiliation}`)
    }
    if (
      org_logo &&
      !org_logos.some(
        (logo) => (logo.src ?? logo.name) === (org_logo.src ?? org_logo.name),
      )
    ) {
      org_logos.push(org_logo)
    }
  }
  const sizes = calculate_training_sizes(metadata.training_sets)
  const { license, training_sets } = metadata
  return {
    ...metadata,
    // gated downloads anyone can request count as open; partial data access does not
    openness: {
      S: license.code !== `unreleased`,
      D: training_sets.every((set_key) => DATASETS[set_key].access === `public`),
      W: license.checkpoint !== `unreleased`,
    },
    dirname: key.split(`/`).at(-2) ?? ``,
    color: MODEL_COLORS[style_idx % MODEL_COLORS.length],
    // shifted each time the colors repeat, so no two models share color and dash
    dash: LINE_DASHES[
      (style_idx + Math.floor(style_idx / MODEL_COLORS.length)) % LINE_DASHES.length
    ],
    n_estimators: metadata.n_estimators ?? 1,
    n_training_materials: sizes.total_materials,
    n_training_structures: sizes.total_structures,
    training_gpu_hours: metadata.training_cost?.entries.reduce(
      (sum, { count, hours_per_device }) => sum + count * hours_per_device,
      0,
    ),
    org_logos,
  }
}

const active_entries = metadata_entries.filter(([, meta]) => meta.lifecycle === `active`)
// Active first for ACTIVE_MODELS; inactive stay in MODELS for /models/[slug].
export const MODELS: ModelData[] = [
  ...active_entries,
  ...metadata_entries.filter(([, meta]) => meta.lifecycle !== `active`),
].map(to_model_data)

// Live reweighting only changes the combined scores, so only they are reactive: reads through
// a deep $state proxy over all model metadata took half of the /models page's startup time
function add_score(target: object | null | undefined, key: string): void {
  if (!target) return
  let score = $state<number>()
  Object.defineProperty(target, key, {
    configurable: true, // hot reloads define it again
    enumerable: key === `CPS`, // so an unscored task doesn't look like it has results
    get: () => score,
    set: (value: number | undefined) => {
      score = value
    },
  })
}
for (const model of MODELS) {
  add_score(model, `CPS`)
  add_score(model.metrics?.md, `combined_score`)
  add_score(model.metrics?.diatomics, `combined_score`)
}

// Leaderboards and other benchmark views.
export const ACTIVE_MODELS = MODELS.slice(0, active_entries.length)

export const find_model = (key: string): ModelData => {
  const model = MODELS.find(({ model_key }) => model_key === key)
  if (!model) throw new Error(`Unknown model_key: ${key}`)
  return model
}

// Models replacing a superseded one, following superseded_by links to the newest
// (e.g. DPA3-v1 -> DPA3-v2 -> DPA-3.1 -> ...). Empty when nothing replaces it.
export function successor_chain(model: Pick<ModelData, `superseded_by`>): ModelData[] {
  const chain: ModelData[] = []
  let current: Pick<ModelData, `superseded_by`> = model
  while (current.superseded_by) {
    const successor = find_model(current.superseded_by)
    if (chain.includes(successor))
      throw new Error(`superseded_by cycle at ${successor.model_key}`)
    chain.push(successor)
    current = successor
  }
  return chain
}

export function update_models_cps(models: ModelData[], cps_config: CpsConfig) {
  for (const model of models) {
    const f1 = model.metrics?.discovery?.unique_prototypes?.F1
    const rmsd_auc = model.metrics?.geo_opt?.rmsd_auc
    const kappa = model.metrics?.phonons?.kappa_103?.κ_SRME
    model.CPS = calculate_cps(f1, rmsd_auc, kappa, cps_config) ?? undefined
  }
}

// Combined scores are computed on the fly (never stored in model YAMLs) so they track the
// current formulas and live reweighting
const update_scores = () => {
  update_models_cps(MODELS, CPS_CONFIG)
  update_models_cmds(MODELS, CMDS_CONFIG)
  update_models_cds(MODELS, CDS_CONFIG)
}
update_scores()

type WeightConfig = Record<string, { weight: number }>
const score_configs: Record<string, { config: WeightConfig; defaults: WeightConfig }> = {
  CPS: { config: CPS_CONFIG, defaults: DEFAULT_CPS_CONFIG },
  CMDS: { config: CMDS_CONFIG, defaults: DEFAULT_CMDS_CONFIG },
  CDS: { config: CDS_CONFIG, defaults: DEFAULT_CDS_CONFIG },
}

// Plain copies for exports: include every live score, even on a different task page.
export const score_weight_records = (): Record<string, Record<string, number>> =>
  Object.fromEntries(
    Object.entries(score_configs).map(([score, { config }]) => [
      score,
      Object.fromEntries(
        Object.entries(config).map(([key, { weight }]) => [key, weight]),
      ),
    ]),
  )

// config's weights in the defaults' key order, which fixes each one's position in the URL param
const weight_list = (config: WeightConfig, defaults: WeightConfig): number[] =>
  Object.keys(defaults).map((name) => config[name].weight)

// Mounted once in ModelTools.svelte so model pages and comparisons restore scores
// without depending on a task's weight-adjustment chart being present. In-app links
// without a weights param keep the current weights; back/forward resets them.
export function bind_score_weights(): void {
  bind_url_params(
    (params, { type }) => {
      for (const [score, { config, defaults }] of Object.entries(score_configs)) {
        const key = `${score.toLowerCase()}_weights`
        if (params.get(key) === null && type !== `popstate`) continue
        const weights = numbers_from_param(params, key, weight_list(defaults, defaults), {
          normalize: true,
        })
        for (const [idx, name] of Object.keys(defaults).entries())
          config[name].weight = weights[idx]
      }
    },
    () =>
      Object.entries(score_configs).map(([score, { config, defaults }]) =>
        numbers_url_entry(
          `${score.toLowerCase()}_weights`,
          weight_list(config, defaults),
          weight_list(defaults, defaults),
        ),
      ),
  )
  $effect(update_scores)
}

// All dataset keys used by at least one model's training_sets, in datasets.yml
// declaration order — the roster for the table's training-data filter dropdown
export const ALL_TRAINING_SETS: string[] = Object.keys(DATASETS).filter((key) =>
  MODELS.some((model) => model.training_sets.includes(key)),
)

// table filter (training data + openness + targets + heatmap) with the dataset roster
export const make_table_filters = (default_targets?: TargetFilter): UrlTableFilters =>
  new UrlTableFilters(ALL_TRAINING_SETS, default_targets)

// Task-page table filters synced to the URL after the page's own params. in_view also
// applies them to the page's task predicate, so plots show the same models as the table.
// Call during component init (binds URL params).
export function task_page_filters(
  has_task_data: (model: ModelData) => boolean,
  read_params: (params: URLSearchParams) => void = () => {},
  entries: () => UrlParamEntry[] = () => [],
  default_targets?: TargetFilter,
): { filters: UrlTableFilters; in_view: (model: ModelData) => boolean } {
  const filters = make_table_filters(default_targets)
  bind_url_params(
    (params) => {
      read_params(params)
      filters.read(params)
    },
    () => [...entries(), ...filters.url_entries],
  )
  return { filters, in_view: (model) => has_task_data(model) && filters.matches(model) }
}

export const has_diatomics_curves = (model: ModelData): boolean =>
  Boolean(model.metrics?.diatomics?.pred_file?.url)

// Downloadable per-model files, labeled by task and contents (raw force sets included
// so users can refit force constants without rerunning the model)
export function get_pred_file_urls(
  model: ModelData,
): { name: string; url: string; size?: number }[] {
  const { discovery, geo_opt, diatomics, md, phonons } = model.metrics ?? {}
  const kappa = phonons?.kappa_103
  const { phonons: ph } = MODELING_TASKS
  const loose = geo_opt?.[`symprec=1e-2`]?.analysis_file
  const strict = geo_opt?.[`symprec=1e-5`]?.analysis_file
  const paired = loose?.url && loose.url === strict?.url
  const files = [
    [`${MODELING_TASKS.discovery.label}: WBM formation energies`, discovery?.pred_file],
    [`${MODELING_TASKS.geo_opt.label}: relaxed WBM structures`, geo_opt?.pred_file],
    [`${MODELING_TASKS.geo_opt.label}: material ID index`, geo_opt?.index_file],
    [
      `${MODELING_TASKS.geo_opt.label}: symmetry analysis at symprec=1e-5`,
      paired ? null : strict,
    ],
    [
      `${MODELING_TASKS.geo_opt.label}: symmetry analysis at symprec=${paired ? `1e-2 and 1e-5` : `1e-2`}`,
      loose,
    ],
    [`${MODELING_TASKS.diatomics.label}: energy and force curves`, diatomics?.pred_file],
    [`${MODELING_TASKS.md.label}: per-system metrics`, md?.pred_file],
    [`${MODELING_TASKS.md.label}: compact trajectories`, md?.rollout_file],
    [`${ph.label}: κ-103 thermal conductivities and frequencies`, kappa?.pred_file],
    [`${ph.label}: κ-103 FC2/FC3 HDF5 force sets`, kappa?.force_file],
    [`${ph.label}: κ-103 band structures and DOS`, kappa?.phonon_file],
    [`${ph.label}: harmonic band structures and DOS`, kappa?.harmonic?.phonon_file],
    [`${ph.label}: harmonic FC2 HDF5 force sets`, kappa?.harmonic?.force_file],
  ] as const
  return files.flatMap(([name, file]) =>
    file?.url ? [{ name, url: file.url, size: file.size }] : [],
  )
}
