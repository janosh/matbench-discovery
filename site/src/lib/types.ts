import type { Column } from 'matterviz/table'
import type { IconData } from 'svelte-widgets'
import type {
  DiatomicsMetrics,
  MdMetrics,
  ModelMetadata,
  Person,
} from './schema/model.d.ts'

export type { Dataset } from './schema/dataset.d.ts'

export type OrgLogo =
  | { name: string; src: string; icon?: never }
  | { name: string; icon: IconData; src?: never }

type ScoredMetrics<Metrics> = Metrics & { combined_score?: number }

// tasks with per-model run cost (GPU, wall time) and rerun checks (reproducibility)
export type TimedTask = `diatomics` | `md`

// Model YAML fields stripped from client bundles (scripts/markdown-data.ts
// slim_client_model_data): only the model page shows them, via $lib/server/model-details
export type ServerOnlyModelKey = `notes` | `environment` | `trained_by`
export type ModelDetails = Pick<ModelMetadata, ServerOnlyModelKey>
type ClientModelMetadata = Omit<ModelMetadata, ServerOnlyModelKey>

export type ModelData = ClientModelMetadata & {
  metrics?: ClientModelMetadata[`metrics`] & {
    diatomics?: ScoredMetrics<DiatomicsMetrics>
    md?: ScoredMetrics<MdMetrics>
  }
  // These fields are populated in MODELS variable in models.svelte.ts
  dirname: string
  openness: Openness
  n_estimators: number
  color?: string
  n_training_materials?: number | null
  n_training_structures?: number | null
  // training_cost summed over devices (count × hours per device), undefined if unreported
  training_gpu_hours?: number
  org_logos?: OrgLogo[]
  CPS?: number
}

export type Author = Person

// A metric or metadata column. Omit the description when it would only restate the label.
export type Label = Pick<Column, `color_scale`> & {
  // Unique identifier for the metric
  key: string
  // Model-data field name when it differs from key (e.g. columns whose row key must be
  // unique while reading a shared YAML field name like run_time_sec)
  property?: string
  // Full label for the metric
  label: string
  // Group header label
  group?: string
  // Description of the metric
  description?: string
  // Path to the metric in the model metadata
  path?: string
  // Unit of the metric
  unit?: string
  // Range of possible values for the metric
  range?: [number, number]
  // Whether the metric is visible
  visible?: boolean
  // d3-format string
  format?: string
  // Table edge the column stays pinned to while scrolling sideways
  pin?: `left` | `right`
  // Whether the metric is sortable
  sortable?: boolean
  // Sort direction: higher is better, lower is better, or null for no sorting
  better?: `higher` | `lower` | null
  // CSS string for cell style
  cell_style?: string
  // CSS string for cell style
  style?: string
  // Symprec value for the metric
  symprec?: string
  // Scale type for the metric
  scale_type?: `log` | `linear`
}

// parts of a model whose openness the site derives from its metadata (see models.svelte.ts)
export const OPENNESS_PARTS = {
  S: `source code`,
  D: `training data`,
  W: `weights`,
} as const
export type OpennessPart = keyof typeof OPENNESS_PARTS
export type Openness = Record<OpennessPart, boolean>
export const openness_keys = Object.keys(OPENNESS_PARTS) as OpennessPart[]

export const DISCOVERY_SETS = [`full_test_set`, `unique_prototypes`] as const
export type DiscoverySet = (typeof DISCOVERY_SETS)[number]

export interface DiatomicsCurves {
  distances: number[]
  'homo-nuclear': Record<string, { energies: number[]; forces: number[][] }>
  'hetero-nuclear'?: Record<string, { energies: number[]; forces: number[][] }>
}

// Diatomic curves as served by benchmarks/diatomics/curves/[key].json. DFT references add
// per-formula distance grids plus the per-point electronic state shown in plot
// tooltips; model predictions carry energies only
type PageDiatomicCurve = {
  energies: number[]
  distances?: number[]
  magmoms?: ([number, number] | null)[] // site-projected moments of the two atoms (μB)
  spin_candidates?: (string | null)[] // winning NUPDOWN (as string) or `afm`
  bond_forces?: number[] // force on atom 2 along the bond (eV/Å), > 0 = repulsive
}
export type PageDiatomicsCurves = {
  distances: number[]
  'homo-nuclear': Record<string, PageDiatomicCurve>
}

export interface GitHubActivityData {
  name: string
  repo: string
  stars: number
  forks: number
  commits_last_year: number
  contributors: number
  model_key: string // URL slug for model detail page
}
