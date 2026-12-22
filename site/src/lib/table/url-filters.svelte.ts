import { openness_keys, type OpennessPart, type Openness } from '#lib/types.ts'
import {
  bool_from_param,
  bool_url_entry,
  type UrlParamEntry,
} from 'svelte-widgets/browser'

// Metrics-table model filters (training data, openness, targets, heatmap), URL-encoded as:
//   train=MPtrj,-OMat24   comma list of dataset keys; a bare key requires the dataset
//                         in a model's training set (multiple keys AND together), a
//                         -prefixed key excludes models trained on that dataset.
//                         Omitted when no dataset is filtered.
//   openness=S,D,-W       same require/exclude scheme for open source code (S),
//                         training data (D) and weights (W): a bare letter requires
//                         that part open, a -prefixed one closed. Omitted when unfiltered.
//   targets=F,-M,direct   same require/exclude scheme for predicted outputs (F/S/M/H)
//                         plus an optional direct|gradient token restricting how F/S
//                         are computed. Omitted at the default (F required, i.e.
//                         energy-only models hidden, unless the page passes other
//                         default_targets); `targets=` (empty) = no filter.
//   heatmap=0             heatmap colors off (default on)
export const TRAIN_FILTER_MODES = [`require`, `exclude`] as const
type TrainFilterMode = (typeof TRAIN_FILTER_MODES)[number]
type ModeRecord<Key extends string> = Partial<Record<Key, TrainFilterMode>>
// filterable predicted outputs (energy is universal, so not filterable): forces,
// stress, magmoms, Hessian. Keys match the letters in model.targets (e.g. EFS_GM).
export const TARGET_OUTPUTS = {
  F: `forces`,
  S: `stress`,
  M: `magmoms`,
  H: `Hessian`,
} as const
export type TargetOutput = keyof typeof TARGET_OUTPUTS
const target_output_keys = Object.keys(TARGET_OUTPUTS) as TargetOutput[]
// how forces/stress are computed: direct model heads vs energy gradients
export const FS_MODES = [`any`, `direct`, `gradient`] as const
type FsMode = (typeof FS_MODES)[number]
export type TargetFilter = ModeRecord<TargetOutput>
// Filter configuration shared by filter presets and table exports.
type FilterConfig = {
  training: ModeRecord<string>
  openness: ModeRecord<OpennessPart>
  targets?: TargetFilter // absent = the filter's default_targets
  fs_mode?: FsMode
}
// minimal structural model shape keeps this module decoupled from #lib/types.js
type FilterableModel = { training_sets: string[]; openness: Openness; targets: string }
// toggle a require/exclude constraint; picking the already-active mode clears it
const toggle_mode = <Key extends string>(
  record: ModeRecord<Key>,
  key: Key,
  mode: TrainFilterMode,
): void => {
  if (record[key] === mode) Reflect.deleteProperty(record, key)
  else record[key] = mode
}
// `key` requires, `-key` excludes; keys not in `keys` are dropped
const modes_from_tokens = <Key extends string>(
  tokens: string[],
  keys: readonly Key[],
): ModeRecord<Key> => {
  const record: ModeRecord<Key> = {}
  for (const token of tokens) {
    const exclude = token.startsWith(`-`)
    const key = exclude ? token.slice(1) : token
    if (is_one_of(keys, key)) record[key] = exclude ? `exclude` : `require`
  }
  return record
}
// inverse of modes_from_tokens in the canonical key order, so URLs are order-insensitive
const modes_to_tokens = <Key extends string>(
  keys: readonly Key[],
  record: ModeRecord<Key>,
): string[] =>
  keys
    .filter((key) => key in record)
    .map((key) => (record[key] === `exclude` ? `-${key}` : key))
const is_one_of = <Value extends string>(
  options: readonly Value[],
  value: unknown,
): value is Value => typeof value === `string` && options.includes(value as Value)

// Split a model.targets string like `EFS_GM` into its predicted outputs and the
// force/stress computation mode: prefix letters are E/F/S/H outputs, the suffix
// holds G(radient)/D(irect) plus M when the model also predicts magmoms.
// Exported so filter UIs can tally models per output with the same semantics.
export function parse_targets(targets: string): {
  outputs: Set<string>
  fs_mode: FsMode | null
} {
  const [prefix, suffix = ``] = targets.split(`_`)
  const outputs = new Set<string>(prefix)
  if (suffix.includes(`M`)) outputs.add(`M`)
  const fs_mode = suffix.includes(`D`)
    ? `direct`
    : suffix.includes(`G`)
      ? `gradient`
      : null
  return { outputs, fs_mode }
}

const require_forces: TargetFilter = { F: `require` }

export class UrlTableFilters {
  // dataset key -> require/exclude; keys absent from the record are unfiltered
  training = $state<ModeRecord<string>>({})
  // open (require) or closed (exclude) per part; absent parts are unfiltered
  openness = $state<ModeRecord<OpennessPart>>({})
  // predicted-output constraints, initially default_targets (see constructor)
  targets = $state<TargetFilter>({})
  fs_mode = $state<FsMode>(`any`)
  show_heatmap = $state(true)
  show_selected_only = $state(false)
  private readonly training_entries = $derived(Object.entries(this.training))
  private readonly target_entries = $derived(Object.entries(this.targets))
  private readonly openness_entries = $derived(
    Object.entries(this.openness) as [OpennessPart, TrainFilterMode][],
  )

  constructor(
    readonly training_sets: string[],
    readonly default_targets: TargetFilter = require_forces,
  ) {
    this.targets = { ...default_targets }
  }

  get default_targets_param(): string {
    return modes_to_tokens(target_output_keys, this.default_targets).join(`,`)
  }

  // number of active non-default constraints (drives filter-button badges)
  get n_active(): number {
    return (
      this.training_entries.length +
      this.openness_entries.length +
      (this.targets_param === this.default_targets_param ? 0 : 1)
    )
  }

  matches = (model: FilterableModel): boolean => this.matches_except(model, {})

  // Facet counts retain every other constraint, including other entries in the
  // same training/target filter, so they describe the current view.
  matches_except = (
    model: FilterableModel,
    ignored: {
      training?: string
      target?: TargetOutput
      openness?: OpennessPart
      fs_mode?: boolean
    },
  ): boolean => {
    const openness_ok = this.openness_entries.every(
      ([key, mode]) =>
        key === ignored.openness || model.openness[key] === (mode === `require`),
    )
    if (!openness_ok) return false
    const { outputs, fs_mode } = parse_targets(model.targets)
    const outputs_ok = this.target_entries.every(
      ([key, mode]) =>
        key === ignored.target || outputs.has(key) === (mode === `require`),
    )
    if (!outputs_ok) return false
    // direct/gradient also drops models without any force/stress prediction
    if (!ignored.fs_mode && this.fs_mode !== `any` && fs_mode !== this.fs_mode)
      return false
    return this.training_entries.every(
      ([key, mode]) =>
        key === ignored.training ||
        model.training_sets.includes(key) === (mode === `require`),
    )
  }

  // models these filters hide, split into energy-only ones hidden solely by a required
  // forces constraint and those hidden by any other constraint (explains table counts)
  hidden_counts = (models: FilterableModel[]): { energy_only: number; other: number } => {
    const hidden = models.filter((model) => !this.matches(model))
    const energy_only =
      this.targets.F === `require`
        ? hidden.filter((model) => this.matches_except(model, { target: `F` })).length
        : 0
    return { energy_only, other: hidden.length - energy_only }
  }

  set_training = (key: string, mode: TrainFilterMode): void =>
    toggle_mode(this.training, key, mode)
  set_target = (key: TargetOutput, mode: TrainFilterMode): void =>
    toggle_mode(this.targets, key, mode)
  set_openness = (key: OpennessPart, mode: TrainFilterMode): void =>
    toggle_mode(this.openness, key, mode)

  clear = (): void => {
    this.training = {}
    this.openness = {}
    this.targets = { ...this.default_targets }
    this.fs_mode = `any`
  }

  // replace every constraint at once (e.g. the "Compliant models" preset)
  apply = ({
    training,
    openness,
    targets = this.default_targets,
    fs_mode = `any`,
  }: FilterConfig): void => {
    this.training = { ...training }
    this.openness = { ...openness }
    this.targets = { ...targets }
    this.fs_mode = fs_mode
  }

  // Copy active filters so exports do not change with subsequent UI edits.
  get config(): FilterConfig {
    return {
      training: { ...this.training },
      openness: { ...this.openness },
      targets: { ...this.targets },
      fs_mode: this.fs_mode,
    }
  }

  read = (params: URLSearchParams): void => {
    const tokens = (key: string) => params.get(key)?.split(`,`) ?? []
    this.training = modes_from_tokens(tokens(`train`), this.training_sets)
    this.openness = modes_from_tokens(tokens(`openness`), openness_keys)

    // absent param = default_targets; present-but-empty `targets=` = no filter
    const target_tokens = tokens(`targets`)
    // not `key in TARGET_OUTPUTS`, which accepts prototype keys like toString
    const targets = modes_from_tokens(target_tokens, target_output_keys)
    this.targets = params.get(`targets`) === null ? { ...this.default_targets } : targets
    this.fs_mode = target_tokens.findLast((token) => is_one_of(FS_MODES, token)) ?? `any`

    this.show_heatmap = bool_from_param(params, `heatmap`, true)
    this.show_selected_only = bool_from_param(params, `selected_only`)
  }

  // canonical serialization of the targets + fs_mode constraints (F,-M,direct)
  get targets_param(): string {
    return [
      ...modes_to_tokens(target_output_keys, this.targets),
      ...(this.fs_mode === `any` ? [] : [this.fs_mode]),
    ].join(`,`)
  }

  get url_entries(): UrlParamEntry[] {
    return [
      [`train`, modes_to_tokens(this.training_sets, this.training).join(`,`)],
      [`openness`, modes_to_tokens(openness_keys, this.openness).join(`,`)],
      [`targets`, this.targets_param, this.default_targets_param],
      bool_url_entry(`heatmap`, this.show_heatmap, true),
      bool_url_entry(`selected_only`, this.show_selected_only),
    ]
  }
}
