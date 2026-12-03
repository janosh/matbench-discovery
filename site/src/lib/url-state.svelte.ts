import { afterNavigate, goto, onNavigate, type AfterNavigate } from '$app/navigation'
import { page } from '$app/state'
import { untrack } from 'svelte'
import { is_d3_interpolate_name, type D3InterpolateName } from 'matterviz/colors'
import {
  bool_from_param,
  bool_url_entry,
  sync_url_params as write_changed_url,
  type UrlParamEntry,
} from 'svelte-widgets/browser'
import { openness_keys, type OpennessPart, type Openness } from '#lib/types.ts'

// color_scale param: valid d3 interpolate names, defaulting to Viridis
export const url_color_scale = {
  default: `interpolateViridis` as D3InterpolateName,
  read: (params: URLSearchParams): D3InterpolateName => {
    const value = params.get(`color_scale`) ?? ``
    return is_d3_interpolate_name(value) ? value : url_color_scale.default
  },
  entry: (value: D3InterpolateName): UrlParamEntry => [
    `color_scale`,
    value,
    url_color_scale.default,
  ],
}

// === Metrics-table model filters (training data, openness, targets, heatmap) ===
// Encoded as:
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
//                         energy-only models hidden); `targets=` (empty) = no filter.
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
const DEFAULT_TARGETS = { F: `require` } as const
export const DEFAULT_TARGETS_PARAM = `F`
// Filter configuration shared by filter presets and table exports.
type FilterConfig = {
  training: ModeRecord<string>
  openness: ModeRecord<OpennessPart>
  targets?: ModeRecord<TargetOutput> // absent = default (require F)
  fs_mode?: FsMode
}
// minimal structural model shape keeps this module decoupled from #lib/types.js
type FilterableModel = {
  training_sets: string[]
  openness: Openness
  targets: string
}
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

export class UrlTableFilters {
  // dataset key -> require/exclude; keys absent from the record are unfiltered
  training = $state<ModeRecord<string>>({})
  // open (require) or closed (exclude) per part; absent parts are unfiltered
  openness = $state<ModeRecord<OpennessPart>>({})
  // predicted-output constraints; forces required by default (hides energy-only models)
  targets = $state<ModeRecord<TargetOutput>>({
    ...DEFAULT_TARGETS,
  })
  fs_mode = $state<FsMode>(`any`)
  show_heatmap = $state(true)
  show_selected_only = $state(false)
  private readonly training_entries = $derived(Object.entries(this.training))
  private readonly target_entries = $derived(Object.entries(this.targets))
  private readonly openness_entries = $derived(
    Object.entries(this.openness) as [OpennessPart, TrainFilterMode][],
  )

  constructor(readonly training_sets: string[]) {}

  // number of active non-default constraints (drives filter-button badges)
  get n_active(): number {
    return (
      this.training_entries.length +
      this.openness_entries.length +
      (this.targets_param === DEFAULT_TARGETS_PARAM ? 0 : 1)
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

  set_training = (key: string, mode: TrainFilterMode): void =>
    toggle_mode(this.training, key, mode)
  set_target = (key: TargetOutput, mode: TrainFilterMode): void =>
    toggle_mode(this.targets, key, mode)
  set_openness = (key: OpennessPart, mode: TrainFilterMode): void =>
    toggle_mode(this.openness, key, mode)

  clear = (): void => {
    this.training = {}
    this.openness = {}
    this.targets = { ...DEFAULT_TARGETS }
    this.fs_mode = `any`
  }

  // replace every constraint at once (e.g. the "Compliant models" preset)
  apply = ({
    training,
    openness,
    targets = DEFAULT_TARGETS,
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

    // absent param = default (require F); present-but-empty `targets=` = no filter
    const target_tokens = tokens(`targets`)
    // not `key in TARGET_OUTPUTS`, which accepts prototype keys like toString
    const targets = modes_from_tokens(target_tokens, target_output_keys)
    this.targets = params.get(`targets`) === null ? { ...DEFAULT_TARGETS } : targets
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
      [`targets`, this.targets_param, DEFAULT_TARGETS_PARAM],
      bool_url_entry(`heatmap`, this.show_heatmap, true),
      bool_url_entry(`selected_only`, this.show_selected_only),
    ]
  }
}

// Shallow goto() awaits route resolution before writing history, so bindings syncing in
// the same flush would each build on a `location` that earlier writes haven't reached yet
// and drop each other's params. Build on the latest requested URL until it has landed
// or a router navigation (which brings its own query) supersedes it.
let pending_url: URL | null = null

export function sync_url_params(entries: UrlParamEntry[], state: App.PageState): void {
  write_changed_url(entries, pending_url ?? location, (next_url) => {
    const requested_url = new URL(next_url, location.href)
    pending_url = requested_url
    void goto(next_url, { shallow: true, replace: true, state }).finally(() => {
      if (pending_url === requested_url) pending_url = null
    })
  })
}

let last_navigation: AfterNavigate | undefined
const popstate_queries = new WeakMap<Promise<void>, URLSearchParams>()

// Bind during component init. Wait for the router's first navigation before writing;
// late-mounted components read immediately, since Kit does not replay afterNavigate
// for them. Readers receive the latest navigation as well as the current query params.
export function bind_url_params(
  read_params: (params: URLSearchParams, navigation: AfterNavigate) => void,
  entries: () => UrlParamEntry[],
): void {
  let url_ready = $state(false)

  // Kit's history metadata retains the original router URL after shallow edits.
  // Capture the browser's restored query before destination components can write.
  onNavigate(({ type, complete }) => {
    if (type === `popstate` && !popstate_queries.has(complete)) {
      popstate_queries.set(complete, new URLSearchParams(location.search))
    }
  })
  const read_url = (
    navigation: AfterNavigate,
    params = popstate_queries.get(navigation.complete) ??
      new URLSearchParams(page.url.search),
  ) => {
    last_navigation = navigation
    read_params(params, navigation)
    url_ready = true
  }
  // Skip shallow goto()s: they are this module's own URL writes (sync_url_params).
  // Shallow popstates still read, since they restore a previously written query.
  afterNavigate((navigation) => {
    if (navigation.shallow && navigation.type === `goto`) return
    pending_url = null
    read_url(navigation)
  })

  // Normal navigations read the router's original query, before any URL writes.
  // Late mounts read shallow edits (which shallow goto() omits from page.url) here at
  // init, before the first render. Read from an effect instead, the writes land mid-flush,
  // which since Svelte 5.58.1 can re-run a keyed each item's {@const} before its {#if}
  // branch updates (DataTable sort headers read `rank` of null).
  if (last_navigation) {
    const navigation = last_navigation
    untrack(() => read_url(navigation, new URLSearchParams(location.search)))
  }

  $effect(() => {
    if (!url_ready) return
    sync_url_params(entries(), page.state)
  })
}
