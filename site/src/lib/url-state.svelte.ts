import { afterNavigate, goto, onNavigate, type AfterNavigate } from '$app/navigation'
import { page } from '$app/state'
import { untrack } from 'svelte'
import { is_d3_interpolate_name, type D3InterpolateName } from 'matterviz/colors'
import {
  sync_url_params as write_changed_url,
  type UrlParamEntry,
} from 'svelte-widgets/browser'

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
