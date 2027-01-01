// Shared ref-line idioms for the inline matterviz figures in site/src/routes.
import { MODELS } from '#lib/models.svelte.ts'
import type { ModelData } from '#lib/types.ts'
import type { LegendConfig, RefLine } from 'matterviz/plot'

// === multi-model payload styling ===
// .jsonl payloads hold position-independent data only (no style/order) so models merge
// cleanly. The json_payload plugin (vite.config.ts) runs each through attach_style on
// import, so pages get models pre-styled in discovery-F1-desc leaderboard order;
// order_models re-sorts the few figures wanting a different order (MAE, AUC, sigma).

// fixed line style + discovery metrics (unique-prototypes test set), keyed only by the
// immutable model_key. Display labels are presentation and never identify records.
const model_meta: Record<
  string,
  Pick<ModelData, `color` | `dash`> & { f1: number; mae: number }
> = {}
for (const model of MODELS) {
  const metrics = model.metrics?.discovery?.unique_prototypes
  model_meta[model.model_key] = {
    color: model.color,
    dash: model.dash,
    f1: metrics?.F1 ?? -Infinity,
    mae: metrics?.MAE ?? Infinity,
  }
}
const meta = (model: { model_key: string }) => model_meta[model.model_key]
// discovery MAE key (ascending = best first) for the hull-dist box + rolling figures
export const model_mae = (model: { model_key: string }): number =>
  meta(model)?.mae ?? Infinity

// non-mutating re-sort by a numeric key (ascending = first), e.g. model_mae or
// (m) => -m.auc. attach_style adds color and dash, so this only reorders.
export const order_models = <T>(models: T[], order: (model: T) => number): T[] =>
  models.toSorted((row_a, row_b) => order(row_a) - order(row_b))

// import-time pass (run by the json_payload plugin): attach each model's fixed line style
// and sort into discovery-F1-desc leaderboard order. Deriving it on import keeps the
// committed .jsonl position-independent and merge-friendly.
export const attach_style = <
  T extends { model_key: string; label: string },
  P extends { models: T[] },
>(
  payload: P,
  // explicit: spreading the generic P would intersect models with the unstyled T[]
): Omit<P, 'models'> & { models: (T & Pick<ModelData, `color` | `dash`>)[] } => ({
  ...payload,
  models: order_models(
    payload.models.map((model) => ({
      ...model,
      color: meta(model)?.color,
      dash: meta(model)?.dash,
    })),
    (model) => -(meta(model)?.f1 ?? -Infinity),
  ),
})

export const dashed = { dash: `4`, width: 1 }

// Default series colors across data/model histograms
// (blue = primary/stable series, red = secondary/unstable series)
export const series_blue = `#636efa`
export const series_red = `#ef553b`

// Static legend (no search input): matterviz moves it out of the plot if it covers too much
export const static_legend: LegendConfig = { draggable: false, filterable: false }

// full-span y=x parity diagonal; a diagonal ref line is clipped to the axis range
// (unlike a 2-point data series, it always reaches both plot corners)
export const parity_diagonal: RefLine = {
  type: `diagonal`,
  slope: 1,
  intercept: 0,
  label: `DFT = ML`,
  show_in_legend: true,
  style: { dash: `4 4`, color: `gray` },
}

// dashed vertical line whose label sits in the top margin, above the plot area. The
// tooltip shows over line and label, for values the label leaves out.
export const labeled_vline = (x: number, text: string, tooltip?: string): RefLine => ({
  type: `vertical`,
  x,
  style: dashed,
  tooltip,
  annotation: { text, gap: 0, edge_padding: 0, offset: { y: -5 } },
})

// line-less label centered mid-plot (e.g. stable/unstable region labels)
export const floating_label = (x: number, text: string, color: string): RefLine => ({
  type: `vertical`,
  x,
  style: { width: 0 },
  annotation: { text, position: `center`, font_size: `15px`, color },
})
