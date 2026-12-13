// Per-metric leaderboard ranks for a single model, shown as a "report card" on
// model detail pages. Values are read via the same label paths the metrics table
// uses, so ranks always agree with the leaderboard.
import { ALL_METRICS, MD_METRICS } from '#lib/labels.ts'
import { metric_value } from '#lib/metrics.ts'
import { is_finite_number } from 'matterviz/utils'
import type { Label, ModelData } from '#lib/types.ts'

// headline metrics to rank models by, with the page where each leaderboard lives.
// labels carry their task name for context on model detail pages
export const RANKED_METRICS: (Label & { rank_href: string })[] = [
  { ...ALL_METRICS.CPS, rank_href: `/` },
  { ...ALL_METRICS.F1, label: `Discovery F1`, rank_href: `/benchmarks/discovery` },
  { ...ALL_METRICS.RMSD, label: `Geo Opt RMSD AUC`, rank_href: `/benchmarks/geo-opt` },
  {
    ...ALL_METRICS.κ_SRME,
    label: `Phonons κ<sub>SRME</sub>`,
    rank_href: `/benchmarks/phonons`,
  },
  { ...MD_METRICS.md_combined_score, label: `MD CMDS`, rank_href: `/benchmarks/md` },
  {
    ...ALL_METRICS.diatomics_combined_score,
    label: `Diatomics CDS`,
    rank_href: `/benchmarks/diatomics`,
  },
]

// Mix theme-aware link blue (best) through muted purple to red (worst).
export const rank_color = (rank: number, n_models: number): string => {
  const frac = n_models > 1 ? (rank - 1) / (n_models - 1) : 0
  return `color-mix(in oklab, var(--link-color) ${Math.round(100 * (1 - frac))}%, var(--rank-worst-color))`
}

// 1-based competition rank of `value` among `all_values` (ties share the better rank);
// n_models counts the values ranked against, which must include `value` itself
export const competition_rank = (
  value: number,
  all_values: readonly number[],
  better: Label[`better`],
) => {
  let n_better = 0
  for (const other of all_values) {
    if (better === `lower` ? other < value : other > value) n_better++
  }
  return { rank: n_better + 1, n_models: all_values.length }
}

// Compute the model's rank among `models` for each metric it has a value for.
// Resolve the model from the supplied cohort so computed-on-the-fly scores are used.
export function model_metric_ranks<M extends Label>(
  model_key: string,
  models: ModelData[],
  metrics: readonly M[],
) {
  const model = models.find((entry) => entry.model_key === model_key)
  if (!model) return []

  return metrics.flatMap((metric) => {
    const value = metric_value(model, metric)
    if (!is_finite_number(value)) return []
    const all_values = models
      .map((entry) => metric_value(entry, metric))
      .filter(is_finite_number)
    return [{ metric, ...competition_rank(value, all_values, metric.better), value }]
  })
}
