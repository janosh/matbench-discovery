import { ALL_METRICS } from '#lib/labels.ts'
import { model_metric_ranks, rank_color, RANKED_METRICS } from '#lib/rankings.ts'
import type { Label, ModelData } from '#lib/types.ts'
import { describe, expect, it } from 'vite-plus/test'

// minimal model stub with just the fields the ranked metric paths read
const make_model = (
  model_key: string,
  { cps, f1, κ_SRME }: { cps?: number; f1?: number; κ_SRME?: number } = {},
): ModelData =>
  ({
    model_key,
    CPS: cps ?? Number.NaN,
    metrics: {
      discovery: { unique_prototypes: { F1: f1 } },
      phonons: { kappa_103: { κ_SRME } },
    },
  }) as unknown as ModelData

const models = [
  make_model(`model-a`, { cps: 0.9, f1: 0.8, κ_SRME: 0.4 }),
  make_model(`model-b`, { cps: 0.7, f1: 0.9, κ_SRME: 0.4 }),
  make_model(`model-c`, { cps: 0.8, f1: 0.8, κ_SRME: 0.3 }),
]

const rank_of = (model_key: string, metric_key: string) =>
  model_metric_ranks(model_key, models, RANKED_METRICS).find(
    ({ metric }) => metric.key === metric_key,
  )
const rank_keys = (model_key: string, metrics: readonly Label[] = RANKED_METRICS) =>
  model_metric_ranks(model_key, models, metrics).map(({ metric }) => metric.key)

describe(`model_metric_ranks`, () => {
  it.each([
    [`model-a`, `CPS`, 1, 100], // higher=better
    [`model-b`, `CPS`, 3, 0],
    [`model-b`, `F1`, 1, 100],
    [`model-c`, `κ_SRME`, 1, 100], // lower=better
    // ties share the better rank
    [`model-a`, `F1`, 2, 50],
    [`model-c`, `F1`, 2, 50],
    [`model-a`, `κ_SRME`, 2, 50],
  ])(`%s ranks %s #%d of 3 with blue share %d`, (model_key, metric_key, rank, blue) => {
    expect(rank_of(model_key, metric_key)).toMatchObject({ rank, n_models: 3 })
    expect(rank_color(rank, 3)).toContain(`var(--link-color) ${blue}%`)
  })

  it(`omits metrics the model has no value for`, () => {
    expect(rank_keys(`model-c`)).toEqual([`CPS`, `F1`, `κ_SRME`])
  })

  it(`returns [] for unknown model keys`, () => {
    expect(model_metric_ranks(`no-such-model`, models, RANKED_METRICS)).toEqual([])
  })

  it(`custom metric list restricts which metrics get ranked`, () => {
    expect(rank_keys(`model-a`, [ALL_METRICS.F1])).toEqual([`F1`])
  })

  it(`RANKED_METRICS carry task-prefixed labels and leaderboard hrefs`, () => {
    expect(
      RANKED_METRICS.map(({ label, rank_href }) => [label, rank_href]),
    ).toStrictEqual([
      [`CPS`, `/`],
      [`Discovery F1`, `/benchmarks/discovery`],
      [`Geo Opt RMSD AUC`, `/benchmarks/geo-opt`],
      [`Phonons κ<sub>SRME</sub>`, `/benchmarks/phonons`],
      [`MD CMDS`, `/benchmarks/md`],
      [`Diatomics CDS`, `/benchmarks/diatomics`],
    ])
  })
})
