// One model's κ-103 analysis: 9 kB gzipped instead of 260 kB for all models
import kappa_analysis from '#figs/kappa-103-analysis.jsonl'
import type { KappaModelAnalysis } from '#lib/parity/kappa-parity.ts'
import { error } from '@sveltejs/kit'
import type { EntryGenerator, RequestHandler } from './$types'

export const prerender = true

const { material_ids, formulas, spg_nums, kappa_dft, models } = kappa_analysis

export const entries: EntryGenerator = () => models.map(({ model_key }) => ({ key: model_key }))

export const GET: RequestHandler = ({ params }) => {
  const model = models.find(({ model_key }) => model_key === params.key)
  if (!model) error(404, `No κ analysis for ${params.key}`)
  return Response.json({ material_ids, formulas, spg_nums, kappa_dft, model } satisfies KappaModelAnalysis)
}
