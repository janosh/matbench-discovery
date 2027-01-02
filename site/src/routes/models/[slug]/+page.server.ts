import { MODELS } from '#lib/models.svelte.ts'
import { model_role_from_targets } from '#lib/metrics.ts'
import { model_details } from '#lib/server/model-details.ts'
import { read_md_per_system } from '#lib/server/predictions.ts'
import { error } from '@sveltejs/kit'
import { format_num } from 'svelte-widgets/format'
import type { EntryGenerator, PageServerLoad } from './$types'

export const entries: EntryGenerator = () =>
  MODELS.map(({ model_key: slug }) => ({ slug }))

export const load: PageServerLoad = async ({ params }) => {
  const model = MODELS.find(({ model_key }) => model_key === params.slug)

  if (!model) {
    error(404, `Model "${params.slug}" not found`)
  }
  return {
    title: model.model_name,
    description: `${model_role_from_targets(model.targets).label} with ${format_num(model.model_params, `.3~s`)} parameters trained on ${model.training_sets.join(`, `)}. Benchmark results, licenses and training details.`,
    model_key: model.model_key,
    md_per_system: await read_md_per_system(model),
    details: model_details(model.model_key),
  }
}
