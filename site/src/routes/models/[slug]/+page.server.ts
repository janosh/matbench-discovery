import { MODELS } from '#lib/models.svelte.ts'
import { model_details } from '#lib/server/model-details.ts'
import { read_md_per_system } from '#lib/server/predictions.ts'
import { error } from '@sveltejs/kit'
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
    model_key: model.model_key,
    md_per_system: await read_md_per_system(model),
    details: model_details(model.model_key),
  }
}
