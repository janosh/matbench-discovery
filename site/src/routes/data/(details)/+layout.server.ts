import DATASETS from '$pkg/datasets.yml'
import { error } from '@sveltejs/kit'
import type { LayoutServerLoad } from './$types'

export const load: LayoutServerLoad = ({ params, route }) => {
  // WBM and MPtrj have routes of their own, so other pages don't load their figures' code
  const slug = params.slug ?? route.id.split(`/`).at(-1)
  const dataset = Object.values(DATASETS).find((entry) => entry.slug === slug)

  if (!dataset) {
    error(404, `Dataset "${slug}" not found`)
  }

  return { dataset }
}
