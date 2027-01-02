import kappa_analysis from '#figs/kappa-103-analysis.jsonl'
import { kappa_material } from '#lib/materials.ts'
import { has_kappa_modes, type KappaModesModel } from '#lib/parity/kappa-modes.ts'
import { as_phonon_dos, kappa_parity_manifest } from '#lib/parity/kappa-parity.ts'
import type { KappaParityBase, KappaParityModel } from '#lib/parity/kappa-parity.ts'
import { error } from '@sveltejs/kit'
import type { PhononDos } from 'matterviz/spectral'
import { readFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import type { EntryGenerator, PageServerLoad } from './$types'

export const entries: EntryGenerator = () =>
  kappa_analysis.material_ids.map((material_id) => ({ material_id }))

// A page gets its material's part of these assets, which hold all (60 kB to 1 MB each).
const { base, model_assets } = kappa_parity_manifest
const cache: Record<string, unknown> = {}
const read_asset = (name: string): unknown =>
  (cache[name] ??= JSON.parse(
    gunzipSync(readFileSync(`static/kappa-parity/assets/${name}`)).toString(),
  ))

export const load: PageServerLoad = ({ params: { material_id } }) => {
  if (!kappa_analysis.material_ids.includes(material_id)) {
    error(404, `Material "${material_id}" is not in the κ-103 test set`)
  }
  const material = kappa_material(kappa_analysis, material_id)
  const title = `${material_id} ${material.formula} • Phonon materials`
  const { dft_dos } = read_asset(base.asset) as KappaParityBase
  const doses: Record<string, PhononDos> = {}
  // Modes are large, so only those of the model shown first
  const first = material.rows.find((row) => has_kappa_modes(row.model_key))?.model_key
  let modes: KappaModesModel[`materials`][string]
  for (const [model_key, assets] of Object.entries(model_assets)) {
    const { model } = read_asset(assets.parity.asset) as { model: KappaParityModel }
    const dos = as_phonon_dos(model.ml_dos[material_id])
    if (dos) doses[model_key] = dos
    if (model_key === first && `modes` in assets) {
      const modes_asset = read_asset(assets.modes.asset) as { model: KappaModesModel }
      modes = modes_asset.model.materials[material_id]
    }
  }
  const description = `Thermal conductivity, phonon density of states and band structure of ${material.formula} (${material_id}) from PBE and ${material.rows.length} machine learning models.`
  // +layout.svelte sets the title and description
  return {
    material,
    title,
    description,
    dft_dos: as_phonon_dos(dft_dos[material_id]),
    doses,
    modes,
  }
}
