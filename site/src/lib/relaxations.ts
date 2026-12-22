import blocks_by_kind from '#figs/relaxation-blocks.json.gz'
import { to_download_url } from '#lib'
import { load_json_asset } from '#lib/asset-loader.ts'
import type { ModelData } from '#lib/types.ts'
import data_files from '$pkg/data-files.yml'
import type { AnyStructure } from 'matterviz/structure'
import { parse_xyz, structure_from_json_value } from 'matterviz/structure/parse'
import { compute_structure_diff } from 'matterviz/structure-diff'
import { to_error } from 'svelte-widgets/utils'

interface GeometryIndex {
  version: number
  offsets: number[]
  ranges: [string, number, number, number][]
  member_sha256: string[]
}

async function read_range(url: string, start: number, stop: number) {
  const response = await fetch(to_download_url(url), {
    headers: { Range: `bytes=${start}-${stop - 1}` },
  })
  if (
    response.status !== 206 ||
    !response.headers.get(`Content-Range`)?.startsWith(`bytes ${start}-${stop - 1}/`)
  ) {
    await response.body?.cancel()
    throw new Error(`Expected partial download, got HTTP ${response.status}`)
  }
  const bytes = await response.arrayBuffer()
  if (bytes.byteLength !== stop - start) throw new Error(`Incomplete range response`)
  return bytes
}

const numeric = new Intl.Collator(`en`, { numeric: true })
// Every model's index stays cached: with predictions in material-ID order each holds at
// most ~1.5k ranges (~110 kB of JSON).
export async function model_structure(id: string, model: ModelData) {
  const geo = model.metrics?.geo_opt
  if (!geo?.index_file?.url || !geo.pred_file?.url)
    throw new Error(`Missing geometry files for ${model.model_name}`)
  const index = await load_json_asset<GeometryIndex>(
    to_download_url(geo.index_file.url),
    ({ version, ranges, offsets, member_sha256 }) => {
      if (
        version !== 2 ||
        !ranges?.length ||
        offsets?.length !== member_sha256?.length + 1
      )
        throw new Error(`Invalid geometry index for ${model.model_name}`)
    },
  )
  const split = id.lastIndexOf(`-`) + 1
  const prefix = id.slice(0, split)
  const num = Number(id.slice(split))
  const range = index.ranges.find(
    ([key, first, last]) => key === prefix && first <= num && num <= last,
  )
  if (!range) return undefined
  const idx = range[3]
  const rows = await block(
    geo.pred_file.url,
    index.offsets[idx],
    index.offsets[idx + 1],
    index.member_sha256[idx],
    `gzip`,
  )
  for (const line of rows.split(`\n`).filter(Boolean)) {
    const row = JSON.parse(line) as { material_id: string; structure: unknown }
    if (row.material_id === id) return structure_from_json_value(row.structure)
  }
  throw new Error(`Geometry index disagrees with predictions for ${id}`)
}

// Keep the eight most recently used decoded members. Checksums identify them, so a
// model change reuses both WBM blocks.
const blocks = new Map<string, Promise<string>>()
function block(
  url: string,
  start: number,
  stop: number,
  digest: string,
  format: CompressionFormat,
) {
  const cached = blocks.get(digest)
  if (cached) blocks.delete(digest)
  else if (blocks.size >= 8) blocks.delete([...blocks.keys()][0])
  const request: Promise<string> =
    cached ??
    read_range(url, start, stop)
      .then(async (bytes) => {
        const hash = new Uint8Array(await crypto.subtle.digest(`SHA-256`, bytes))
        // Uint8Array.toHex needs a 2025 browser.
        const hex = Array.from(hash, (byte) => byte.toString(16).padStart(2, `0`))
        if (hex.join(``) !== digest) throw new Error(`Structure block checksum mismatch`)
        const inflated = new Blob([bytes])
          .stream()
          .pipeThrough(new DecompressionStream(format))
        return new Response(inflated).text()
      })
      .catch((error: unknown) => {
        if (blocks.get(digest) === request) blocks.delete(digest)
        throw error
      })
  blocks.set(digest, request)
  return request
}

export async function wbm_structure(id: string, kind: `initial` | `relaxed`) {
  const archive = data_files[`wbm_${kind}_atoms`]
  const entry = blocks_by_kind[kind].findLast(
    ([first]) => numeric.compare(first, id) <= 0,
  )
  if (!entry || typeof archive === `string`) throw new Error(`Unknown WBM material ${id}`)
  const [, ...range] = entry
  const frames = await block(archive.url, ...range, `deflate-raw`)
  const lines = frames.split(`\n`)
  for (let idx = 0; idx < lines.length - 1;) {
    const count = Number(lines[idx])
    if (!Number.isInteger(count) || count < 1) throw new Error(`Invalid WBM atom count`)
    const end = idx + count + 2
    if (lines[idx + 1].split(` `).includes(`material_id=${id}`)) {
      return parse_xyz(`${lines.slice(idx, end).join(`\n`)}\n`)
    }
    idx = end
  }
  throw new Error(`No ${kind} structure for ${id}`)
}

// A valid StructureMatcher score can compare cells with different site counts.
export function displacement_diff(dft: AnyStructure, predicted: AnyStructure) {
  if (dft.sites.length !== predicted.sites.length)
    return `Displacement RMSD unavailable. Site counts differ (DFT ${dft.sites.length}, model ${predicted.sites.length}).`
  try {
    return compute_structure_diff(dft, predicted, { remove_drift: true })
  } catch (error) {
    return to_error(error).message
  }
}
