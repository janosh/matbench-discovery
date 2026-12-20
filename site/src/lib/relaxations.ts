import blocks_by_kind from '#figs/relaxation-blocks.json.gz'
import { to_download_url } from '#lib'
import { load_json_asset } from '#lib/asset-loader.ts'
import type { ModelData } from '#lib/types.ts'
import data_files from '$pkg/data-files.yml'
import { decompress } from 'fzstd'
import { parquetMetadataAsync, parquetReadObjects } from 'hyparquet'
import type { AnyStructure } from 'matterviz/structure'
import { STRUCT_TEXT_FORMATS } from 'matterviz/structure/export'
import { parse_xyz, structure_from_json_value } from 'matterviz/structure/parse'
import { compute_structure_diff } from 'matterviz/structure-diff'
import { lower_bound, to_error } from 'svelte-widgets/utils'

interface GeometryIndex {
  version: number
  member_rows: number
  offsets: number[]
  ranges: [string, number, number, number][]
  member_sha256: string[]
}

const numeric = new Intl.Collator(`en`, { numeric: true })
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

// Every model's index stays cached: with predictions in material-ID order each holds at
// most ~1.5k ranges (~110 kB of JSON).
async function prediction_member(id: string, model: ModelData) {
  const geo = model.metrics?.geo_opt
  if (!geo?.index_file?.url || !geo.pred_file?.url)
    throw new Error(`Missing geometry files for ${model.model_name}`)
  const index = await load_json_asset<GeometryIndex>(
    to_download_url(geo.index_file.url),
    ({ version, member_rows, ranges, offsets, member_sha256 }) => {
      if (
        version !== 2 ||
        !(member_rows > 0) ||
        !ranges?.length ||
        offsets?.length !== member_sha256?.length + 1
      )
        throw new Error(`Invalid geometry index for ${model.model_name}`)
    },
  )
  const split = id.lastIndexOf(`-`) + 1
  const prefix = id.slice(0, split)
  const num = Number(id.slice(split))
  const pos = lower_bound(index.ranges.length, (idx) => {
    const [key, , end] = index.ranges[idx]
    return key > prefix || (key === prefix && end >= num)
  })
  const range = index.ranges[pos]
  if (!range || range[0] !== prefix || range[1] > num) return undefined
  return { index, idx: range[3], url: geo.pred_file.url }
}

// The footer and both offset indexes start 20 to 25 kB before the end of every analysis
// file. Keep that tail of one file, so a lookup only fetches its two data pages.
const tail_size = 32 * 1024
let tail: { url: string; bytes: Promise<ArrayBuffer> } | undefined

// Both tolerances share this column. Parquet keeps prediction order, so only
// the rows in the selected gzip member can contain this ID.
export async function leaderboard_rmsd(id: string, model: ModelData) {
  const member = await prediction_member(id, model)
  if (!member) return undefined
  const { member_rows } = member.index
  const ref = model.metrics?.geo_opt?.[`symprec=1e-5`]?.analysis_file
  if (!ref?.url || !ref.size) throw new Error(`No RMSD data for ${model.model_name}`)
  const { url, size } = ref
  const tail_start = Math.max(size - tail_size, 0)
  if (tail?.url !== url) {
    const bytes = read_range(url, tail_start, size)
    tail = { url, bytes }
    bytes.catch(() => {
      if (tail?.bytes === bytes) tail = undefined
    })
  }
  const { bytes } = tail
  const file = {
    byteLength: size,
    slice: async (start: number, stop = size) =>
      start < tail_start
        ? read_range(url, start, stop)
        : (await bytes).slice(start - tail_start, stop - tail_start),
  }
  const rows = await parquetReadObjects({
    file,
    metadata: await parquetMetadataAsync(file, { initialFetchSize: tail_size }),
    columns: [`material_id`, `structure_rmsd_vs_dft`],
    rowStart: member.idx * member_rows,
    rowEnd: (member.idx + 1) * member_rows,
    useOffsetIndex: true,
    filter: { material_id: { $eq: id } },
    compressors: { ZSTD: (page) => decompress(page) },
  })
  if (rows.length !== 1)
    throw new Error(`Geometry index disagrees with symmetry analysis for ${id}`)
  const rmsd: unknown = rows[0].structure_rmsd_vs_dft
  if (rmsd === null || (typeof rmsd === `number` && Number.isFinite(rmsd) && rmsd >= 0))
    return rmsd
  throw new Error(`Invalid RMSD for ${id}`)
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
        return new Response(
          new Blob([bytes]).stream().pipeThrough(new DecompressionStream(format)),
        ).text()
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
      const source = `${lines.slice(idx, end).join(`\n`)}\n`
      return { structure: parse_xyz(source), source }
    }
    idx = end
  }
  throw new Error(`No ${kind} structure for ${id}`)
}

export async function model_structure(id: string, model: ModelData) {
  const member = await prediction_member(id, model)
  if (!member) return undefined
  const { index, idx, url } = member
  const rows = await block(
    url,
    index.offsets[idx],
    index.offsets[idx + 1],
    index.member_sha256[idx],
    `gzip`,
  )
  for (const source of rows.split(/(?<=\n)/u)) {
    const row = JSON.parse(source) as { material_id: string; structure: unknown }
    if (row.material_id === id)
      return { structure: structure_from_json_value(row.structure), source }
  }
  throw new Error(`Geometry index disagrees with predictions for ${id}`)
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

export function structure_text(structure: AnyStructure, format: `json` | `xyz` | `cif`) {
  // The full-cell CIF lists only the identity operation. ASE also requires the
  // corresponding P1 number. Keep this export setting out of the measured symmetry.
  const input =
    format === `cif` ? { ...structure, symmetry: { space_group_number: 1 } } : structure
  return STRUCT_TEXT_FORMATS[format].to_str(input)
}
