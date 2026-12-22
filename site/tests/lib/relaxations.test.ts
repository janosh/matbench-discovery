import { createHash } from 'node:crypto'
import { deflateRawSync, gzipSync } from 'node:zlib'
import blocks from '#figs/relaxation-blocks.json.gz'
import { to_download_url } from '#lib'
import { MODELS } from '#lib/models.svelte.ts'
import { displacement_diff, model_structure, wbm_structure } from '#lib/relaxations.ts'
import { parse_xyz, structure_from_json_value } from 'matterviz/structure/parse'
import { expect, it, vi } from 'vite-plus/test'
import { gzipped_json_response } from '../index.ts'

const digest = (bytes: Uint8Array) => createHash(`sha256`).update(bytes).digest(`hex`)
const partial = (bytes: Uint8Array<ArrayBuffer>, range = `40-${39 + bytes.length}`) =>
  new Response(bytes, { status: 206, headers: { 'Content-Range': `bytes ${range}/900` } })
// Serve HTTP ranges of an archive.
const range_fetch = (archive: Uint8Array<ArrayBuffer>) =>
  vi.fn((_url: string, { headers }: { headers: { Range: string } }) => {
    const [start, end] = headers.Range.slice(6).split(`-`).map(Number)
    const response = new Response(archive.slice(start, end + 1), {
      status: 206,
      headers: { 'Content-Range': `bytes ${start}-${end}/${archive.length}` },
    })
    return Promise.resolve(response)
  })

it(`reads the requested frame from a numeric WBM range and keeps recently used members`, async () => {
  const frame = (num: number) =>
    `1\nLattice="3 0 0 0 3 0 0 0 3" Properties=species:S:1:pos:R:3 material_id=wbm-2-${num} pbc="T T T"\nSi 0 0 ${num / 10}\n`
  // The first member holds wbm-2-9 and wbm-2-10, the other eight one frame each.
  const firsts = [9, 11, 12, 13, 14, 15, 16, 17, 18]
  const members = firsts.map((num) =>
    deflateRawSync(num === 9 ? frame(9) + frame(10) : frame(num)),
  )
  let stop = 0
  vi.spyOn(blocks, `initial`, `get`).mockReturnValue(
    members.map((bytes, idx) => [
      `wbm-2-${firsts[idx]}`,
      stop,
      (stop += bytes.length),
      digest(bytes),
    ]),
  )
  const fetch_mock = range_fetch(new Uint8Array(Buffer.concat(members)))
  vi.stubGlobal(`fetch`, fetch_mock)
  const initial = (num: number) => wbm_structure(`wbm-2-${num}`, `initial`)
  const structure = await initial(10)
  expect(structure).toEqual(parse_xyz(frame(10)))
  expect(structure.sites[0].xyz).toEqual([0, 0, 1])
  await expect(initial(9)).resolves.toEqual(parse_xyz(frame(9)))
  await expect(initial(8)).rejects.toThrow(`Unknown WBM material`)
  expect(fetch_mock).toHaveBeenCalledTimes(1)
  // Eight members fit. Rereading the first keeps it when the ninth arrives.
  // The ninth then evicts the second, and exactly eight stay cached.
  for (const num of [11, 12, 13, 14, 15, 16, 17, 9, 18, 12, 13, 14, 15, 16, 17, 18, 9])
    await expect(initial(num)).resolves.toEqual(parse_xyz(frame(num)))
  expect(fetch_mock).toHaveBeenCalledTimes(9)
  await initial(11)
  expect(fetch_mock).toHaveBeenCalledTimes(10)
})

it(`rejects full or corrupt responses and retries only the indexed prediction member`, async () => {
  const [model, other] = MODELS.filter((entry) => entry.metrics?.geo_opt?.index_file?.url)
  const structure = {
    lattice: {
      matrix: [
        [2, 0, 0],
        [0, 2, 0],
        [0, 0, 2],
      ],
      pbc: [true, true, true],
    },
    sites: [{ species: [{ element: `Si`, occu: 1 }], abc: [0.5, 0, 0] }],
  }
  const source = `${JSON.stringify({ material_id: `wbm-3-7`, structure, energy: -1 })}\n`
  const bytes = gzipSync(source)
  const index = {
    version: 2,
    member_rows: 256,
    ranges: [
      [`wbm-2-`, 7, 7, 0],
      [`wbm-3-`, 7, 7, 1],
    ],
    offsets: [0, 40, 40 + bytes.length],
    member_sha256: [`wrong block`, digest(bytes)],
  }
  const fetch_mock = vi.fn()
  vi.stubGlobal(`fetch`, fetch_mock)
  const load = () => model_structure(`wbm-3-7`, model)
  const index_response = (patch = {}) => gzipped_json_response({ ...index, ...patch })
  // Wrong version, no ranges, offsets not one longer than checksums
  const invalids = [{ version: 1 }, { ranges: [] }, { offsets: [0] }]
  for (const invalid of invalids) {
    fetch_mock.mockResolvedValueOnce(await index_response(invalid))
    await expect(load(), JSON.stringify(invalid)).rejects.toThrow(
      `Invalid geometry index`,
    )
  }
  fetch_mock.mockResolvedValueOnce(await index_response())
  for (const id of [`wbm-3-6`, `wbm-3-70`, `wbm-4-7`])
    // outside every indexed range
    await expect(model_structure(id, model)).resolves.toBeUndefined()
  for (const [response, message] of [
    [new Response(bytes), `HTTP 200`],
    [partial(bytes, `41-${40 + bytes.length}`), `HTTP 206`], // another range
    [partial(bytes.subarray(1), `40-${39 + bytes.length}`), `Incomplete range response`],
    [partial(new Uint8Array(bytes.length)), `checksum mismatch`],
  ] as const) {
    fetch_mock.mockResolvedValueOnce(response)
    await expect(load(), message).rejects.toThrow(message)
  }
  fetch_mock.mockResolvedValueOnce(partial(bytes))
  const cell = await load()
  if (!cell) throw new Error(`Expected an indexed prediction`)
  expect(cell).toEqual(structure_from_json_value(structure))
  expect(cell.sites[0].xyz).toEqual([1, 0, 0])
  expect(displacement_diff(cell, cell)).toMatchObject({ rmsd: 0 })
  const doubled = { ...cell, sites: [...cell.sites, ...cell.sites] }
  expect(displacement_diff(cell, doubled)).toContain(`Displacement RMSD unavailable`)
  const pred_url = to_download_url(model.metrics?.geo_opt?.pred_file?.url ?? ``)
  expect(fetch_mock).toHaveBeenLastCalledWith(pred_url, {
    headers: { Range: `bytes=40-${39 + bytes.length}` },
  })
  // Every index stays cached, so A -> B -> A downloads two. B's failed first download
  // is evicted and its retry refetches.
  fetch_mock.mockClear()
  fetch_mock.mockRejectedValueOnce(new Error(`offline`))
  await expect(model_structure(`wbm-3-7`, other)).rejects.toThrow(`offline`)
  fetch_mock.mockResolvedValueOnce(await index_response())
  await expect(model_structure(`wbm-3-7`, other)).resolves.toEqual(cell)
  await expect(load()).resolves.toEqual(cell)
  const other_index = to_download_url(other.metrics?.geo_opt?.index_file?.url ?? ``)
  expect(fetch_mock.mock.calls).toEqual([[other_index], [other_index]])
})
