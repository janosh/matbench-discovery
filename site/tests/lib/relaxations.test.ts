import { createHash } from 'node:crypto'
import { deflateRawSync, gzipSync } from 'node:zlib'
import blocks from '#figs/relaxation-blocks.json.gz'
import { to_download_url } from '#lib'
import { MODELS } from '#lib/models.svelte.ts'
import {
  displacement_diff,
  leaderboard_rmsd,
  model_structure,
  structure_text,
  wbm_structure,
} from '#lib/relaxations.ts'
import { expect, it, vi } from 'vite-plus/test'
import { gzipped_json_response } from '../index.ts'

const digest = (bytes: Uint8Array) => createHash(`sha256`).update(bytes).digest(`hex`)
const partial = (bytes: Uint8Array<ArrayBuffer>, range = `40-${39 + bytes.length}`) =>
  new Response(bytes, { status: 206, headers: { 'Content-Range': `bytes ${range}/900` } })
// Serve HTTP ranges of the file a URL names and record them.
const range_fetch = (
  file: (url: string) => Uint8Array<ArrayBuffer>,
  ranges: string[] = [],
) =>
  vi.fn(async (url: string, { headers }: { headers: { Range: string } }) => {
    ranges.push(headers.Range)
    const [start, end] = headers.Range.slice(6).split(`-`).map(Number)
    return new Response(file(url).slice(start, end + 1), {
      status: 206,
      headers: { 'Content-Range': `bytes ${start}-${end}/${file(url).length}` },
    })
  })

it(`reads leaderboard RMSDs by ID from two pages and one cached tail per file`, async () => {
  // PyArrow pages of two rows: Zstd, BYTE_STREAM_SPLIT doubles and offset indexes.
  // wbm-2-474 0.0046…, wbm-2-9 null | wbm-1-2 0, wbm-2-5 -0.5 | wbm-2-7 NaN
  // Buffer, not Uint8Array.fromBase64: CI runs Node 24
  const small = new Uint8Array(
    Buffer.from(
      `UEFSMRUAFTwVSCwVBBUAFQYVBgAAKLUv/SAe3QAAqAIAAAAEAQkAAAB3Ym0tMi00NzQHOQEAoJhMFQAVOBVKLBUEFQAVBhUGAAAotS/9IBzhAAACAAAABAEHAAAAd2JtLTEtMgcAAAB3Ym0tMi01FQAVIhU0LBUCFQAVBhUGAAAotS/9IBGJAAACAAAAAgEHAAAAd2JtLTItNxUAFRwVLiwVBBUSFQYVBgAAKLUv/SAOcQAAAgAAAAMBIjMb0nYBcz8VABUsFTIsFQQVEhUGFQYAACi1L/0gFoUAAFACAAAABAEA4AC/AQAcMAIVABUcFS4sFQIVEhUGFQYAACi1L/0gDnEAAAIAAAACAQAAAAAAAPh/GTwWCBVqFgAAFnIVbBYEABbeARVWFggAGTYgHA4AGTwWtAIVUBYAABaEAxVUFgQAFtgDFVAWCAAAFQQZPDUAGAZzY2hlbWEVBAAVDCUCGAttYXRlcmlhbF9pZCUATBwAAAAVCiUCGBVzdHJ1Y3R1cmVfcm1zZF92c19kZnQAFgoZHBksJgAcFQwZJQYAGRgLbWF0ZXJpYWxfaWQVDBYKFvwBFqwCJghJHBUAFQAVBgA8FkoZBhkmAAoAABaoBBU8ACYAHBUKGSUGEhkYFXN0cnVjdHVyZV9ybXNkX3ZzX2RmdBUMFgoWygEW9AEmtAJJHBUAFRIVBgA8KQYZJgIIAAAW5AQVNgAWxgMWCiYIFqAEACggcGFycXVldC1jcHAtYXJyb3cgdmVyc2lvbiAyNS4wLjAZLBwAABwAAAAEAQAAUEFSMQ==`,
      `base64`,
    ),
  )
  // Zeros before the footer keep every offset and put the file's layout in the
  // proportions of the published ones: the tail starts at byte 256, after the pages
  // (4 to 275) and before the two offset indexes (276 to 332).
  const [footer, padding] = [333, 32 * 1024 + 256 - small.length]
  const padded = new Uint8Array(small.length + padding)
  padded.set(small.subarray(0, footer))
  padded.set(small.subarray(footer), footer + padding)
  const files = { small, padded }
  const model = MODELS.find((entry) => entry.metrics?.geo_opt?.index_file)
  const geo = model?.metrics?.geo_opt
  const analysis = geo?.[`symprec=1e-5`]
  if (!model || !analysis?.analysis_file) throw new Error(`Expected symmetry data`)
  const { analysis_file } = analysis
  const ranges: string[] = []
  vi.stubGlobal(
    `fetch`,
    range_fetch((url) => (url.endsWith(`padded`) ? padded : small), ranges)
      .mockResolvedValueOnce(
        await gzipped_json_response({
          version: 2,
          member_rows: 2,
          offsets: [0, 1, 2, 3],
          member_sha256: [`a`, `b`, `c`],
          ranges: [
            [`wbm-1-`, 2, 3, 1],
            [`wbm-2-`, 5, 5, 1],
            [`wbm-2-`, 7, 7, 2],
            [`wbm-2-`, 9, 9, 0],
            [`wbm-2-`, 474, 474, 0],
          ],
        }),
      )
      .mockResolvedValueOnce(new Response(small)),
  )
  // Points the model's analysis file at one of the two fixtures.
  const score = (id: string, name: keyof typeof files = `small`) => {
    const file = { ...analysis_file, url: `https://example.com/${name}` }
    const symmetry = { ...analysis, analysis_file: { ...file, size: files[name].length } }
    const geo_opt = { ...geo, 'symprec=1e-5': symmetry }
    return leaderboard_rmsd(id, { ...model, metrics: { ...model.metrics, geo_opt } })
  }
  // A failed tail download must not be cached.
  await expect(score(`wbm-1-2`)).rejects.toThrow(`HTTP 200`)
  expect(await score(`wbm-1-2`)).toBe(0)
  for (const [id, rmsd] of [
    [`wbm-2-474`, 0.004640068191019949],
    [`wbm-2-9`, null],
    // in no range: before the first, between two, another prefix on either side
    [`wbm-1-1`, undefined],
    [`wbm-2-473`, undefined],
    [`wbm-0-3`, undefined],
    [`wbm-3-1`, undefined],
  ] as const)
    expect(await score(id), id).toBe(rmsd)
  for (const [id, message] of [
    [`wbm-1-3`, `disagrees`], // indexed but absent from the analysis
    [`wbm-2-5`, `Invalid RMSD`], // negative
    [`wbm-2-7`, `Invalid RMSD`], // NaN
  ])
    await expect(score(id), id).rejects.toThrow(message)
  // The whole file fits in its tail, so all these lookups shared one request.
  expect(ranges).toEqual([`bytes=0-${small.length - 1}`])

  // Concurrent lookups share the tail and its offset indexes. Each fetches one page
  // per column: wbm-1-2 the second, wbm-2-474 the first.
  ranges.length = 0
  expect(
    await Promise.all([score(`wbm-1-2`, `padded`), score(`wbm-2-474`, `padded`)]),
  ).toEqual([0, 0.004640068191019949])
  const tail = `bytes=256-${padded.length - 1}`
  expect(ranges.toSorted()).toEqual(
    [tail, `bytes=57-110`, `bytes=194-235`, `bytes=4-56`, `bytes=154-193`].toSorted(),
  )
  // Another file replaces the tail.
  expect(await score(`wbm-1-2`)).toBe(0)
  expect(await score(`wbm-1-2`, `padded`)).toBe(0)
  expect(ranges.filter((range) => range === tail)).toHaveLength(2)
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
  const archive = new Uint8Array(Buffer.concat(members))
  const fetch_mock = range_fetch(() => archive)
  vi.stubGlobal(`fetch`, fetch_mock)
  const initial = (num: number) => wbm_structure(`wbm-2-${num}`, `initial`)
  const { structure, source } = await initial(10)
  expect(source).toBe(frame(10))
  expect(structure.sites[0].xyz).toEqual([0, 0, 1])
  expect((await initial(9)).source).toBe(frame(9))
  await expect(initial(8)).rejects.toThrow(`Unknown WBM material`)
  expect(fetch_mock).toHaveBeenCalledTimes(1)
  // Eight members fit. Rereading the first keeps it when the ninth arrives.
  // The ninth then evicts the second, and exactly eight stay cached.
  for (const num of [11, 12, 13, 14, 15, 16, 17, 9, 18, 12, 13, 14, 15, 16, 17, 18, 9])
    expect((await initial(num)).source).toBe(frame(num))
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
  // Wrong version, no member rows or ranges, offsets not one longer than checksums
  const invalids = [{ version: 1 }, { member_rows: 0 }, { ranges: [] }, { offsets: [0] }]
  for (const invalid of invalids) {
    fetch_mock.mockResolvedValueOnce(await index_response(invalid))
    await expect(load(), JSON.stringify(invalid)).rejects.toThrow(
      `Invalid geometry index`,
    )
  }
  fetch_mock.mockResolvedValueOnce(await index_response())
  expect(await model_structure(`wbm-3-70`, model)).toBeUndefined()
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
  const result = await load()
  if (!result) throw new Error(`Expected an indexed prediction`)
  expect(result.source).toBe(source)
  const { structure: cell } = result
  expect(cell.sites[0].xyz).toEqual([1, 0, 0])
  expect(displacement_diff(cell, cell)).toMatchObject({ rmsd: 0 })
  const doubled = { ...cell, sites: [...cell.sites, ...cell.sites] }
  expect(displacement_diff(cell, doubled)).toContain(`Displacement RMSD unavailable`)
  expect(structure_text(cell, `cif`)).toContain(`_space_group_IT_number 1\n`)
  expect(JSON.parse(structure_text(cell, `json`))).not.toHaveProperty(`symmetry`)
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
  expect((await model_structure(`wbm-3-7`, other))?.source).toBe(source)
  expect((await load())?.source).toBe(source)
  const other_index = to_download_url(other.metrics?.geo_opt?.index_file?.url ?? ``)
  expect(fetch_mock.mock.calls).toEqual([[other_index], [other_index]])
})
