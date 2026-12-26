import { split_votes, symmetry_parity_url } from '#lib/parity/symmetry-parity.ts'
import type { SymmetryBase } from '#lib/parity/symmetry-parity.ts'
import { error } from '@sveltejs/kit'
import { readFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import type { EntryGenerator, RequestHandler } from './$types'

export const prerender = true

// relative to site/, where vite runs
const asset = gunzipSync(readFileSync(`static${symmetry_parity_url(`all`)}`))
const files = split_votes(JSON.parse(asset.toString()) as SymmetryBase)

export const entries: EntryGenerator = () => [...files.keys()].map((file) => ({ file }))

export const GET: RequestHandler = ({ params: { file } }) =>
  files.has(file) ? Response.json(files.get(file)) : error(404, `No votes ${file}`)
