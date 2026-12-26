import { clear_asset_cache } from '#lib/asset-loader.ts'
import {
  load_symmetry_parity,
  material_filter,
  model_keys,
} from '#lib/parity/symmetry-parity.ts'
import manifest from '#lib/parity/symmetry-parity-manifest.json'
import { beforeEach, expect, it, test } from 'vite-plus/test'
import { stub_json_routes } from '../index.ts'

beforeEach(clear_asset_cache)

const url = `/symmetry-parity/assets/${manifest.base.asset}`
const n_models = model_keys.length
// Starting and DFT groups, then every model's, each at both tolerances
const encode = (refs: number[], loose: number[], strict: number[]) =>
  String.fromCodePoint(...[...refs, ...loose, ...strict].map((num) => 48 + num))
const cast = (first: number, n_first: number, rest: number) =>
  model_keys.map((_, idx) => (idx < n_first ? first : rest))
// Two equal halves. With an odd number of models, the last finds a third group.
const half = Math.floor(n_models / 2)
const tie = (first: number, rest: number) =>
  model_keys.map((_, idx) => (idx < half ? first : idx < 2 * half ? rest : 9))
const base = {
  id_ranges: [
    [1, 1, 2],
    [2, 7, 7],
  ],
  formulas: [`Fe1`, `Fe1O1`, `K1`],
  groups: [
    encode([1, 2, 3, 230], cast(230, 1, 9), cast(5, n_models, 5)),
    encode([4, 4, 4, 4], tie(8, 6), tie(6, 8)),
    // the first model has no result at the loose tolerance
    encode([7, 7, 7, 7], cast(0, 1, 7), cast(7, n_models, 7)),
  ],
}

it(`reads every model's group and counts the votes at each tolerance`, async () => {
  const routes = stub_json_routes({ [url]: base })
  const table = await load_symmetry_parity(`all`)
  expect(routes).toHaveBeenCalledTimes(1)
  expect(table.ids).toEqual([`wbm-1-1`, `wbm-1-2`, `wbm-2-7`])
  expect([0, 1].map((prec) => [table.initial(0, prec), table.dft(0, prec)])).toEqual([
    [1, 3],
    [2, 230],
  ])
  expect([0, 1, n_models - 1].map((idx) => table.model_group(0, 0, idx))).toEqual([
    230, 9, 9,
  ])
  expect(table.model_group(0, 1, 0)).toBe(5)
  expect(table.model_group(2, 0, 0)).toBe(0)
  // The smaller group wins a tie in either order. A missing result leaves no votes.
  expect(
    table.counts.map((counts) =>
      Object.fromEntries(Object.entries(counts).map(([key, nums]) => [key, [...nums]])),
    ),
  ).toEqual([
    {
      top: [9, 6, 0],
      votes: [n_models - 1, half, 0],
      tied: [0, 1, 0],
      n_groups: [2, 2 + (n_models % 2), 0],
    },
    {
      top: [5, 6, 0],
      votes: [n_models, half, 0],
      tied: [0, 1, 0],
      n_groups: [1, 2 + (n_models % 2), 0],
    },
  ])
})

test.each([
  [{ groups: base.groups.slice(1) }, `Invalid symmetry groups: expected 3 rows, got 2`],
  [{ id_ranges: [[1, 1, 2]] }, `Invalid symmetry formulas: expected 2 rows, got 3`],
])(`rejects misaligned columns %#`, async (patch, message) => {
  stub_json_routes({ [url]: { ...base, ...patch } })
  await expect(load_symmetry_parity(`all`)).rejects.toThrow(message)
})

test.each([
  [`Ni3Al`, [`Al1Ni3`, `Al2Ni6`]],
  [`al2 ni6`, [`Al2Ni6`]], // lowercase is text, not a formula
  [`Al`, [`Al1Ni3`, `Al2Ni6`, `Al1Ni1`, `Al1Ni1O3`]], // one element is text too
  [`AlN`, []], // not Al1Ni1
  [`Al-Ni`, [`Al1Ni3`, `Al2Ni6`, `Al1Ni1`]],
  [`Ni-Al-O`, [`Al1Ni1O3`]],
  [`Ca(OH)2`, [`Ca2H4O4`]],
  [`Xx2`, []],
  [`Al(`, []],
  [`wbm-9`, [`Al1Ni3`, `Al2Ni6`, `Al1Ni1`, `Al1Ni1O3`, `Ca2H4O4`]],
])(`finds %s`, (query, expected) => {
  const formulas = [`Al1Ni3`, `Al2Ni6`, `Al1Ni1`, `Al1Ni1O3`, `Ca2H4O4`]
  const matches = material_filter(query)
  expect(formulas.filter((formula) => matches(`wbm-9-1`, formula))).toEqual(expected)
})
