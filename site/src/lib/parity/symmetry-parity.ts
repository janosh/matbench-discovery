// Every model's space group for every WBM material, from one release asset. Kept apart
// from relaxations.ts, whose structure parsers the vote table has no use for.
import { get_reduced_formula, parse_formula } from 'matterviz/composition'
import { assert_array_length, load_json_asset } from '../asset-loader.ts'
import manifest from './symmetry-parity-manifest.json'

export const { covered } = manifest
// The order of every material's votes
export const model_keys = Object.keys(manifest.models)

// One entry per material: the most common group (the smallest number on a tie), its
// votes, whether another group ties it and the number of distinct groups. Zeros where
// some model has no result.
export interface VoteCounts {
  top: Uint8Array
  votes: Uint8Array
  tied: Uint8Array
  n_groups: Uint8Array
}

export interface SymmetryBase {
  id_ranges: [batch: number, first: number, last: number][]
  formulas: string[]
  // Per material the starting and DFT groups, then every model's, at both tolerances,
  // each as the character that many places after `0`. `0` marks a missing result.
  groups: string[]
}

export async function load_symmetry_parity() {
  const { id_ranges, formulas, groups } = await load_json_asset<SymmetryBase>(
    `/symmetry-parity/assets/${manifest.base.asset}`,
    (base) => assert_array_length(`symmetry groups`, base.groups, base.formulas?.length),
  )
  const ids = id_ranges.flatMap(([batch, first, last]) =>
    Array.from({ length: last - first + 1 }, (_, idx) => `wbm-${batch}-${first + idx}`),
  )
  assert_array_length(`symmetry formulas`, formulas, ids.length)
  const group = (row: number, column: number) =>
    (groups[row].codePointAt(column) ?? 48) - 48
  // `precision` is 0 for 1e-2 and 1 for 1e-5 Å.
  const model_group = (row: number, precision: number, model_idx: number) =>
    group(row, 4 + precision * model_keys.length + model_idx)

  function count_votes(precision: number): VoteCounts {
    const [top, votes, tied, n_groups] = Array.from(
      { length: 4 },
      () => new Uint8Array(ids.length),
    )
    const counts = new Uint8Array(231)
    for (const row of ids.keys()) {
      if (groups[row].includes(`0`)) continue
      counts.fill(0)
      for (let idx = 0; idx < model_keys.length; idx++) {
        const number = model_group(row, precision, idx)
        const count = ++counts[number]
        if (count === 1) n_groups[row]++
        if (count > votes[row]) {
          votes[row] = count
          top[row] = number
          tied[row] = 0
        } else if (count === votes[row]) {
          top[row] = Math.min(top[row], number)
          tied[row] = 1
        }
      }
    }
    return { top, votes, tied, n_groups }
  }
  return {
    ids,
    formulas,
    initial: (row: number, precision: number) => group(row, precision),
    dft: (row: number, precision: number) => group(row, 2 + precision),
    model_group,
    counts: [count_votes(0), count_votes(1)],
  }
}
export type SymmetryParity = Awaited<ReturnType<typeof load_symmetry_parity>>

// Whether a material matches a query: a chemical system like Li-Fe-O, a compound in any
// element order and multiple (WBM writes Ni3Al as Al1Ni3 or Al2Ni6), or else part of an ID
// or formula. A compound isn't matched as text too: Ni3S is in Ni3Sm and CO2 in Co2.
export function material_filter(query: string): (id: string, formula: string) => boolean {
  const compact = query.replaceAll(/\s/gu, ``)
  if (/^[A-Z][a-z]?(?:-[A-Z][a-z]?)+$/u.test(compact)) {
    const system = new RegExp(`^${compact.split(`-`).toSorted().join(`\\d+`)}\\d+$`, `u`)
    return (_id, formula) => system.test(formula)
  }
  try {
    const amounts = Object.entries(get_reduced_formula(parse_formula(compact)))
    const sorted = amounts.toSorted(([left], [right]) => (left < right ? -1 : 1))
    if (sorted.length > 1) {
      // No WBM cell has more than 20 formula units.
      const multiples = new Set(
        Array.from({ length: 20 }, (_, idx) =>
          sorted.map(([elem, amount]) => `${elem}${amount * (idx + 1)}`).join(``),
        ),
      )
      return (_id, formula) => multiples.has(formula)
    }
  } catch {
    // An ID or a formula still being typed, which match as text.
  }
  const text = compact.toLowerCase()
  return (id, formula) => id.includes(text) || formula.toLowerCase().includes(text)
}
