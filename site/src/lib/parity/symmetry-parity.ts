// Every model's space group for every WBM material, from one release asset (5.8 MB) or
// the small files cut from it. Kept apart from relaxations.ts, whose structure parsers the
// vote table has no use for.
import { get_reduced_formula, parse_formula } from 'matterviz/composition'
import { assert_array_length, load_json_asset } from '../asset-loader.ts'
import manifest from './symmetry-parity-manifest.json'

export const { covered } = manifest
// The order of every material's votes
export const model_keys = Object.keys(manifest.models)

// One entry per material: the most common group (the smallest number on a tie), its
// votes, whether another group ties it and the number of distinct groups. Zeros where
// some model has no result.
interface VoteCounts {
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

// The small file that has a material, as do up to 999 others with an ID this similar
export const votes_part = (id: string) => id.slice(0, -3)
// The hash keeps a page from reading another release's votes.
const votes_file = (part: string) => `${part}-${manifest.base.sha256.slice(0, 16)}.json`
export const symmetry_parity_url = (part: string) =>
  part === `all`
    ? `/symmetry-parity/assets/${manifest.base.asset}`
    : `/materials/geo-opt/${votes_file(part)}`

export const load_symmetry_parity = async (part: string): Promise<SymmetryParity> =>
  count_votes(await load_json_asset<SymmetryBase>(symmetry_parity_url(part)))

// The small files by name: `consensus` has the materials of the explorer's default view
export function split_votes(base: SymmetryBase): Map<string, SymmetryBase> {
  const { ids, agreed } = count_votes(base)
  const parts = Map.groupBy(ids.keys(), (row) => votes_part(ids[row]))
  const is_consensus = (row: number) => agreed(row, 0, false) && agreed(row, 1, false)
  parts.set(`consensus`, [...ids.keys()].filter(is_consensus))
  const cut = (rows: number[]): SymmetryBase => ({
    id_ranges: rows.map((row) => {
      const [, batch, num] = ids[row].split(`-`).map(Number)
      return [batch, num, num]
    }),
    formulas: rows.map((row) => base.formulas[row]),
    groups: rows.map((row) => base.groups[row]),
  })
  return new Map([...parts].map(([part, rows]) => [votes_file(part), cut(rows)]))
}

export function count_votes({ id_ranges, formulas, groups }: SymmetryBase) {
  const ids = id_ranges.flatMap(([batch, first, last]) =>
    Array.from({ length: last - first + 1 }, (_, idx) => `wbm-${batch}-${first + idx}`),
  )
  assert_array_length(`symmetry formulas`, formulas, ids.length)
  assert_array_length(`symmetry groups`, groups, ids.length)
  const group = (row: number, column: number) =>
    (groups[row].codePointAt(column) ?? 48) - 48
  // `precision` is 0 for 1e-2 and 1 for 1e-5 Å.
  const model_group = (row: number, precision: number, model_idx: number) =>
    group(row, 4 + precision * model_keys.length + model_idx)

  function count_at(precision: number): VoteCounts {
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
  const counts = [count_at(0), count_at(1)]
  const dft = (row: number, precision: number) => group(row, 2 + precision)
  const quorum = Math.ceil(0.9 * model_keys.length)
  return {
    ids,
    formulas,
    initial: (row: number, precision: number) => group(row, precision),
    dft,
    model_group,
    counts,
    // Whether at least 90% of models agree on DFT's group, or on another one
    agreed: (row: number, precision: number, on_dft: boolean) =>
      counts[precision].votes[row] >= quorum &&
      (counts[precision].top[row] === dft(row, precision)) === on_dft,
  }
}
export type SymmetryParity = ReturnType<typeof count_votes>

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
