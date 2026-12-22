import PtableInset from '#lib/PtableInset.svelte'
import type { ChemicalElement } from 'matterviz'
import type { ComponentProps } from 'svelte'
import { describe, expect, it } from 'vite-plus/test'
import { doc_query, mount } from '../index.ts'

const mock_Fe = { symbol: `Fe`, name: `Iron`, number: 26 } as ChemicalElement

describe(`PtableInset.svelte`, () => {
  it.each([
    [{ Fe: 150, O: 50 }, undefined, `Iron: 150 (75%)`],
    [{ Fe: 150, O: 50 }, false, `Iron: 150`],
    // elements missing from the counts show 0 rather than undefined
    [{ O: 50 }, true, `Iron: 0 (0%)`],
  ])(`renders %o with show_percent=%s`, (elem_counts, show_percent, expected) => {
    mount(PtableInset, {
      target: document.body,
      props: { element: mock_Fe, elem_counts, show_percent },
    })
    expect(doc_query(`strong`).textContent?.replaceAll(/\s+/g, ` `).trim()).toBe(expected)
  })

  it.each<{
    desc: string
    props: Partial<ComponentProps<typeof PtableInset>>
    read: (strong: HTMLElement) => unknown
    expected: unknown
  }>([
    {
      desc: `renders HTML in the unit prop`,
      props: { unit: `<sub>2</sub>`, show_percent: false },
      read: (strong) => strong.innerHTML.includes(`<sub>2</sub>`),
      expected: true,
    },
    {
      desc: `forwards class and style props`,
      props: { class: `custom-class`, style: `color: red;` },
      read: (strong) => [strong.className.includes(`custom-class`), strong.style.color],
      expected: [true, `red`],
    },
    {
      desc: `renders nothing when the element has no name`,
      props: { element: { ...mock_Fe, name: `` } },
      read: (strong) => strong.textContent?.trim(),
      expected: ``,
    },
  ])(`$desc`, ({ props, read, expected }) => {
    mount(PtableInset, {
      target: document.body,
      props: { element: mock_Fe, elem_counts: { Fe: 100 }, ...props },
    })
    expect(read(doc_query(`strong`))).toStrictEqual(expected)
  })
})
