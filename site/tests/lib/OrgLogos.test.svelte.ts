import type { Author, OrgLogo } from '#lib/types.ts'
import { Meta, NeuralNetwork } from 'svelte-widgets/icons'
import OrgLogos from '#lib/model/OrgLogos.svelte'
import Logo from '#lib/Logo.svelte'
import { light_logos } from '#lib/labels.ts'
import { readdirSync, readFileSync } from 'node:fs'
import { flushSync, type ComponentProps } from 'svelte'
import { describe, expect, it, vi } from 'vite-plus/test'
import { doc_query, mount } from '../index.ts'

describe(`OrgLogos.svelte`, () => {
  const mit_logo = {
    name: `Massachusetts Institute of Technology`,
    src: `/logos/massachusetts-institute-of-technology.svg`,
  } satisfies OrgLogo

  // mount, hover the preview, and return the resulting popover content element
  const open_popover = async (
    props: ComponentProps<typeof OrgLogos>,
  ): Promise<HTMLElement> => {
    const target = document.createElement(`div`)
    target.style.whiteSpace = `nowrap` // Match the leaderboard's table cells.
    document.body.append(target)
    mount(OrgLogos, { target, props })
    flushSync() // ensure the popover effect has run before hovering
    doc_query(`.org-preview`).dispatchEvent(new MouseEvent(`mouseenter`))
    return vi.waitFor(() => doc_query(`[role="dialog"]`))
  }

  const authors: [Author] = [{ name: `Ada Lovelace` }]

  it(`renders one preview logo per org (src + icon types)`, () => {
    const org_logos: OrgLogo[] = [mit_logo, { name: `FAIR at Meta`, icon: Meta }]
    mount(OrgLogos, { target: document.body, props: { org_logos, authors } })

    expect(document.querySelectorAll(`.org-preview .org-logo`)).toHaveLength(2)
    // src logo renders as <img>, icon logo as <span><svg>
    expect(doc_query<HTMLImageElement>(`img.org-logo`).src).toContain(mit_logo.src)
    expect(doc_query(`span.org-logo svg`).getAttribute(`aria-label`)).toBe(
      `FAIR at Meta logo`,
    )
    expect(document.querySelector(`.org-logo[title]`)).toBeNull()
  })

  it(`shows a generic authors icon when no affiliation has a logo`, async () => {
    const popover = await open_popover({ org_logos: [], authors })

    expect(doc_query(`.org-preview svg`).getAttribute(`aria-label`)).toBe(`Authors`)
    expect(document.querySelector(`.org-preview .org-logo`)).toBeNull()
    expect(popover.textContent).toContain(`Ada Lovelace`)
    expect(popover.textContent).toContain(`Affiliation n/a`)
  })

  it(`shows grouped authors with escaped affiliations on hover`, async () => {
    const popover = await open_popover({
      org_logos: [mit_logo, { name: `FAIR at Meta`, icon: Meta }],
      authors: [
        { name: `Ada Lovelace`, affiliation: `Massachusetts Institute of Technology` },
        { name: `Alan Turing`, affiliation: `Massachusetts Institute of Technology` },
        { name: `Grace Hopper`, affiliation: `University of Cambridge` },
        { name: `Yann LeCun`, affiliation: `FAIR at Meta` },
        { name: `Sam Houston`, affiliation: `Texas A&M University` },
      ],
    })
    const { innerHTML } = popover
    expect(getComputedStyle(popover).whiteSpace).toBe(`normal`)

    // full affiliation names (not just logos) are shown
    expect(innerHTML).toContain(`Massachusetts Institute of Technology`)
    expect(innerHTML).toContain(`University of Cambridge`)
    // authors are grouped under their shared affiliation
    expect(innerHTML).toContain(`Ada Lovelace, Alan Turing`)
    expect(innerHTML).toContain(`Grace Hopper`)
    expect(innerHTML).toContain(`Yann LeCun`)
    expect(innerHTML).toContain(`Texas A&amp;M University`)
    // src affiliations render <img>, icon affiliations render inline <svg>
    expect(innerHTML).toContain(`<img`)
    expect(innerHTML).toContain(`<svg`)
  })

  it(`keeps stroked preview icons and lists unknown affiliations without a logo`, async () => {
    const popover = await open_popover({
      org_logos: [{ name: `Neural Lab`, icon: NeuralNetwork }],
      authors: [
        { name: `Ada Lovelace`, affiliation: `Unlisted Lab` },
        { name: `Alan Turing` },
      ],
    })
    const svg = doc_query(`.org-preview svg`)
    expect(svg.getAttribute(`fill`)).toBe(`none`)
    expect(svg.getAttribute(`stroke`)).toBe(`currentColor`)
    // only author affiliations populate the popover, never the preview logos
    expect(popover.querySelector(`svg, img`)).toBeNull()
    expect(popover.textContent?.replaceAll(/\s+/g, ` `).trim()).toBe(
      `Unlisted Lab Ada Lovelace Affiliation n/a Alan Turing`,
    )
  })

  it(`inverts all but the listed light logos from the first render`, () => {
    const files = new Set(readdirSync(`static/logos`).map((file) => `/logos/${file}`))
    expect([...light_logos].filter((src) => !files.has(src))).toEqual([])
    for (const src of files)
      mount(Logo, { target: document.body, props: { logo: { name: src, src } } })
    const dark = [...document.querySelectorAll(`img.dark`)].map((img) =>
      img.getAttribute(`src`),
    )
    expect(dark).toEqual([...files].filter((src) => !light_logos.has(src)))
    const files_with = (matches: (svg: string) => boolean | undefined) =>
      [...files].filter((src) => matches(readFileSync(`static${src}`, `utf8`)))
    // drawn in currentColor or without any fill, i.e. black in an <img>
    const black = files_with(
      (svg) =>
        !/<image|(?:fill|stroke|stop-color)\s*[:=]\s*"?(?:#|white)|(?:fill|stroke)="[a-z]+\(/i.test(
          svg,
        ),
    )
    expect(black.length).toBeGreaterThan(5)
    expect(dark).toEqual(expect.arrayContaining(black))
    // no color has an RGB channel below half (logos of mixed colors need a look)
    const light = files_with((svg) =>
      svg
        .match(/#(?:[\da-f]{3}){1,2}\b|\bwhite\b/gi)
        ?.every((color) => /^(?:#[89a-f]{3}|#(?:[89a-f][\da-f]){3}|white)$/i.test(color)),
    )
    expect(light.length).toBeGreaterThan(2)
    expect([...light_logos]).toEqual(expect.arrayContaining(light))
  })
})
