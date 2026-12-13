import type { Author, OrgLogo } from '#lib/types.ts'
import { Meta, NeuralNetwork } from 'svelte-widgets/icons'
import OrgLogos from '#lib/model/OrgLogos.svelte'
import Logo from '#lib/Logo.svelte'
import { is_dark } from '#lib/labels.ts'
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

  const rgba = (...pixels: number[][]) => pixels.flat()
  it.each([
    [`black`, rgba([0, 0, 0, 255]), true],
    [`white`, rgba([255, 255, 255, 255]), false],
    [`transparent only`, rgba([0, 0, 0, 0]), false],
    [`ignores transparent pixels`, rgba([255, 255, 255, 255], [0, 0, 0, 100]), false],
    [`mean below 0.5`, rgba([0, 0, 0, 255], [0, 0, 0, 255], [255, 255, 255, 255]), true],
    [`mid grey just above 0.5`, rgba([130, 130, 130, 255]), false],
  ])(`is_dark: %s`, (_label, pixels, expected) => {
    expect(is_dark(pixels)).toBe(expected)
  })

  it(`classifies each logo src once and marks only dark ones`, async () => {
    const decode = vi.spyOn(HTMLImageElement.prototype, `decode`).mockResolvedValue()
    let drawn_src = ``
    vi.stubGlobal(
      `OffscreenCanvas`,
      class {
        getContext = () => ({
          drawImage: (img: HTMLImageElement) => (drawn_src = img.src),
          getImageData: () => ({
            data: drawn_src.includes(`black`)
              ? rgba([0, 0, 0, 255])
              : rgba([255, 255, 255, 255]),
          }),
        })
      },
    )
    const [black, white] = [`/logos/black.svg`, `/logos/white.svg`]
    for (const src of [black, black, white]) {
      mount(Logo, { target: document.body, props: { logo: { name: src, src } } })
    }
    flushSync()
    await vi.waitFor(() => expect(document.querySelectorAll(`img.dark`)).toHaveLength(2))
    expect(decode).toHaveBeenCalledTimes(2) // once per src, not per instance
    expect(
      document.querySelector(`img[src="${white}"]`)?.classList.contains(`dark`),
    ).toBe(false)
  })
})
