import ScoreWeights from '#lib/ScoreWeights.svelte'
import {
  DEFAULT_CDS_CONFIG,
  DEFAULT_CMDS_CONFIG,
  DEFAULT_CPS_CONFIG,
  type CpsConfig,
} from '#lib/combined-scores.svelte.ts'
import { ALL_METRICS, MD_METRICS } from '#lib/labels.ts'
import { flushSync } from 'svelte'
import { describe, expect, it } from 'vite-plus/test'
import { doc_query, mount, settle_imports } from '../index.ts'

// text of the tooltip an open trigger points to via aria-describedby
const tooltip_text = (trigger: HTMLElement) =>
  doc_query(`[role="tooltip"]#${trigger.getAttribute(`aria-describedby`)}`).textContent

describe(`ScoreWeights`, () => {
  it.each([
    [DEFAULT_CPS_CONFIG, ALL_METRICS.CPS, [`50`, `40`, `10`]],
    [DEFAULT_CMDS_CONFIG, MD_METRICS.md_combined_score, [`30`, `20`, `20`, `30`]],
    [
      DEFAULT_CDS_CONFIG,
      ALL_METRICS.diatomics_combined_score,
      [`44.4`, `22.2`, `11.1`, `22.2`],
    ],
  ] as const)(
    `edits, normalizes and resets configuration %#`,
    async (default_config, title_label, percentages) => {
      const config = $state(structuredClone(default_config))
      mount(ScoreWeights, {
        target: document.body,
        props: { config, default_config, title_label },
      })
      const inputs = [
        ...document.querySelectorAll<HTMLInputElement>(`.score-weights input`),
      ]
      const reset_button = () =>
        document.querySelector<HTMLButtonElement>(
          `.score-weights button[aria-label^="Reset"]`,
        )
      expect(inputs.map(({ value }) => value)).toEqual(percentages)
      // group name uses the plain label (CMDS), not the raw key (combined_score)
      expect(doc_query(`.score-weights`).getAttribute(`aria-label`)).toBe(
        `${title_label.label} weights`,
      )
      expect(inputs.map((input) => input.getAttribute(`aria-label`))).toEqual(
        Object.values(default_config).map(
          ({ label }) => `${label.replaceAll(/<\/?su[bp]>/g, ``)} weight (%)`,
        ),
      )
      // the description tooltip lives on the info icon, not the heading text
      flushSync() // run the tooltip attachments
      const heading = doc_query(`.score-weights .heading strong`)
      expect(heading.hasAttribute(`title`)).toBe(false)
      const info = doc_query(`.score-weights .heading [aria-label^="About"]`)
      expect(info.getAttribute(`aria-label`)).toBe(`About ${title_label.label}`)
      expect(info.querySelector(`svg`)).not.toBeNull()
      // a real, focusable button (keyboard users reach the tooltip), not a role="button" span
      expect([
        info.tagName,
        info.getAttribute(`type`),
        info.getAttribute(`role`),
      ]).toEqual([`BUTTON`, `button`, null])
      // a tap opens the tooltip (touch_focus), and the click focuses the icon itself since
      // Safari doesn't focus buttons on tap. A mouse press opens nothing (hover does that).
      const press = async (pointer_type: string) => {
        const event_init = { pointerType: pointer_type, bubbles: true }
        info.dispatchEvent(new PointerEvent(`pointerdown`, event_init))
        info.click()
        await settle_imports() // tooltips load on first use
        const text = info.hasAttribute(`aria-describedby`) ? tooltip_text(info) : null
        info.blur()
        return text
      }
      await expect(press(`mouse`)).resolves.toBeNull()
      await expect(press(`touch`)).resolves.toBe(title_label.description)
      // each weight chip explains its metric on its own icon, not over the input
      const chips = [...document.querySelectorAll(`.score-weights .chip`)]
      expect(
        chips.every(
          (chip) => !chip.hasAttribute(`title`) && !chip.querySelector(`[title]`),
        ),
      ).toBe(true)
      expect(
        chips.map((chip) => {
          const icon = doc_query(`button[aria-label^="About"]`, chip)
          icon.focus()
          return tooltip_text(icon)
        }),
      ).toEqual(Object.values(default_config).map(({ description }) => description))
      // a label may only wrap its own control, so the info button sits beside it and each
      // label targets its input by id
      expect(
        chips.map((chip) => doc_query<HTMLLabelElement>(`label`, chip).control),
      ).toEqual(inputs)
      // the reset button only appears once weights differ from their defaults
      expect(reset_button()).toBeNull()

      const edit = (value: string) => {
        inputs[0].value = value
        inputs[0].dispatchEvent(new Event(`change`, { bubbles: true }))
        flushSync()
        return Object.values(config).map(({ weight }) => weight)
      }
      const original = Object.values(default_config).map(({ weight }) => weight)
      const edited = edit(`75`)
      expect(edited[0]).toBe(0.75)
      for (let idx = 1; idx < edited.length; idx++)
        expect(edited[idx]).toBeCloseTo((0.25 * original[idx]) / (1 - original[0]), 12)
      expect(edited.reduce((sum, weight) => sum + weight, 0)).toBeCloseTo(1, 12)
      expect(reset_button()?.getAttribute(`aria-label`)).toBe(
        `Reset ${title_label.label} weights`,
      )
      expect(reset_button()?.querySelector(`svg`)).not.toBeNull() // icon, no text
      expect(reset_button()?.textContent?.trim()).toBe(``)
      expect(edit(`100`)).toEqual([1, ...original.slice(1).map(() => 0)])
      // Leaving a single-component score redistributes the remainder equally.
      const spread = edit(`25`)
      expect(spread[0]).toBe(0.25)
      for (const weight of spread.slice(1))
        expect(weight).toBeCloseTo(0.75 / (spread.length - 1), 12)
      expect(edit(`0`)[0]).toBe(0)

      reset_button()?.click()
      flushSync()
      expect(Object.values(config).map(({ weight }) => weight)).toEqual(original)
      expect(inputs.map(({ value }) => value)).toEqual(percentages)
      expect(reset_button()).toBeNull()
    },
  )

  it.each([``, `-1`, `101`, `1e309`])(`restores invalid percentage %s`, (value) => {
    const config = $state<CpsConfig>(structuredClone(DEFAULT_CPS_CONFIG))
    mount(ScoreWeights, { target: document.body, props: { config } })
    const input = doc_query<HTMLInputElement>(`.score-weights input`)
    input.value = value
    input.dispatchEvent(new Event(`change`, { bubbles: true }))
    flushSync()
    expect(input.value).toBe(String(100 * DEFAULT_CPS_CONFIG.F1.weight))
    expect(config).toEqual(DEFAULT_CPS_CONFIG)
    // External URL restoration updates the same controls without local draft state.
    config.F1.weight = 0.7
    config.κ_SRME.weight = 0.2
    flushSync()
    expect(input.value).toBe(`70`)
  })
})
