import { comparison, row_model_key } from '#lib/model-comparison.svelte.ts'
import Page from '#routes/+page.svelte'
import { command_groups } from '#lib/commands.svelte.ts'
import { ACTIVE_MODELS } from '#lib/models.svelte.ts'
import { flushSync, tick, unmount } from 'svelte'
import { beforeEach, describe, expect, it, onTestFinished, vi } from 'vite-plus/test'
import {
  button_for,
  doc_query,
  header_name,
  heatmap_toggle,
  mock_element_size,
  mount,
  mount_with_url,
  navigate,
  open_column_menu,
  open_filter_menu,
  POPOVER_OPEN_ATTR,
  query_param,
  reset_comparison,
  sorted_header,
  selected_only_toggle,
} from '../index.ts'

const header_text = () =>
  [...document.querySelectorAll(`thead th`)]
    .map((header) => header.textContent)
    .join(` `)
    .replaceAll(/\s+/g, ` `)
const toggle_buttons = (label: string): HTMLButtonElement[] => {
  const toggle = [...document.querySelectorAll(`.button-group`)].find((element) =>
    element.textContent?.includes(label),
  )
  if (!toggle) throw new Error(`No button group contains ${label}`)
  return [...toggle.querySelectorAll<HTMLButtonElement>(`button`)]
}
// label of the active button in the toggle group containing `label`
const pressed_toggle = (label: string): string | undefined =>
  toggle_buttons(label)
    .find((button) => button.getAttribute(`aria-checked`) === `true`)
    ?.textContent?.trim()
const preset_button = (label: string): HTMLButtonElement =>
  button_for(label, `.button-group button`)
const table_header = (label: string): HTMLTableCellElement => {
  const header = [...document.querySelectorAll<HTMLTableCellElement>(`thead th`)].find(
    (candidate) => header_name(candidate) === label,
  )
  if (!header) throw new Error(`no table header labeled ${label}`)
  return header
}
const expect_sort = (label: string, direction: `ascending` | `descending`) => {
  const header = sorted_header()
  expect(header?.textContent).toContain(label)
  expect(header?.getAttribute(`aria-sort`)).toBe(direction)
}

const mount_page = () => mount(Page, { target: document.body })

describe(`Landing Page`, () => {
  let page_component: Record<string, unknown>
  beforeEach(() => {
    page_component = mount_page()
  })

  const select_preset = async (label: string) => {
    preset_button(label).click()
    await tick()
  }

  it(`collapses the leaderboard to its top 25 rows until expanded`, async () => {
    const section = doc_query(`#metrics-table section.full-bleed`)
    const expand = doc_query<HTMLButtonElement>(`button.expand-table`)
    const n_rows = () => section.querySelectorAll(`tbody > tr`).length
    // collapsed, only the first page renders (fast hydration) and its pager stays hidden
    expect(n_rows()).toBe(25)
    expect(getComputedStyle(doc_query(`.pagination`, section)).display).toBe(`none`)
    expect(section.classList.contains(`collapsed`)).toBe(true)
    expect([expand.textContent?.trim(), expand.getAttribute(`aria-expanded`)]).toEqual([
      `Show all models`,
      `false`,
    ])
    expand.click()
    await tick()
    expect(section.classList.contains(`collapsed`)).toBe(false)
    expect(n_rows()).toBeGreaterThan(25)
    expect(section.querySelector(`.pagination`)).toBeNull()
    expect([expand.textContent?.trim(), expand.getAttribute(`aria-expanded`)]).toEqual([
      `Show top 25`,
      `true`,
    ])
    const keys = [...section.querySelectorAll(`tbody > tr`)].map(
      (row) => `${row_model_key(row)}`,
    )
    // the ⌘K menu gets the page's preset, expand and export commands while it's mounted
    const commands = () => [...command_groups.values()].flat()
    const run_command = (name: string) =>
      commands()
        .find(({ label }) => label === name)
        ?.action(``)
    expect(commands().map(({ label }) => label)).toEqual(
      expect.arrayContaining([
        `Phonons columns`,
        `Show top 25 models`,
        `Export table as CSV`,
      ]),
    )
    run_command(`Phonons columns`)
    await tick()
    expect(pressed_toggle(`Discovery`)).toBe(`Phonons`)
    await unmount(page_component)
    expect(commands()).toEqual([]) // unmounting removes them
    // fresh and collapsed, the table expands for a pick ranked below the top 25 (e.g. a
    // plot click), not for one within them
    onTestFinished(reset_comparison)
    mount_page()
    const rows = () =>
      document.querySelectorAll(`#metrics-table section.full-bleed tbody > tr`)
    comparison.toggle(keys[0])
    await tick()
    expect(rows()).toHaveLength(25)
    comparison.toggle(keys[30])
    await vi.waitFor(() => expect(rows().length).toBeGreaterThan(25))
    expect(document.querySelectorAll(`#metrics-table tr.compared`)).toHaveLength(2)
    // seen picks don't re-expand it: the table still collapses with keys[30] selected
    // (reduced motion skips the height animation, whose promise happy-dom never settles)
    vi.spyOn(window, `matchMedia`).mockReturnValue({ matches: true } as MediaQueryList)
    run_command(`Show top 25 models`)
    await vi.waitFor(() => expect(rows()).toHaveLength(25))
    comparison.toggle(keys[1]) // a new pick within the top 25 re-runs the check
    await tick()
    expect([rows().length, comparison.keys.has(keys[30])]).toEqual([25, true])
  })

  it(`the table toggle survives failed animations and filters that leave few rows`, async () => {
    const n_rows = () =>
      document.querySelectorAll(`#metrics-table section.full-bleed tbody > tr`).length
    const toggle = () =>
      Promise.resolve(
        [...command_groups.values()]
          .flat()
          .find(({ id }) => id === `toggle-table`)
          ?.action(``),
      )
    const finished = vi.fn(() => Promise.resolve())
    const cancel = vi.fn()
    doc_query(`#metrics-table section.full-bleed`).animate = () =>
      ({ finished: finished(), cancel }) as unknown as Animation
    await toggle()
    const n_all = n_rows()
    expect(n_all).toBeGreaterThan(25)
    // the button hides when filters leave no more than 25 rows, but its command stays
    await navigate(`/?train=-MPtrj`, `popstate`)
    expect(n_rows()).toBeGreaterThan(0)
    expect(n_rows()).toBeLessThan(25)
    await toggle()
    await navigate(`/`, `popstate`)
    expect(n_rows()).toBe(25)
    await toggle()
    expect(n_rows()).toBe(n_all)
    // rows have no height here, so collapsing must not depend on the measured difference
    for (const expected of [25, n_all]) {
      await toggle()
      expect(n_rows()).toBe(expected)
    }
    finished.mockRejectedValueOnce(new Error(`canceled`))
    await expect(toggle()).rejects.toThrow(`canceled`)
    expect(n_rows()).toBe(25)
    await toggle()
    expect(n_rows()).toBe(n_all)
    expect(cancel).toHaveBeenCalledTimes(finished.mock.calls.length)
  })

  it(`keeps the table, plots, score weights and About visible with hover help beside RSS`, async () => {
    // URL params are the only restored state (a Kit snapshot would override them)
    expect(page_component).not.toHaveProperty(`snapshot`)
    const preset_labels = toggle_buttons(`Discovery`).map((button) =>
      button.textContent?.trim(),
    )
    expect(preset_labels).toStrictEqual([
      `Discovery`,
      `Geo Opt`,
      `Phonons`,
      `MD`,
      `Diatomics`,
    ])
    expect(document.body.textContent).toContain(`Discovery test set:`)
    for (const label of [`Column presets`, `Discovery test set`])
      expect(
        document.querySelector(`.button-group [aria-label="${label}"]`),
      ).not.toBeNull()
    expect([...document.querySelectorAll(`thead th`)].map(header_name)).toEqual([
      `#`,
      `Model`,
      `CPS`,
      `Acc`,
      `F1`,
      `DAF`,
      `Prec`,
      `MAE`,
      `R2`,
      `κSRME`,
      `RMSD AUC`,
      `CMDS`,
      `CDS`,
      `Params`,
      `Targets`,
      `Added`,
      `Links`,
      `rcut`,
      `Training Set`,
      `Org`,
    ])
    await vi.waitFor(() =>
      expect(document.querySelectorAll(`div.scatter`)).toHaveLength(2),
    )

    const plots = [...document.querySelectorAll(`.plot-section`)]
    expect(plots.map((section) => section.getAttribute(`aria-labelledby`))).toEqual([
      `cps-progress-over-time`,
      `cps-pareto-front`,
    ])
    expect(plots[1].textContent).toContain(`Pareto frontier`)
    // the "Show" picker lists the plotted models, so only timed ones here
    const plotted_keys = (section: Element) =>
      [...section.querySelectorAll(`input`)]
        .map(({ value }) => value)
        .filter((value) => value.includes(`"m3gnet"`))
        .flatMap((value) => JSON.parse(value) as { key: string }[])
        .map(({ key }) => key)
        .toSorted()
    const timed_models = ACTIVE_MODELS.filter(
      ({ metrics }) => metrics?.discovery?.cost?.run_time_sec,
    )
    expect(plotted_keys(plots[1])).toEqual(
      timed_models.map(({ model_key }) => model_key).toSorted(),
    )
    expect(plotted_keys(plots[0]).length).toBeGreaterThan(timed_models.length)
    expect(plots[1].nextElementSibling?.id).toBe(`about-benchmark`)
    expect(document.querySelector(`#github-activity`)).toBeNull()
    expect(document.querySelectorAll(`a[href="/benchmarks"]`)).toHaveLength(1)
    expect(document.querySelectorAll(`a[href="/contribute"]`)).toHaveLength(1)
    expect(document.querySelector(`.page-details`)).toBeNull()
    const guide = doc_query<HTMLButtonElement>(`.control-buttons button.table-guide`)
    expect(guide.previousElementSibling?.getAttribute(`href`)).toBe(`/rss.xml`)
    expect(guide.textContent).toBe(`How to read the table`)
    expect(guide.closest(`details`)).toBeNull()
    expect(guide.compareDocumentPosition(doc_query(`table`))).toBe(
      Node.DOCUMENT_POSITION_FOLLOWING,
    )
    expect(guide.hasAttribute(`aria-describedby`)).toBe(false)
    flushSync()
    guide.dispatchEvent(new PointerEvent(`pointerover`))
    await vi.waitFor(() => expect(guide.hasAttribute(`aria-describedby`)).toBe(true))
    const help = doc_query(`[id="${guide.getAttribute(`aria-describedby`)}"]`)
    expect(help.getAttribute(`role`)).toBe(`tooltip`)
    expect(help.hidden).toBe(false)
    expect(help.textContent).toContain(`missing-result explanations`)
    expect(help.textContent).toContain(`Training Set counts distinct materials`)
    guide.dispatchEvent(new PointerEvent(`pointerout`))
    await vi.waitFor(() => expect(help.hidden).toBe(true))
    guide.focus()
    await vi.waitFor(() => expect(help.hidden).toBe(false))
    guide.dispatchEvent(new KeyboardEvent(`keydown`, { key: `Escape`, bubbles: true }))
    await vi.waitFor(() => expect(help.hidden).toBe(true))
    guide.blur()
    guide.dispatchEvent(
      new PointerEvent(`pointerover`, { pointerType: `touch`, bubbles: true }),
    )
    guide.dispatchEvent(
      new PointerEvent(`pointerdown`, { pointerType: `touch`, bubbles: true }),
    )
    expect(help.hidden).toBe(true)
    guide.focus()
    await vi.waitFor(() => expect(help.hidden).toBe(false))
    guide.blur()
    await vi.waitFor(() => expect(help.hidden).toBe(true))
    expect(doc_query(`#score-weights`).closest(`details`)).toBeNull()
    expect(doc_query(`#score-weights`).getAttribute(`aria-label`)).toBe(
      `Adjust score weights`,
    )
    expect(document.querySelectorAll(`#score-weights input[type="number"]`)).toHaveLength(
      3,
    )
    const about = doc_query(`#about-benchmark`)
    expect(about.closest(`details`)).toBeNull()
    expect(doc_query(`h2`, about).textContent).toBe(`About Matbench Discovery`)
    expect(
      [...about.querySelectorAll<HTMLAnchorElement>(`p:first-of-type a`)].map((link) => [
        link.textContent,
        link.getAttribute(`href`),
      ]),
    ).toEqual([
      [`crystal discovery`, `/benchmarks/discovery`],
      [`geometry optimization`, `/benchmarks/geo-opt`],
      [`phonons`, `/benchmarks/phonons`],
      [`molecular dynamics`, `/benchmarks/md`],
      [`diatomics`, `/benchmarks/diatomics`],
    ])
    expect(about.querySelector(`a[href^="https://doi.org/"]`)).not.toBeNull()
    expect(document.querySelector(`.table-footer`)).toBeNull()
    for (const [href, label] of [
      [`/contribute`, `Submit a model`],
      [`/rss.xml`, `RSS`],
    ]) {
      const link = doc_query(`.control-buttons a[href="${href}"]`)
      expect(link.textContent?.trim()).toBe(label)
      expect(link.compareDocumentPosition(doc_query(`table`))).toBe(
        Node.DOCUMENT_POSITION_FOLLOWING,
      )
    }
    expect(
      doc_query(`.control-buttons button[aria-haspopup="menu"]`).textContent?.trim(),
    ).toBe(`Export`)
  })

  it.each([
    [`Geo Opt`, `Geometry Optimization`],
    [`MD`, `Molecular Dynamics`],
  ])(`expands %s in its tooltip`, async (label, expanded_label) => {
    const button = preset_button(label)
    flushSync()
    button.dispatchEvent(new PointerEvent(`pointerover`))
    let tooltip: HTMLElement | undefined
    await vi.waitFor(() => {
      const tooltip_id = button.getAttribute(`aria-describedby`)
      expect(tooltip_id).not.toBeNull()
      tooltip = doc_query(`[id="${tooltip_id}"]`)
      expect(tooltip.textContent).toContain(expanded_label)
    })
    // svelte-widgets 1.6 shows the tooltip as a top-layer popover (polyfilled in tests/index.ts)
    expect(tooltip?.hasAttribute(`popover`)).toBe(true)
    expect(tooltip?.hasAttribute(POPOVER_OPEN_ATTR)).toBe(true)
    expect(tooltip?.hidden).toBe(false)

    button.dispatchEvent(new PointerEvent(`pointerout`))
    await vi.waitFor(() => {
      expect(button.hasAttribute(`aria-describedby`)).toBe(false)
      expect(tooltip?.hasAttribute(POPOVER_OPEN_ATTR)).toBe(false)
      expect(tooltip?.hidden).toBe(true)
    })
  })

  it(`presets reveal task metrics beside the headline ones, their notes and controls`, async () => {
    const test_set_shown = () =>
      [...document.querySelectorAll(`.button-group`)].some((toggle) =>
        toggle.textContent?.includes(`Full Test Set`),
      )
    expect(header_text()).toMatch(/F1.*DAF.*Prec/)
    expect(header_text()).not.toContain(`Recall`)
    const [full_test_button] = toggle_buttons(`Full Test Set`)
    expect(pressed_toggle(`Full Test Set`)).toBe(`Unique Prototypes`)
    full_test_button.click()
    await tick()
    expect(pressed_toggle(`Full Test Set`)).toBe(`Full Test Set`)

    for (const [preset, signature_columns, hidden_columns] of [
      [`Phonons`, [`κSRE`, `κSRME`, `κSRD`, `κfailed`, `Im(ω)`, `W1(ω)`], []], // all six phonon metrics
      // the symmetry columns the task page shows, without its hidden Σ↑ / Σ↓ diagnostics
      [`Geo Opt`, [`Σ= 10-2`, `Preserved 10-5`, `Recovered 10-2`], [`Σ↑`, `Σ↓`]],
      [`MD`, [`vDOS`], []], // vDOS err (RDF is hidden from leaderboards as redundant)
      [`Diatomics`, [`Ejump`], []],
      [`Discovery`, [`DAF`], []],
    ] as const) {
      expect(header_text(), preset).not.toContain(signature_columns[0])
      await select_preset(preset)
      const headers = header_text()
      for (const column of [...signature_columns, `CPS`, `F1`, `RMSD`, `CMDS`, `CDS`])
        expect(headers, preset).toContain(column)
      for (const column of hidden_columns) expect(headers, preset).not.toContain(column)
      expect(test_set_shown(), preset).toBe(preset === `Discovery`)
      const note = document.querySelector(`.task-note`)
      if (preset === `MD`) {
        expect(note?.textContent).toContain(`MD is in beta.`)
        expect(note?.textContent).toContain(`preliminary and may change`)
        expect(note?.querySelector(`a`)?.getAttribute(`href`)).toBe(`/benchmarks/md`)
      } else expect(note, preset).toBeNull()
    }
  })

  it.each([`click`, `Enter`, ` `])(
    `auto-sorts presets until manual sorting with %j`,
    async (event_type) => {
      const cps_values = [...document.querySelectorAll(`td[data-col="CPS"]`)]
        .map((cell) => Number(cell.textContent?.trim()))
        .filter(Number.isFinite)
      expect(cps_values.length).toBeGreaterThan(1)
      expect(cps_values).toStrictEqual(
        cps_values.toSorted((value_1, value_2) => value_2 - value_1),
      )
      expect_sort(`CPS`, `descending`)

      doc_query(`section.full-bleed`).click()
      await tick()
      await select_preset(`MD`)
      expect(header_text()).toContain(`CMDS ↑`)

      const f1_header = table_header(`F1`)
      // Sortable headers retain their column-header semantics.
      f1_header.setAttribute(`role`, `columnheader`)
      if (event_type === `click`) f1_header.click()
      else
        f1_header.dispatchEvent(
          new KeyboardEvent(`keydown`, { key: event_type, bubbles: true }),
        )
      await tick()
      expect(header_text()).toMatch(/F1 [↑↓]/)

      await select_preset(`Geo Opt`)
      expect(header_text()).toMatch(/F1 [↑↓]/)
      expect(header_text()).not.toContain(`RMSD ↓`)

      preset_button(`Geo Opt`).focus()
      preset_button(`Geo Opt`).dispatchEvent(
        new KeyboardEvent(`keydown`, { key: `ArrowRight`, bubbles: true }),
      )
      await tick()
      expect(pressed_toggle(`Discovery`)).toBe(`Phonons`)
      expect(header_text()).toMatch(/F1 [↑↓]/)
    },
  )

  it(`filters models via the training-data dropdown`, async () => {
    comparison.set([])
    const selected_scatter_label = () =>
      [...document.querySelectorAll(`.property-picker`)]
        .find((picker) => picker.querySelector(`label`)?.textContent === `Marker size`)
        ?.querySelector(`.selected-label`)
        ?.textContent?.replaceAll(/\s+/g, ` `)
    // the ranking note counts every filtered model; the collapsed table renders 25
    const shown_models = () =>
      Number(doc_query(`.ranking-context strong`).textContent?.split(` `)[0])
    const model_count_on_load = shown_models()
    expect(model_count_on_load).toBeGreaterThan(25)
    expect(selected_scatter_label()).toContain(`Params`)
    expect(selected_scatter_label()).toContain(`${model_count_on_load} models`)

    // Excluding OMat24 removes many otherwise visible models.
    const training_menu = await open_filter_menu(`Training`)
    const omat_exclude_checkbox = training_menu.querySelector<HTMLInputElement>(
      `input[aria-label="exclude OMat24"]`,
    )
    if (!omat_exclude_checkbox) throw new Error(`OMat24 exclude checkbox not found`)
    omat_exclude_checkbox.click()
    await tick()

    const filtered_model_count = shown_models()
    expect(filtered_model_count).toBeLessThan(model_count_on_load)
    expect(selected_scatter_label()).toContain(`${filtered_model_count} models`)
    const model_count = doc_query(`.ranking-context strong`)
    expect(model_count.textContent).toMatch(
      new RegExp(`^${filtered_model_count} of \\d+ eligible models$`),
    )

    doc_query(`tbody tr`).dispatchEvent(new MouseEvent(`dblclick`, { bubbles: true }))
    await tick()
    const selected_only = selected_only_toggle()
    if (!selected_only) throw new Error(`No show-selected-only toggle`)
    selected_only.click()
    await tick()
    expect(document.querySelectorAll(`tbody tr`)).toHaveLength(1)
    expect(model_count.textContent).toMatch(/^1 of \d+ eligible models$/)
    // the count line accounts for filter-matching models the toggle hides
    const context = doc_query(`.ranking-context`)
    expect(context.textContent).toContain(`· ${filtered_model_count - 1} not selected`)
    // clearing the selection elsewhere (plot chip, Esc, ⌘K) shows every row again
    // instead of an empty table, while the still-set toggle stays visible to uncheck
    comparison.set([])
    await tick()
    expect(model_count.textContent).toMatch(
      new RegExp(`^${filtered_model_count} of \\d+ eligible models$`),
    )
    expect(context.textContent).not.toContain(`not selected`)
    expect(selected_only_toggle()?.checked).toBe(true)
  })
})

describe(`Landing Page URL state`, () => {
  const column_checkbox = async () =>
    doc_query<HTMLInputElement>(
      `.toggle-label input:not(:disabled)`,
      await open_column_menu(),
    )
  const toggle_column = async () => (await column_checkbox()).click()

  // regression: the CPS history plotted the preset-dependent table cohort, so models
  // without MD or diatomics results dropped out of the plot (51/49/50 markers)
  it(`plots the same CPS history cohort for every column preset`, async () => {
    mock_element_size(800, 500)
    const cps_markers = () =>
      document.querySelectorAll(`.plot-section path.marker`).length
    await mount_with_url(Page, `http://localhost/?preset=Discovery`)
    const n_markers = cps_markers()
    expect(n_markers).toBeGreaterThan(0)
    for (const preset of [`MD`, `Diatomics`]) {
      await navigate(`/?preset=${preset}`, `popstate`)
      expect(pressed_toggle(`Discovery`)).toBe(preset)
      expect(cps_markers()).toBe(n_markers)
    }
  })

  it(`preserves URL sort when restoring a column preset`, async () => {
    await mount_with_url(Page, `http://localhost/`)
    for (const [query, sorted_column, aria_sort] of [
      [`&sort=-F1`, `F1`, `descending`],
      [`&sort=combined_score`, `CMDS`, `ascending`],
      [`&sort=-CPS`, `CPS`, `descending`],
      // missing or invalid: the preset's own default
      [``, `CMDS`, `descending`],
      [`&sort=-CPS`, `CPS`, `descending`],
      [`&sort=bogus`, `CMDS`, `descending`],
    ] as const) {
      await navigate(`/?preset=MD${query}`)
      expect(header_text()).toContain(`vDOS`)
      expect_sort(sorted_column, aria_sort)
    }
  })

  it(`canonicalizes preset URLs and preserves sorting after customizing columns`, async () => {
    const start = `/?preset=MD&sort=-combined_score`
    await mount_with_url(Page, `http://localhost${start}`)
    expect(location.search).toBe(`?preset=MD`)
    for (const [preset, sorted_column, direction] of [
      [`Discovery`, `CPS`, `descending`],
      [`Geo Opt`, `RMSD AUC`, `descending`],
      [`Phonons`, `κSRME`, `ascending`],
      [`MD`, `CMDS`, `descending`],
      [`Diatomics`, `CDS`, `descending`],
    ] as const) {
      await navigate(start, `popstate`)
      expect_sort(`CMDS`, `descending`)

      preset_button(preset).click()
      await tick()
      expect_sort(sorted_column, direction)

      await toggle_column()
      await tick()
      const custom_query = location.search
      const custom_headers = [...document.querySelectorAll(`thead th`)].map(header_name)
      const cohort_size = document.querySelectorAll(`tbody tr`).length
      expect(query_param(`preset`)).toBe(preset === `Discovery` ? null : preset)
      expect(query_param(`columns`)).not.toBeNull()
      expect(query_param(`sort`)).toBeNull()

      doc_query<HTMLButtonElement>(
        `button[aria-label="Reset all columns to defaults"]`,
      ).click()
      await tick()
      expect(query_param(`preset`)).toBe(preset === `Discovery` ? null : preset)
      expect(query_param(`sort`)).toBeNull()

      await navigate(custom_query)
      expect(pressed_toggle(`Discovery`)).toBe(preset)
      expect_sort(sorted_column, direction)
      expect([...document.querySelectorAll(`thead th`)].map(header_name)).toEqual(
        custom_headers,
      )
      expect(document.querySelectorAll(`tbody tr`)).toHaveLength(cohort_size)
    }
  })

  it(`drops unknown URL sort columns instead of rendering them`, async () => {
    const unknown_metric = `<b>unknown metric</b>`
    await mount_with_url(
      Page,
      `http://localhost/?sort=${encodeURIComponent(unknown_metric)}&columns=Model,F1`,
    )
    const context = doc_query(`.ranking-context`)
    expect(context.textContent).not.toContain(`unknown metric`)
    expect(context.querySelector(`b`)).toBeNull()
    expect(query_param(`sort`)).toBeNull()
  })

  it(`restores columns, filters, heatmap, and scores on initial and later navigation`, async () => {
    await mount_with_url(Page, `http://localhost/?heatmap=0`)

    const first_row = doc_query(`tbody tr`)
    const cps_cell = doc_query(`td[data-col="CPS"]`, first_row)
    expect((await heatmap_toggle()).checked).toBe(false)
    expect(cps_cell.style.getPropertyValue(`--cell-bg`)).toBe(``)

    const toggle = await heatmap_toggle()
    toggle.click()
    await tick()
    expect(location.search).not.toContain(`heatmap=`)
    expect(cps_cell.style.getPropertyValue(`--cell-bg`)).not.toBe(``)

    const filtered_query = `?train=MPtrj&openness=D&targets=S&set=full_test_set&preset=MD&heatmap=0`
    // Revisit the same preset as well as a different one after customizing columns.
    for (const query of [filtered_query, filtered_query, ``]) {
      await toggle_column()
      await tick()
      await navigate(query, `popstate`)
      expect(location.search).toBe(query)
      expect((await column_checkbox()).checked).toBe(true)
      expect(header_text()).toContain(`Model`)
      if (query) expect(header_text()).toContain(`vDOS`)
      expect((await heatmap_toggle()).checked).toBe(!query)
      for (const [menu, box] of [
        [`Training data`, `require MPtrj`],
        [`Targets`, `require stress`],
        [`Openness`, `open training data`],
      ]) {
        const panel = await open_filter_menu(menu)
        expect(doc_query<HTMLInputElement>(`[aria-label="${box}"]`, panel).checked).toBe(
          Boolean(query),
        )
      }
      expect(pressed_toggle(`Discovery`)).toBe(query ? `MD` : `Discovery`)
      expect_sort(query ? `CMDS` : `CPS`, `descending`)
    }
  })
})
