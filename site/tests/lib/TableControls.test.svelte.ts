import TableControls from '#lib/table/TableControls.svelte'
import { fit_toolbar_links } from '#lib/table/fit-toolbar-links.ts'
import type { Column } from 'matterviz/table'
import {
  ACTIVE_MODELS,
  ALL_TRAINING_SETS,
  make_table_filters,
} from '#lib/models.svelte.ts'
import { comparison } from '#lib/model-comparison.svelte.ts'
import type { ModelData, Openness } from '#lib/types.ts'
import { type ComponentProps, tick } from 'svelte'
import { describe, expect, it, onTestFinished, vi } from 'vite-plus/test'
import {
  doc_query,
  filter_menu_trigger,
  filter_summary_badge,
  mount,
  open_column_menu,
  open_filter_menu,
} from '../index.ts'

const OPEN: Openness = { S: true, D: true, W: true }
const CLOSED_DATA: Openness = { S: true, D: false, W: true }

describe(`TableControls`, () => {
  it.each([755, 756, 1000])(
    `fits optional links to a %spx toolbar and updates after resize or label changes`,
    async (initial_width) => {
      document.body.innerHTML = `
        <div class="control-buttons" style="display: flex; column-gap: 12px">
          <div class="active-filters">Filters</div>
          <a>Submit a model</a>
          <a data-toolbar-optional>RSS</a>
          <button data-toolbar-optional>How to read the table</button>
          <div class="table-controls" style="font-size: 12px">Compare</div>
          <div style="display: contents"><button>Export</button></div>
        </div>`
      const toolbar = doc_query(`.control-buttons`)
      const controls = doc_query(`.table-controls`)
      const links = [...toolbar.querySelectorAll<HTMLElement>(`[data-toolbar-optional]`)]
      let width = initial_width
      let required_width = 756
      Object.defineProperty(toolbar, `clientWidth`, { get: () => width })
      vi.spyOn(toolbar, `getBoundingClientRect`).mockImplementation(() => {
        expect(toolbar.style.inlineSize).toBe(`max-content`)
        expect(controls.style.flexWrap).toBe(`nowrap`)
        expect(doc_query(`.active-filters`).style.display).toBe(`none`)
        return new DOMRect(0, 0, required_width, 20)
      })
      let resized = () => {}
      const resize = { observe: vi.fn(), unobserve: vi.fn(), disconnect: vi.fn() }
      vi.spyOn(globalThis, `ResizeObserver`).mockImplementation(
        class {
          observe = resize.observe
          unobserve = resize.unobserve
          disconnect = resize.disconnect
          constructor(callback: ResizeObserverCallback) {
            resized = () => callback([], resize)
          }
        },
      )
      const styled_elements = [toolbar, controls, doc_query(`.active-filters`)]
      const original_styles = styled_elements.map((element) => element.style.cssText)
      const cleanup = fit_toolbar_links(controls)
      expect(links.map((link) => link.hidden)).toEqual([width < 756, width < 756])
      expect(resize.observe).toHaveBeenCalledWith(toolbar)
      for (width of [755, 1000, 756]) {
        resized()
        expect(links.map((link) => link.hidden)).toEqual([width < 756, width < 756])
        expect(styled_elements.map((element) => element.style.cssText)).toEqual(
          original_styles,
        )
      }
      required_width = 806
      controls.textContent = `Compare (12)`
      await vi.waitFor(() => expect(links.every((link) => link.hidden)).toBe(true))
      required_width = 756
      controls.textContent = `Compare`
      await vi.waitFor(() => expect(links.some((link) => link.hidden)).toBe(false))
      cleanup?.()
      expect(resize.disconnect).toHaveBeenCalledTimes(1)
    },
  )

  const sample_columns: Column[] = [
    { id: `model`, label: `Model`, description: `Model name`, visible: true },
    { id: `f1`, label: `F1`, description: `F1 Score`, visible: true },
    { id: `daf`, label: `DAF`, description: `DAF Score`, visible: true },
    { id: `rmse`, label: `RMSE`, description: `RMSE`, visible: false },
  ]

  const mount_with_filters = async (
    overrides: Partial<ComponentProps<typeof TableControls>> = {},
  ) => {
    const { filters = make_table_filters() } = overrides
    const props = { models: ACTIVE_MODELS, columns: [], visible_rows: [] }
    mount(TableControls, {
      target: document.body,
      props: { ...props, ...overrides, filters },
    })
    await tick()
    return filters
  }

  it(`keeps desktop and mobile filter trees mounted and wires the sheet`, async () => {
    // both trees stay in the DOM (CSS toggles visibility) so SSR/client markup match
    const filters = await mount_with_filters()
    expect(document.querySelectorAll(`button.filter-menu-trigger`)).toHaveLength(3)
    doc_query<HTMLButtonElement>(`button.filter-sheet-trigger`).click()
    await tick()
    const dialog = doc_query<HTMLDialogElement>(`dialog[aria-label="Model filters"]`)
    expect(dialog.open).toBe(true)
    // each tree's forces/stress radios form one named group, distinct from the other
    // tree (desktop popovers render their panel only while open)
    await open_filter_menu(`Targets`)
    const radio_names = [
      ...document.querySelectorAll<HTMLInputElement>(`.fs-mode input[type="radio"]`),
    ].map((radio) => radio.name)
    expect(radio_names).toHaveLength(6)
    expect(radio_names.every(Boolean)).toBe(true)
    expect(new Set(radio_names).size).toBe(2)
    doc_query<HTMLInputElement>(
      `dialog[aria-label="Model filters"] input[aria-label="exclude OMat24"]`,
    ).click()
    await tick()
    expect(filters.training.OMat24).toBe(`exclude`)

    doc_query<HTMLButtonElement>(`button[aria-label="Close model filters"]`).click()
    await tick()
    expect(document.querySelector(`dialog[aria-label="Model filters"]`)).toBeNull()
  })

  it(`training-data dropdown lists all datasets with require/exclude checkboxes`, async () => {
    const filters = await mount_with_filters()

    const dropdown = await open_filter_menu(`Training data`)
    const boxes = dropdown.querySelectorAll<HTMLInputElement>(`input`)
    expect(boxes).toHaveLength(2 * ALL_TRAINING_SETS.length)
    const require_boxes = [...boxes].filter((box) =>
      box.getAttribute(`aria-label`)?.startsWith(`require `),
    )
    const dataset_for = (box: HTMLInputElement): string =>
      box.getAttribute(`aria-label`)?.slice(`require `.length) ?? ``
    const usage_counts = require_boxes.map((box) => {
      const dataset = dataset_for(box)
      return ACTIVE_MODELS.filter(
        (model) => filters.matches(model) && model.training_sets.includes(dataset),
      ).length
    })
    expect(usage_counts).toStrictEqual(
      usage_counts.toSorted((count_left, count_right) => count_right - count_left),
    )

    // check `require` for the first dataset: require-mode filter becomes active,
    // its checkbox checks, and the summary shows a count badge
    const [require_box, exclude_box] = boxes
    const first_dataset = dataset_for(require_box)
    require_box.click()
    await tick()
    expect(filters.training[first_dataset]).toBe(`require`)
    expect(require_box.checked).toBe(true)
    expect(filter_menu_trigger(`Training data`).textContent).toContain(
      `Training data (1)`,
    )

    // checking `exclude` on the same dataset flips the mode (mutually exclusive)
    exclude_box.click()
    await tick()
    expect(filters.training[first_dataset]).toBe(`exclude`)
    expect(require_box.checked).toBe(false)
    expect(exclude_box.checked).toBe(true)

    // clear-filters button resets everything
    doc_query<HTMLButtonElement>(`button.clear-filters`).click()
    await tick()
    expect(filters.n_active).toBe(0)
  })

  it(`counts the current cohort with other constraints and exposes removable filter chips`, async () => {
    onTestFinished(() => comparison.keys.clear())
    const models = [
      [`facet-a`, [`MPtrj`, `OMat24`], OPEN, `EFS_G`],
      [`facet-b`, [`MPtrj`], OPEN, `EF_D`],
      [`facet-c`, [`OMat24`], CLOSED_DATA, `EF_G`],
      [`facet-d`, [`MPtrj`, `OMat24`], OPEN, `E`],
    ].map(([model_key, training_sets, openness, targets]) => ({
      ...ACTIVE_MODELS[0],
      model_key,
      training_sets,
      openness,
      targets,
    })) as ModelData[]
    const filters = await mount_with_filters({ models })
    const panel_text = async (name: string) =>
      (await open_filter_menu(name)).textContent?.replaceAll(/\s+/g, ` `)
    const remove_filter = async (label: string) => {
      doc_query<HTMLButtonElement>(`button[aria-label="Remove ${label} filter"]`).click()
      await tick()
    }
    await expect(panel_text(`Training data`)).resolves.toContain(`MPtrj (2)`)
    await expect(panel_text(`Targets`)).resolves.toContain(`forces (F) (3)`)
    // aria-label needs a role on a plain div
    expect(doc_query(`.active-filters`).getAttribute(`role`)).toBe(`group`)
    await remove_filter(`require forces`)
    expect(filters.targets).toStrictEqual({})
    expect(document.querySelector(`.active-filters`)).toBeNull()
    await expect(panel_text(`Training data`)).resolves.toContain(`MPtrj (3)`)

    filters.set_target(`F`, `require`)
    filters.set_training(`MPtrj`, `require`)
    filters.set_training(`OMat24`, `exclude`)
    filters.set_openness(`D`, `require`)
    await tick()
    // OMat24 ignores its own exclusion but retains MPtrj, required forces and open data.
    await expect(panel_text(`Training data`)).resolves.toContain(`OMat24 (1)`)
    await expect(panel_text(`Training data`)).resolves.toContain(`MPtrj (1)`)
    await expect(panel_text(`Openness`)).resolves.toContain(
      `training data (D) (1 open, 0 closed)`,
    )
    filters.set_openness(`D`, `exclude`)
    await tick()
    // the D count ignores its own closed-data filter, S and W counts apply it
    await expect(panel_text(`Openness`)).resolves.toContain(
      `training data (D) (1 open, 0 closed)`,
    )
    await expect(panel_text(`Openness`)).resolves.toContain(
      `source code (S) (0 open, 0 closed)`,
    )
    // without dataset filters, F-capable a, b and c remain; c alone has closed data
    filters.set_training(`MPtrj`, `require`)
    filters.set_training(`OMat24`, `exclude`)
    await tick()
    await expect(panel_text(`Openness`)).resolves.toContain(
      `source code (S) (1 open, 0 closed)`,
    )
    await expect(panel_text(`Openness`)).resolves.toContain(
      `training data (D) (2 open, 1 closed)`,
    )
    filters.set_training(`MPtrj`, `require`)
    filters.set_training(`OMat24`, `exclude`)
    filters.set_openness(`D`, `require`)
    await tick()
    await expect(panel_text(`Targets`)).resolves.toContain(`stress (S) (0)`)
    await remove_filter(`exclude OMat24`)
    expect(filters.training).toStrictEqual({ MPtrj: `require` })
    await expect(panel_text(`Targets`)).resolves.toContain(`stress (S) (1)`)

    filters.fs_mode = `gradient`
    await tick()
    await expect(panel_text(`Training data`)).resolves.toContain(`MPtrj (1)`)
    // Mode counts ignore gradient itself, retaining the other constraints.
    await expect(panel_text(`Targets`)).resolves.toContain(`direct (1)`)
    await expect(panel_text(`Targets`)).resolves.toContain(`gradient (1)`)
    await remove_filter(`Forces/stress: gradient`)
    await remove_filter(`training data: open`)
    await remove_filter(`require MPtrj`)
    expect(filters.fs_mode).toBe(`any`)
    expect(filters.openness).toStrictEqual({})
    expect(filters.training).toStrictEqual({})

    comparison.keys.add(`facet-c`)
    filters.show_selected_only = true
    await tick()
    await expect(panel_text(`Training data`)).resolves.toContain(`MPtrj (0)`)
    await expect(panel_text(`Training data`)).resolves.toContain(`OMat24 (1)`)
    await remove_filter(`Selected models only`)
    expect(filters.show_selected_only).toBe(false)
    filters.set_target(`F`, `exclude`)
    filters.set_training(`MPtrj`, `require`)
    await tick()
    filters.set_training(`MPtrj`, `exclude`)
    await tick()
    await remove_filter(`exclude forces`)
    await remove_filter(`exclude MPtrj`)
    expect(filters.targets).toStrictEqual({})
    expect(filters.training).toStrictEqual({})
    expect(document.querySelector(`.active-filters`)).toBeNull()
    comparison.keys.clear()
  })

  it.each([
    // site-wide default requires forces; the discovery page passes no default targets
    { default_targets: undefined, hint: true, badges: [`Targets (all)`, `Targets`] },
    { default_targets: {}, hint: false, badges: [`Targets`, `Targets (F)`] },
  ] as const)(
    `Targets badge and hint follow default_targets=$default_targets`,
    async ({ default_targets, hint, badges }) => {
      const filters = await mount_with_filters({
        filters: make_table_filters(default_targets),
      })
      expect(filter_summary_badge(`Targets`)).toBe(`Targets`)
      const panel_text = (await open_filter_menu(`Targets`)).textContent
      expect(panel_text?.replaceAll(/\s+/g, ` `).includes(`required by default`)).toBe(
        hint,
      )
      filters.targets = {}
      await tick()
      expect(filter_summary_badge(`Targets`)).toBe(badges[0])
      filters.targets = { F: `require` }
      await tick()
      expect(filter_summary_badge(`Targets`)).toBe(badges[1])
    },
  )

  it.each([false, true])(
    `applies Compliant models from training filters (mobile=%s)`,
    async (mobile) => {
      const filters = await mount_with_filters()
      if (mobile) {
        doc_query<HTMLButtonElement>(`button.filter-sheet-trigger`).click()
        await tick()
      }
      const dropdown = mobile
        ? doc_query(`dialog[aria-label="Model filters"]`)
        : await open_filter_menu(`Training data`)
      const compliant_btn = [
        ...dropdown.querySelectorAll<HTMLButtonElement>(`button`),
      ].find((btn) => btn.textContent?.trim() === `Compliant models`)
      if (!compliant_btn) throw new Error(`Compliant preset button not found`)
      compliant_btn.click()
      await tick()

      expect(filters.openness).toStrictEqual({ S: `require`, D: `require`, W: `require` })
      // the preset selects fully open models trained only on MP-anchored data
      const targets = `EFS_G`
      const filter_model = (training_sets: string[], openness: Openness) => ({
        training_sets,
        openness,
        targets,
      })
      expect(filters.matches(filter_model([`MPtrj`, `MP 2022`], OPEN))).toBe(true)
      expect(filters.matches(filter_model([`MPtrj`, `OMat24`], OPEN))).toBe(false)
      expect(filters.matches(filter_model([`MPtrj`], { ...OPEN, W: false }))).toBe(false)
      // Derived filter entries must follow in-place updates and deletion immediately.
      filters.set_target(`F`, `exclude`)
      expect(filters.matches(filter_model([`MPtrj`], OPEN))).toBe(false)
      filters.set_target(`F`, `exclude`)
      expect(filters.matches(filter_model([`MPtrj`], OPEN))).toBe(true)
    },
  )

  it(`openness dropdown requires a part open or closed and clicking again clears it`, async () => {
    const filters = await mount_with_filters()
    const dropdown = await open_filter_menu(`Openness`)
    const box = (label: string) => {
      const input = dropdown.querySelector<HTMLInputElement>(
        `input[aria-label="${label}"]`,
      )
      if (!input) throw new Error(`${label} checkbox not found`)
      return input
    }
    expect(dropdown.querySelectorAll(`input`)).toHaveLength(6) // S/D/W x open/closed
    // row labels are bold, their (letter) (counts) suffix is not
    expect([...dropdown.querySelectorAll(`strong`)].map((el) => el.textContent)).toEqual([
      `source code`,
      `training data`,
      `weights`,
    ])
    const click = async (label: string) => {
      box(label).click()
      await tick()
    }

    await click(`closed weights`)
    expect(filters.openness).toStrictEqual({ W: `exclude` })
    expect(filter_menu_trigger(`Openness`).textContent).toContain(`Openness (1)`)
    expect(filters.matches({ training_sets: [], openness: OPEN, targets: `EF_G` })).toBe(
      false,
    )
    // switching modes moves the check, clicking the active mode clears it
    await click(`open weights`)
    expect(filters.openness).toStrictEqual({ W: `require` })
    expect(box(`closed weights`).checked).toBe(false)
    await click(`open weights`)
    expect(filters.openness).toStrictEqual({})
    expect(filter_menu_trigger(`Openness`).textContent?.trim()).toBe(`Openness`)
  })

  it(`renders HTML column labels and descriptions as markup`, async () => {
    // site labels/descriptions are authored HTML (e.g. labels.ts κ<sub>SRME</sub>)
    const columns: Column[] = [
      {
        id: `kappa`,
        label: `κ<sub>SRME</sub>`,
        description: `Censored κ<sub>SRME</sub>`,
        visible: true,
      },
    ]
    await mount_with_filters({ columns })
    const column_menu = await open_column_menu()
    const label = doc_query(`.toggle-label`, column_menu)
    expect(label.querySelector(`sub`)?.textContent).toBe(`SRME`)
    label.dispatchEvent(new PointerEvent(`pointerenter`, { bubbles: true }))
    label.dispatchEvent(new MouseEvent(`mouseenter`, { bubbles: true }))
    await tick()
    await vi.waitFor(() =>
      expect(document.body.innerHTML).toContain(`Censored κ<sub>SRME</sub>`),
    )
    expect(document.body.textContent).not.toContain(`<sub>`)
  })

  it(`opens, updates and closes the columns panel with its heatmap setting`, async () => {
    const filters = make_table_filters()
    const props = $state({
      columns: structuredClone(sample_columns),
      filters,
      models: ACTIVE_MODELS,
      visible_rows: [],
    })
    mount(TableControls, { target: document.body, props })
    await tick()

    const toggle_btn = doc_query(`.column-picker > button`)
    expect(toggle_btn.textContent?.trim()).toBe(`Columns`)
    expect(toggle_btn.getAttribute(`aria-expanded`)).toBe(`false`)
    expect(document.querySelector(`.column-menu`)).toBeNull()

    const column_menu = await open_column_menu()
    expect(toggle_btn.getAttribute(`aria-expanded`)).toBe(`true`)
    expect(column_menu.getAttribute(`role`)).toBe(`group`)
    const heatmap = doc_query<HTMLInputElement>(`[aria-label="Toggle heatmap colors"]`)
    expect(column_menu.contains(heatmap)).toBe(true)
    expect(heatmap.checked).toBe(true)
    heatmap.click()
    await tick()
    expect(filters.show_heatmap).toBe(false)
    expect(toggle_btn.getAttribute(`aria-expanded`)).toBe(`true`)
    heatmap.click()
    await tick()
    expect(filters.show_heatmap).toBe(true)

    const column_checkboxes =
      column_menu.querySelectorAll<HTMLInputElement>(`.toggle-label input`)
    const checkbox_labels = [...column_menu.querySelectorAll(`.toggle-label`)].map(
      (label) => label.textContent?.trim(),
    )
    expect(checkbox_labels).toStrictEqual(sample_columns.map((column) => column.label))

    const [first_checkbox] = column_checkboxes
    expect(first_checkbox.checked).toBe(true)
    first_checkbox.click()
    await tick()
    expect(first_checkbox.checked).toBe(false)
    expect(props.columns.map(({ visible }) => visible)).toEqual([
      false,
      true,
      true,
      false,
    ])
    first_checkbox.click()
    await tick()
    expect(first_checkbox.checked).toBe(true)
    expect(props.columns[0].visible).toBe(true)

    toggle_btn.click()
    await tick()
    expect(toggle_btn.getAttribute(`aria-expanded`)).toBe(`false`)
    expect(document.querySelector(`.column-menu`)).toBeNull()
  })
})
