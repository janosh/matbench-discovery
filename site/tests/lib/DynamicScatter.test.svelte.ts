import { goto } from '$app/navigation'
import { comparison, mark_compared_rows } from '#lib/model-comparison.svelte.ts'
import { ALL_METRICS, HYPERPARAMS, MD_METRICS, METADATA_COLS } from '#lib/labels.ts'
import DynamicScatter from '#lib/plot/DynamicScatter.svelte'
import { get_d3_interpolator } from 'matterviz/colors'
import { type ComponentProps, tick } from 'svelte'
import { afterEach, beforeEach, expect, it, vi } from 'vite-plus/test'
import {
  choose_scatter_property,
  doc_query,
  heading_texts,
  hold_intersections,
  mock_element_size,
  mount,
  mount_with_url,
  navigate,
  query_param,
  reset_comparison,
  settle_imports,
} from '../index.ts'

const viridis = get_d3_interpolator(`interpolateViridis`)
const make_models = (...values: number[]) =>
  values.map((value) => ({
    model_key: `model-${value}`,
    class: undefined as string | undefined,
    model_name: `Model ${value}`,
    dates: { benchmark_added: `2025-01-01` },
    model_params: value,
    n_training_materials: value,
    n_training_structures: value,
  }))
// matterviz markers snap only within 500 ms (wall clock) of mount and tween for 600 ms after,
// so on a loaded machine a post-mount change would read mid-animation. Assert final state.
const no_tween = { point_tween: { duration: 0 } }
const scatter_props = {
  y_key: METADATA_COLS.n_training_materials.key,
  color_key: METADATA_COLS.n_training_structures.key,
  show_model_labels: false,
  ...no_tween,
}
// ScatterPoint paints fill="var(--point-fill-color, <color>)"
const marker_color = (marker: Element) =>
  /^var\(--point-fill-color, (?<color>.+)\)$/.exec(marker.getAttribute(`fill`) ?? ``)
    ?.groups?.color
const markers = () => [...document.querySelectorAll<SVGPathElement>(`path.marker`)]
// plain (non-getter) props only: spreading would detach getter/setter bindings
const mount_scatter = async (props: Partial<ComponentProps<typeof DynamicScatter>>) => {
  mount(DynamicScatter, {
    target: document.body,
    props: { models: make_models(1, 100), ...scatter_props, ...props },
  })
  await settle_imports()
}

beforeEach(async () => {
  await reset_comparison()
  mock_element_size(800, 600)
})
afterEach(reset_comparison)

it(`mounts the plot only once it nears the viewport`, async () => {
  const reveal = hold_intersections()
  await mount_scatter({ x_key: HYPERPARAMS.model_params.key })
  // controls render at once; a same-height placeholder stands in for the plot
  expect(document.querySelector(`.property-picker`)).not.toBeNull()
  expect(markers()).toHaveLength(0)
  expect(doc_query(`.dynamic-scatter > div[style^="height: 600px"]`)).toBeInstanceOf(
    HTMLDivElement,
  )
  reveal()
  await vi.waitFor(() => expect(markers()).toHaveLength(2))
  expect(
    document.querySelector(`.dynamic-scatter > div[style^="height: 600px"]`),
  ).toBeNull()
})

it.each([
  [1, 99, HYPERPARAMS.model_params.key, []],
  [1, 100, HYPERPARAMS.model_params.key, [`X`, `Y`, `Color`, `Size`]],
  [0, 100, HYPERPARAMS.model_params.key, []],
  [1, 100, METADATA_COLS.benchmark_added.key, [`Y`, `Color`, `Size`]],
] as const)(
  `sets log toggles for range [%d, %d] with x=%s`,
  async (min_value, max_value, x_key, expected_labels) => {
    await mount_scatter({ models: make_models(min_value, max_value), x_key })

    const toggles = [
      ...document.querySelectorAll<HTMLInputElement>(`.log-controls input`),
    ]
    expect(
      toggles.map((toggle) => toggle.parentElement?.textContent?.trim()),
    ).toStrictEqual(expected_labels)
    expect(toggles.every((toggle) => toggle.checked && !toggle.disabled)).toBe(true)
    expect(document.querySelector(`.log-controls`) !== null).toBe(
      expected_labels.length > 0,
    )
    const plot_area = doc_query<SVGRectElement>(`.scatter clipPath rect`)
    const label_group = doc_query(`.scatter .y-label`).closest(`g`)
    const plot_center_y =
      Number(plot_area.getAttribute(`y`)) + Number(plot_area.getAttribute(`height`)) / 2
    const rotation = label_group?.getAttribute(`transform`)
    expect(rotation).toMatch(/^rotate\(-90, /)
    expect(Number(rotation?.split(`, `)[2]?.replace(`)`, ``))).toBe(plot_center_y)
  },
)

it(`re-evaluates manual log choices after an axis change`, async () => {
  const axis = $state({ key: HYPERPARAMS.model_params.key })
  mount(DynamicScatter, {
    target: document.body,
    props: {
      models: make_models(1, 100),
      ...scatter_props,
      get x_key() {
        return axis.key
      },
      set x_key(value) {
        axis.key = value
      },
    },
  })
  await settle_imports()

  const x_ticks = () =>
    [...document.querySelectorAll(`.x-axis .tick text`)].map((label) => label.textContent)
  const log_ticks = x_ticks()
  const x_toggle = document.querySelector<HTMLInputElement>(`.log-controls input`)
  expect(x_toggle?.checked).toBe(true)
  x_toggle?.click()
  await tick()
  expect(x_toggle?.checked).toBe(false)
  expect(x_ticks()).not.toEqual(log_ticks)
  expect(query_param(`x_scale`)).toBe(`linear`)
  const shared_url = location.href
  const linear_ticks = x_ticks()
  await navigate(`http://localhost/`, `popstate`)
  expect(x_toggle?.checked).toBe(true)
  await navigate(shared_url, `popstate`)
  expect(x_toggle?.checked).toBe(false)
  expect(x_ticks()).toEqual(linear_ticks)

  await choose_scatter_property(`X axis`, `Nmaterials`)
  expect(axis.key).toBe(METADATA_COLS.n_training_materials.key)
  expect(x_toggle?.checked).toBe(true)
  expect(x_ticks()).toEqual(log_ticks)
  expect(query_param(`x_scale`)).toBeNull()
  await choose_scatter_property(`X axis`, `Params`)
  expect(x_toggle?.checked).toBe(true)
  expect(query_param(`x_scale`)).toBeNull()
})

it.each([
  { counts: [0, 1, 10, 40], scale: `Arcsinh`, fraction: Math.asinh(4) / Math.asinh(160) },
  { counts: [1, 2, 10, 40], scale: `Logarithmic`, fraction: Math.log(2) / Math.log(40) },
  { counts: [0, 0, 0, 0], scale: `Arcsinh`, fraction: 0.5 },
])(
  `honors log preferences with $scale color scaling for $counts`,
  async ({ counts, scale, fraction }) => {
    await mount_scatter({
      models: counts.map((count, idx) => ({
        ...make_models(idx + 1)[0],
        n_training_structures: count,
      })),
      options: [
        { ...HYPERPARAMS.model_params },
        { ...METADATA_COLS.n_training_materials },
        { ...METADATA_COLS.n_training_structures, scale_type: `log` },
      ],
      x_key: HYPERPARAMS.model_params.key,
    })
    const toggle = doc_query<HTMLInputElement>(`[aria-label="${scale} scales"] input`)
    expect(toggle.parentElement?.textContent?.trim()).toBe(`Color`)
    expect(toggle.checked).toBe(true)
    const colors = () => markers().map(marker_color)
    expect(colors()).toHaveLength(counts.length)
    expect(colors()[1]).toBe(viridis(fraction))
    toggle.click()
    await tick()
    expect(toggle.checked).toBe(false)
    const [min, value, , max] = counts
    expect(colors()[1]).toBe(viridis(max === min ? 0.5 : (value - min) / (max - min)))
    expect(colors()).toHaveLength(counts.length)
  },
)

it.each([
  [`x`, `X axis`],
  [`y`, `Y axis`],
  [`color`, `Color`],
  [`size`, `Marker size`],
] as const)(
  `selects the %s property and updates its data binding and rendered plot`,
  async (dim, label) => {
    const models = [1, 4, 10, 20].map((value, idx) => ({
      ...make_models(value)[0],
      n_training_materials: [1, 2, 3, Number.NaN][idx],
    }))
    const selection = $state({ key: `model_params` })
    const prop_key = `${dim}_key` as const
    mount(DynamicScatter, {
      target: document.body,
      props: {
        models,
        show_model_labels: false,
        x_key: `model_params`,
        y_key: `model_params`,
        color_key: `n_training_structures`,
        size_key: `model_params`,
        ...no_tween,
        get [prop_key]() {
          return selection.key
        },
        set [prop_key](value: string) {
          selection.key = value
        },
      },
    })
    await settle_imports()
    expect(
      document.querySelectorAll(`.property-picker input[role="combobox"]`),
    ).toHaveLength(1)
    expect(document.querySelectorAll(`.interactive-axis-label button`)).toHaveLength(2)
    const rendered_values = () =>
      dim === `color` || dim === `size`
        ? markers().map((marker) =>
            dim === `color` ? marker_color(marker) : marker.getAttribute(`d`),
          )
        : [...document.querySelectorAll(`.${dim}-axis .tick text`)].map(
            (tick_label) => tick_label.textContent,
          )
    const previous_values = rendered_values()
    expect(previous_values.length).toBeGreaterThan(0)
    await choose_scatter_property(label, `Nmaterials`)
    expect(selection.key).toBe(`n_training_materials`)
    if (dim === `size`) {
      // the option's data-path line renders HTML labels instead of escaping their tags
      const path_line = doc_query(`.selected-label small`)
      expect(path_line.textContent).not.toContain(`<`)
      expect(path_line.querySelector(`sub`)?.textContent).toBe(`materials`)
      expect(path_line.textContent).toMatch(/· 3\s+models/)
    }
    expect(rendered_values()).not.toEqual(previous_values)
    expect(query_param(dim)).toBe(`n_training_materials`)
    const shared_url = location.href
    const selected_values = rendered_values()
    await navigate(`http://localhost/`, `popstate`)
    expect(selection.key).toBe(`model_params`)
    expect(rendered_values()).toEqual(previous_values)
    await navigate(shared_url, `popstate`)
    expect(selection.key).toBe(`n_training_materials`)
    expect(rendered_values()).toEqual(selected_values)
  },
)

it(`keeps duplicate labels distinct and shows or hides models from a picker`, async () => {
  const models = make_models(10, 20, 30).map((model) => ({
    ...model,
    model_name: `Duplicate label`,
  }))
  // a hidden model with no point on these axes must stay hidden when others toggle
  await navigate(`http://localhost/?hidden=off-axis-model`)
  await mount_scatter({ models, x_key: METADATA_COLS.benchmark_added.key })
  const picker = doc_query(`.models-picker div.multiselect`)
  const plotted = () => document.querySelectorAll(`g[data-series-id]`).length
  const option = (label: string) =>
    [
      ...picker.querySelectorAll<HTMLLIElement>(`li[role="option"]:not(.select-all)`),
    ].find((li) => li.textContent?.trim() === label)
  const labels = models.map(({ model_name, model_key }) => `${model_name} (${model_key})`)
  // no legend: a list of every model, all shown to start, summarized as a count
  expect(document.querySelector(`.legend`)).toBeNull()
  expect(labels.every(option)).toBe(true)
  expect(doc_query(`li.summary`, picker).textContent).toBe(`3 of 3 models`)
  expect(plotted()).toBe(3)
  const shaded = () =>
    labels.map((label) => option(label)?.classList.contains(`selected`))
  expect(shaded()).toEqual([true, true, true])

  option(labels[0])?.click()
  await tick()
  expect(shaded()).toEqual([false, true, true]) // the only mark, no checkboxes
  expect(picker.querySelector(`input[type="checkbox"]`)).toBeNull()
  expect([plotted(), doc_query(`li.summary`, picker).textContent]).toEqual([
    2,
    `2 of 3 models`,
  ])
  expect(query_param(`hidden`)).toBe(`off-axis-model,${models[0].model_key}`) // shareable
  doc_query(`button.remove-all`, picker).click()
  await tick()
  expect(plotted()).toBe(0)
  const empty_note = doc_query(`.dynamic-scatter > p`)
  expect(empty_note.textContent).toContain(`No models shown.`)
  doc_query(`button`, empty_note).click()
  await tick()
  expect([plotted(), query_param(`hidden`)]).toEqual([3, null])

  // highlighted models get a clear chip, and Esc clears them unless typing in a field
  comparison.toggle(models[1].model_key)
  await tick()
  expect(doc_query(`button.clear-highlight`).textContent?.trim()).toBe(`1 highlighted`)
  const escape = () => new KeyboardEvent(`keydown`, { key: `Escape`, bubbles: true })
  // Esc in the (closed) picker field, or aimed outside the plot (nav menu, table), keeps it
  expect(picker.classList.contains(`open`)).toBe(false)
  doc_query(`input[role="combobox"]`, picker).dispatchEvent(escape())
  const outside = document.createElement(`button`)
  document.body.append(outside)
  outside.dispatchEvent(escape())
  outside.remove()
  // Esc at <body> keeps it after a click elsewhere (e.g. selecting table cells), but
  // clears it right after a click on the plot (e.g. on a marker)
  const press_at = (target: Element) => {
    target.dispatchEvent(new PointerEvent(`pointerdown`, { bubbles: true }))
    document.body.dispatchEvent(escape())
  }
  press_at(document.body)
  expect(comparison.keys.size).toBe(1)
  press_at(doc_query(`.scatter`))
  await tick()
  expect(comparison.keys.size).toBe(0)
  expect(document.querySelector(`button.clear-highlight`)).toBeNull()
})

it(`isolates comparison selections and linear scales from the surrounding page URL`, async () => {
  const page_params = {
    x: `n_training_materials`,
    y: `n_training_structures`,
    color: `model_params`,
    size: `n_training_materials`,
  }
  const comparison_params = {
    compare_plot_x: `n_training_structures`,
    compare_plot_y: `model_params`,
    compare_plot_color: `n_training_materials`,
    compare_plot_size: `n_training_structures`,
    ...Object.fromEntries(
      [`x`, `y`, `color`, `size`].map((dim) => [`compare_plot_${dim}_scale`, `linear`]),
    ),
  }
  await mount_with_url(
    DynamicScatter,
    `http://localhost/?${new URLSearchParams({ ...page_params, ...comparison_params })}`,
    {
      props: {
        models: make_models(1, 100),
        x_key: `model_params`,
        ...scatter_props,
        url_prefix: `compare_plot`,
      },
    },
  )
  expect(doc_query(`.x-label`).textContent).toContain(`Nstructures`)
  expect(doc_query(`.y-label`).textContent).toContain(`Params`)
  expect(doc_query(`.colorbar .property-select`).textContent).toContain(`Nmaterials`)
  expect(doc_query(`.property-picker .selected-label`).textContent).toContain(
    `Nstructures`,
  )
  const toggles = [...document.querySelectorAll<HTMLInputElement>(`.log-controls input`)]
  expect(toggles).toHaveLength(4)
  expect(toggles.every(({ checked }) => !checked)).toBe(true)
  for (const [key, value] of Object.entries(comparison_params))
    expect(query_param(key)).toBe(value)

  await choose_scatter_property(`X axis`, `Nmaterials`)
  expect(query_param(`compare_plot_x`)).toBe(`n_training_materials`)
  expect(query_param(`compare_plot_x_scale`)).toBeNull()
  for (const [key, value] of Object.entries(page_params))
    expect(query_param(key)).toBe(value)
})

it(`rejects categorical axes and sizes while allowing categorical colors`, async () => {
  await mount_with_url(
    DynamicScatter,
    `http://localhost/?x=category&y=missing&size=category&color=category&x_scale=invalid`,
    {
      props: {
        models: make_models(1, 100).map((model) => ({ ...model, category: `public` })),
        x_key: `model_params`,
        y_key: `n_training_materials`,
        color_key: `category`,
        options: [
          HYPERPARAMS.model_params,
          METADATA_COLS.n_training_materials,
          { key: `category`, label: `Category`, categories: { public: `red` } },
        ],
      },
    },
  )
  expect(doc_query(`.x-label`).textContent).toContain(`Params`)
  expect(doc_query(`.y-label`).textContent).toContain(`Nmaterials`)
  expect(doc_query(`.colorbar .property-select`).textContent).toContain(`Category`)
  expect(doc_query(`.property-picker .selected-label`).textContent).toContain(`Params`)
  expect(location.search).toBe(``)
})

it(`uses the active task's defaults when a comparison plot survives navigation`, async () => {
  const defaults = $state({ x: `model_params`, y: `n_training_materials` })
  await mount_with_url(
    DynamicScatter,
    `http://localhost/benchmarks/md?compare_plot_x=n_training_structures`,
    {
      props: {
        models: make_models(1, 100),
        x_key: `n_training_structures`,
        ...scatter_props,
        url_prefix: `compare_plot`,
        get url_defaults() {
          return defaults
        },
      },
    },
  )
  expect(query_param(`compare_plot_x`)).toBe(`n_training_structures`)
  await choose_scatter_property(`Y axis`, `Params`)
  expect(query_param(`compare_plot_y`)).toBe(`model_params`)
  defaults.y = `n_training_structures`
  await navigate(`http://localhost/benchmarks/diatomics`, `popstate`)
  expect(doc_query(`.x-label`).textContent).toContain(`Params`)
  expect(doc_query(`.y-label`).textContent).toContain(`Nstructures`)
  expect(query_param(`compare_plot_y`)).toBeNull()
  await navigate(
    `http://localhost/benchmarks/diatomics?compare_plot_y=model_params`,
    `popstate`,
  )
  expect(doc_query(`.y-label`).textContent).toContain(`Params`)
  expect(query_param(`compare_plot_y`)).toBe(`model_params`)
})

it(`renders category colors and dataset links without model metadata`, async () => {
  const datasets = [
    { slug: `public-set`, name: `Public set`, count: 100, access: `public` },
    { slug: `partial-set`, name: `Partial set`, count: 200, access: `partial` },
    { slug: `unknown-access`, name: `Unknown access`, count: 300, access: `unknown` },
    { slug: `missing-count`, name: `Missing count`, count: null, access: `public` },
  ]
  const categories = { public: `#25836d`, partial: `#b16c00` }
  const props = {
    models: datasets,
    model_selection: false,
    get_identity: ({ slug, name }: (typeof datasets)[number]) => ({
      key: slug,
      name,
      href: `/data/${slug}`,
    }),
    options: [
      { key: `count`, label: `Count`, description: `Structure count` },
      { key: `unreported`, label: `Unreported`, description: `No values available` },
      { key: `access`, label: `Access`, description: `Corpus availability`, categories },
    ],
    x_key: `count`,
    y_key: `count`,
    color_key: `access`,
    size_key: `count`,
    hovered: true,
    ...no_tween,
  }
  mount<typeof props, Record<string, unknown>>(DynamicScatter, {
    target: document.body,
    props,
  })
  await settle_imports()
  const category_markers = markers()
  expect(category_markers).toHaveLength(3) // all but the one without a count
  expect(doc_query(`.property-picker .selected-label small`).textContent).toMatch(
    /3\s+models/,
  )
  const category_fills = category_markers.map(marker_color)
  expect(doc_query(`.colorbar .property-select`).textContent).toContain(`Access`)
  expect(doc_query(`.colorbar-wrapper`).getAttribute(`role`)).toBe(`group`)
  expect(document.querySelector(`.colorbar .bar`)).toBeNull()
  expect(category_fills).toEqual([...Object.values(categories), `gray`])
  category_markers[1].dispatchEvent(new MouseEvent(`click`, { bubbles: true }))
  expect(goto).toHaveBeenCalledWith(`/data/partial-set`)
  await choose_scatter_property(`Color`, `Count`)
  expect(document.querySelector(`.category-legend`)).toBeNull()
  expect(document.querySelector(`.colorbar .bar`)).not.toBeNull()
  expect(markers()).toHaveLength(3)
  expect(markers().map(marker_color)).not.toEqual(category_fills)
  doc_query<SVGPathElement>(`path.marker`).dispatchEvent(
    new MouseEvent(`click`, { bubbles: true }),
  )
  await tick()
  await choose_scatter_property(`Color`, `Access`)
  expect(markers().map(marker_color)).toEqual(category_fills)
  await choose_scatter_property(`Color`, `Unreported`)
  expect(markers().map(marker_color)).toEqual([`gray`, `gray`, `gray`])
  expect(document.querySelector(`.colorbar .bar`)).toBeNull()
  expect(doc_query(`.colorbar .property-select`).textContent).toContain(`Unreported`)
  await choose_scatter_property(`Color`, `Access`)
  expect(markers().map(marker_color)).toEqual(category_fills)
  // the tooltip explains why a point is gray
  markers()[2].dispatchEvent(new MouseEvent(`click`, { bubbles: true }))
  await tick()
  expect(doc_query(`.plot-tooltip`).textContent).toMatch(/Access:\s+n\/a/)
})

it(`shares model picks across plots and table rows while preserving point callbacks`, async () => {
  const models = make_models(1, 100)
  const onclick = vi.fn<() => void>()
  for (const url_prefix of [``, `second`])
    await mount_scatter({
      models,
      x_key: HYPERPARAMS.model_params.key,
      url_prefix,
      point_events: { onclick },
      show_model_labels: true,
      bleed: false,
    })
  doc_query(`path.marker`).dispatchEvent(new MouseEvent(`click`, { bubbles: true }))
  await tick()
  expect(onclick).toHaveBeenCalledTimes(1)
  expect([...comparison.keys]).toEqual([models[0].model_key])
  expect(mark_compared_rows(models, false).map((row) => row.class)).toEqual([
    `highlight compared`,
    undefined,
  ])
  expect(goto).not.toHaveBeenCalled()

  const plot_markers = markers()
  const style_of = (marker: SVGPathElement) => ({
    fill_opacity: marker.getAttribute(`fill-opacity`),
    stroke: marker.getAttribute(`stroke`),
  })
  // the dimmed model paints first (default stroke), the ringed highlighted one on top
  expect(plot_markers.map(style_of)).toEqual([
    { fill_opacity: `0.3`, stroke: `#000` },
    { fill_opacity: `1`, stroke: `currentColor` },
    { fill_opacity: `0.3`, stroke: `#000` },
    { fill_opacity: `1`, stroke: `currentColor` },
  ])
  const labels = [...document.querySelectorAll(`.scatter text`)]
    .map((text) => text.textContent?.trim())
    .filter((text) => text?.startsWith(`Model `))
  expect(labels).toEqual([models[0].model_name, models[0].model_name])
  // no full-bleed wrapper inside dialogs
  expect(document.querySelector(`.bleed-1400`)).toBeNull()
  // Deselect in the second plot; both plots and table rows return to normal.
  plot_markers.at(-1)?.dispatchEvent(new MouseEvent(`click`, { bubbles: true }))
  await tick()
  expect(comparison.keys.size).toBe(0)
  expect(mark_compared_rows(models, false).every((row) => !row.class)).toBe(true)
  const opacities = () => markers().map((marker) => marker.getAttribute(`fill-opacity`))
  expect(opacities()).toEqual([`1`, `1`, `1`, `1`])
  comparison.toggle(`absent-model`)
  await tick()
  expect(opacities()).toEqual([`1`, `1`, `1`, `1`])
})

it(`point tooltips on a wall-time axis name the GPU`, async () => {
  const cost = { hardware: `H200`, source: `salvaged`, run_time_sec: 1 }
  const models = make_models(1, 100).map((model) => ({
    ...model,
    metrics: { md: { cost } },
  }))
  const x_key = MD_METRICS.md_run_time_sec.key
  await mount_scatter({ models, x_key, hovered: true })
  doc_query(`path.marker`).dispatchEvent(new MouseEvent(`click`, { bubbles: true }))
  await tick()
  expect(doc_query(`.plot-tooltip`).textContent).toContain(
    `Timed on H200 (earlier cluster run)`,
  )
})

it.each([
  [`Added: Mar 25 Params: 100`, METADATA_COLS.benchmark_added, HYPERPARAMS.model_params],
  [`Params: 100 Added: Mar 25`, HYPERPARAMS.model_params, METADATA_COLS.benchmark_added],
  [`Params: 100`, HYPERPARAMS.model_params, HYPERPARAMS.model_params],
  [``, METADATA_COLS.n_training_materials, METADATA_COLS.n_training_structures], // the axes
])(
  `tooltip lists color and size once after the axes: "%s"`,
  async (listed, color, size) => {
    const models = make_models(1, 100).map((model, idx) => ({
      ...model,
      dates: { benchmark_added: `202${4 + idx}-03-15` },
    }))
    await mount_scatter({
      models,
      x_key: METADATA_COLS.n_training_structures.key,
      color_key: color.key,
      size_key: size.key,
      hovered: true,
    })
    doc_query(`path.marker`).dispatchEvent(new MouseEvent(`click`, { bubbles: true }))
    await tick()
    expect(heading_texts(`.plot-tooltip`)).toEqual([
      `Model 100 Nstructures: 100 Nmaterials: 100 ${listed && `${listed} `}Click to select or deselect this model.`,
    ])
    // dates keep their format in the size legend, where 1.71T ms would say nothing
    if (size === METADATA_COLS.benchmark_added)
      expect(doc_query(`.size-legend`).textContent).toMatch(
        /^\s*Jul 24\s*Oct 24\s*Feb 25\s*$/u,
      )
  },
)

it(`highlights CPS records over time unless models are selected`, async () => {
  const models = (
    [
      [`2024-01-01`, 0.5],
      [`2024-06-01`, 0.4],
      [`2025-01-01`, 0.5], // staircase corner, not a record
      [`2025-01-01`, 0.7],
    ] as const
  ).map(([benchmark_added, CPS], idx) => ({
    ...make_models(idx + 1)[0],
    dates: { benchmark_added },
    CPS,
  }))
  await mount_scatter({
    models,
    x_key: METADATA_COLS.benchmark_added.key,
    y_key: ALL_METRICS.CPS.key,
    show_pareto_frontier: true,
    show_model_labels: true,
  })
  // CPS is bounded by an ideal 1, so the y axis ends there though the best model has 0.7
  expect([...document.querySelectorAll(`g.y-axis > g.tick`)].at(-1)?.textContent).toBe(
    `1`,
  )
  const highlighted = () =>
    markers().filter((point) => point.getAttribute(`fill-opacity`) === `1`)
  const labels = () => document.querySelector(`.scatter`)?.textContent
  for (const { model_name } of models) expect(labels()).toContain(model_name)
  // dimmed models' labels fade, but less than their 0.3-opacity markers
  const label_opacity = (name: string) =>
    [...document.querySelectorAll(`text.label-text`)]
      .filter((text) => text.textContent === name)
      .map((text) => getComputedStyle(text).opacity)
  // models[3] sets a record, its label's opacity stays unset
  expect([1, 3].map((idx) => label_opacity(models[idx].model_name))).toEqual([
    [`0.6`],
    [``],
  ])
  expect(highlighted()).toHaveLength(2)
  expect(markers()[0].getAttribute(`stroke-opacity`)).toBe(`0.3`)
  // a click restyles and reorders points but must move neither markers (axis padding reads
  // marker stroke widths) nor labels, keyed by model as clicked ones paint last
  const layout = () =>
    new Map(
      [...document.querySelectorAll<SVGGElement>(`g[data-series-id]`)].map((group) => {
        const marker = group.querySelector(`g:has(> path.marker)`)
        const label = group.querySelector(`text.label-text`)
        const attrs = [marker?.getAttribute(`transform`), label?.getAttribute(`x`)]
        return [
          group.dataset.seriesId,
          [...attrs, label?.getAttribute(`y`)].join(`,`),
        ] as const
      }),
    )
  const layout_before = layout()
  comparison.toggle(models[1].model_key)
  await tick()
  expect(highlighted()).toHaveLength(1)
  expect(labels()).toContain(models[0].model_name)
  expect(highlighted()[0].getAttribute(`stroke`)).toBe(`currentColor`)
  expect(getComputedStyle(highlighted()[0]).strokeWidth).toBe(`1.5`)
  expect(layout()).toEqual(layout_before)
  comparison.toggle(models[1].model_key)
  await tick()
  expect([highlighted().length, layout()]).toEqual([2, layout_before])
  // steps 0.5 -> 0.7 (the 0.4 dip sets no record), then runs on past the last record
  const path_d =
    doc_query(`.scatter path[stroke-dasharray="5 3"]`).getAttribute(`d`) ?? ``
  const coords = [...path_d.matchAll(/(?<x>-?[\d.]+),(?<y>-?[\d.]+)/g)].map(
    ({ groups }) => [Number(groups?.x), Number(groups?.y)],
  )
  const y_pxs = coords.map(([, y_px]) => y_px)
  expect(new Set(y_pxs).size).toBe(2)
  const [end_x, end_y] = coords.at(-1) ?? []
  expect(end_y).toBe(Math.min(...y_pxs)) // ends on the best CPS (SVG y points down)
  const step_x = coords.find(([, y_px]) => y_px === end_y)?.[0]
  expect(end_x).toBeGreaterThan(step_x ?? Infinity)
  // hiding the first record makes the dip the first one
  await navigate(`http://localhost/?hidden=${models[0].model_key}`)
  await tick()
  expect(
    highlighted().map(
      (marker) => marker.closest<SVGGElement>(`g[data-series-id]`)?.dataset.seriesId,
    ),
  ).toEqual([models[1].model_key, models[3].model_key])
})

it(`dims dominated models including staircase corners and keeps tied frontier labels`, async () => {
  const models = [
    [0.9, 0.2],
    [0.9, 0.6],
    [0.5, 0.6],
    [0.5, 0.8],
    [0.5, 0.8],
    [0.3, 0.8],
  ].map(([CPS, F1], idx) => ({
    ...make_models(idx + 1)[0],
    CPS,
    metrics: { discovery: { unique_prototypes: { F1 } } },
  }))
  await mount_scatter({
    models,
    x_key: ALL_METRICS.CPS.key,
    y_key: ALL_METRICS.F1.key,
    show_pareto_frontier: true,
    show_model_labels: true,
  })
  const opacities = () =>
    markers()
      .map((marker) => marker.getAttribute(`fill-opacity`))
      .join(` `)
  expect(opacities()).toBe(`0.3 0.3 0.3 1 1 1`)
  for (const { model_name } of models)
    expect(doc_query(`.scatter`).textContent).toContain(model_name)
  // hiding the (0.9, 0.6) frontier model makes (0.9, 0.2) non-dominated
  ;[...document.querySelectorAll<HTMLLIElement>(`.models-picker li[role="option"]`)]
    .find((li) => li.textContent?.trim() === models[1].model_name)
    ?.click()
  await tick()
  expect(opacities()).toBe(`0.3 0.3 1 1 1`)
})
