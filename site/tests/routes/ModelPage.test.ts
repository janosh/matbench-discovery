import { format_num } from 'svelte-widgets/format'
import {
  ACTIVE_MODELS,
  MODELS,
  successor_chain,
  update_models_cps,
} from '#lib/models.svelte.ts'
import {
  CDS_CONFIG,
  CMDS_CONFIG,
  CPS_CONFIG,
  update_models_cds,
  update_models_cmds,
} from '#lib/combined-scores.svelte.ts'
import { parse_dependency_spec } from '#lib/environment.ts'
import { get_org_logo } from '#lib/labels.ts'
import { comparison } from '#lib/model-comparison.svelte.ts'
import { model_metric_ranks, RANKED_METRICS } from '#lib/rankings.ts'
import { UNANSWERED_NOTE } from '#lib/table/rows.ts'
import {
  architecture_labels,
  discovery_task_tooltips,
  openness_text,
  targets_tooltips,
} from '#lib/metrics.ts'
import { model_details } from '#lib/server/model-details.ts'
import type { ModelData, ModelDetails } from '#lib/types.ts'
import * as predictions from '#lib/server/predictions.ts'
import DATASETS from '$pkg/datasets.yml'
import pkg from '#site/package.json'
import ModelPage from '#routes/models/[slug]/+page.svelte'
import { load } from '#routes/models/[slug]/+page.server.ts'
import { type ComponentProps, tick } from 'svelte'
import { describe, expect, it, onTestFinished, vi } from 'vite-plus/test'
import {
  doc_query,
  header_name,
  mount,
  mount_with_url,
  patch_model,
  query_param,
} from '../index.ts'

const test_model = MODELS.find((model) =>
  model.authors.some((author) => author.affiliation === `Mirror Physics`),
)
if (!test_model) throw new Error(`missing Mirror Physics model`)
type PageData = ComponentProps<typeof ModelPage>[`data`]
const fixture_data = (
  model: ModelData,
  md_per_system: PageData[`md_per_system`] = null,
  details: Partial<ModelDetails> = {},
): PageData => {
  const canonical = MODELS.find((entry) => entry.model_key === model.model_key)
  if (!canonical) throw new Error(`Missing fixture model ${model.model_key}`)
  patch_model(canonical, model)
  return {
    model_key: model.model_key,
    md_per_system,
    details: { ...model_details(model.model_key), ...details },
  }
}
const mount_page = (model = test_model, details: Partial<ModelDetails> = {}) =>
  mount(ModelPage, {
    target: document.body,
    props: { data: fixture_data(model, null, details) },
  })
const locator_model = MODELS.find((model) => model.model_key === `tace-oam-l`)
if (!locator_model) throw new Error(`missing TACE-OAM-L model`)
const locator_deps = model_details(locator_model.model_key).environment.dependencies
const locator_dependency = locator_deps[0]
if (!locator_dependency) throw new Error(`missing TACE-OAM-L dependency`)
const locator_detail = parse_dependency_spec(locator_dependency).detail

describe(`Model Detail Page`, () => {
  it(`keeps serialized page data tied to live CPS, CMDS and CDS values and ranks`, async () => {
    const score_model = MODELS.find(
      (entry) =>
        Number.isFinite(entry.CPS) &&
        Number.isFinite(entry.metrics?.md?.combined_score) &&
        Number.isFinite(entry.metrics?.diatomics?.combined_score),
    )
    if (!score_model) throw new Error(`Missing model with all combined scores`)
    vi.spyOn(predictions, `read_md_per_system`).mockResolvedValue(null)
    // Exercise the serialized server/client boundary instead of sharing object references.
    const serialized = JSON.stringify(
      await load({ params: { slug: score_model.model_key } } as Parameters<
        typeof load
      >[0]),
    )
    const data: PageData = JSON.parse(serialized)
    // only the detail-page fields stripped from client bundles ride along with the key
    expect(Object.keys(data).toSorted()).toStrictEqual([
      `details`,
      `md_per_system`,
      `model_key`,
    ])
    expect(data).toMatchObject({ model_key: score_model.model_key, md_per_system: null })
    expect(data.details).toStrictEqual(model_details(score_model.model_key))
    mount(ModelPage, { target: document.body, props: { data } })
    await tick()
    const initial_values = [
      score_model.CPS,
      score_model.metrics?.md?.combined_score,
      score_model.metrics?.diatomics?.combined_score,
    ]
    for (const [config, focus, update] of [
      [CPS_CONFIG, `F1`, () => update_models_cps(MODELS, CPS_CONFIG)],
      [CMDS_CONFIG, `vdos_error`, () => update_models_cmds(MODELS, CMDS_CONFIG)],
      [CDS_CONFIG, `speed`, () => update_models_cds(MODELS, CDS_CONFIG)],
    ] as const) {
      const entries = Object.entries(config)
      const weights = entries.map(([, entry]) => entry.weight)
      onTestFinished(() => {
        entries.forEach(([, entry], idx) => (entry.weight = weights[idx]))
        update()
      })
      for (const [key, entry] of entries) entry.weight = Number(key === focus)
      update()
    }
    await tick()
    const ranks = model_metric_ranks(score_model.model_key, ACTIVE_MODELS, RANKED_METRICS)
    const cps = ranks.find(({ metric }) => metric.key === `CPS`)
    if (!cps) throw new Error(`Missing weighted CPS rank`)
    expect(cps.value).not.toBe(initial_values[0])
    expect(doc_query(`.overview a[href="/"]`).textContent).toBe(
      `CPS ${format_num(cps.value, `.3`)}`,
    )
    for (const [idx, task] of ([`md`, `diatomics`] as const).entries()) {
      const rank = ranks.find(({ metric }) => metric.rank_href === `/benchmarks/${task}`)
      if (!rank) throw new Error(`Missing weighted ${task} rank`)
      expect(rank.value).not.toBe(initial_values[idx + 1])
      const card = [...document.querySelectorAll(`.rank-card a`)].find((link) =>
        link.textContent?.includes(task === `md` ? `MD CMDS` : `Diatomics CDS`),
      )
      expect(card?.querySelector(`strong`)?.textContent).toBe(
        format_num(rank.value, rank.metric.format ?? `.3`),
      )
      expect(card?.querySelector(`small`)?.textContent).toBe(
        `#${rank.rank}/${rank.n_models}`,
      )
      // CDS is Speed-only here (GPU in its popover); CMDS has zero Speed weight
      card?.dispatchEvent(new MouseEvent(`mouseenter`))
      await vi.waitFor(() =>
        expect(doc_query(`.popover`).textContent?.includes(`Speed subscore timed`)).toBe(
          task === `diatomics`,
        ),
      )
      card?.dispatchEvent(new MouseEvent(`mouseleave`))
      card?.dispatchEvent(new MouseEvent(`click`, { bubbles: true, cancelable: true }))
      await tick()
      // diatomics' `models` param replaces its curve selection, so keep the DFT refs
      expect(doc_query(`.diagnostic-context a`).getAttribute(`href`)).toBe(
        `/benchmarks/${task}?${task === `md` ? `compare=` : `models=PBE,r2SCAN,`}${score_model.model_key}`,
      )
    }
  })

  it(`renders model details correctly`, async () => {
    const pypi = `https://pypi.org/project/test-model`
    const hyperparams = {
      training: { learning_rate: 0.001 },
      upstream_config: { layers: [32, 64], enabled: true, label: `<model> & "values"` },
    }
    const notes = {
      html: {
        evaluation: `<h3>Model notes</h3><p>Model description</p><ul><li>Run notes</li></ul>`,
      },
    }
    mount_page({ ...test_model, hyperparams, pypi }, { notes })
    expect(document.querySelector(`.discovery-detail`)).toBeNull()
    await tick()
    doc_query<HTMLAnchorElement>(
      `.rank-card a[href="?diagnostic=discovery#diagnostics"]`,
    ).click()
    await tick()

    expect(document.querySelector(`h1`)?.textContent).toBe(test_model.model_name)
    expect(doc_query(`.meta-info`).textContent).toContain(test_model.model_version)
    // upstream tags rarely match the free-form version, so links only use registered URLs
    const header_links = [...document.querySelectorAll(`.meta-info a, .links > a`)]
    expect(header_links.length).toBeGreaterThan(1)
    for (const link of header_links) {
      const href = link.getAttribute(`href`) ?? ``
      if (href.startsWith(`${pkg.repository}/tree/HEAD/`)) continue // model directory
      expect(JSON.stringify(test_model)).toContain(JSON.stringify(href))
    }
    expect(document.body.textContent).toContain(test_model.dates.benchmark_added)
    expect(document.querySelector(`.notes p`)?.textContent).toBe(`Model description`)
    expect(document.querySelector(`.notes li`)?.textContent).toBe(`Run notes`)
    expect(document.querySelector(`.notes p p, .notes p ul`)).toBeNull()
    const note_heading = doc_query(`.notes h3`)
    expect(note_heading.textContent).toBe(`Model notes`)
    // note keys render as sentence-case headings but keep the YAML key as anchor id
    const key_heading = doc_query(`.notes h2#evaluation`)
    expect(key_heading.textContent?.trim()).toBe(`Evaluation`)
    expect(getComputedStyle(note_heading).textAlign).not.toBe(`center`)
    expect(getComputedStyle(doc_query(`.discovery-detail h3`)).textAlign).toBe(`center`)
    if (test_model.dates.paper_published)
      expect(document.body.textContent).toContain(test_model.dates.paper_published)

    const meta_info = doc_query(`.meta-info`)
    expect(meta_info.textContent).toContain(`parameters`)
    expect(
      meta_info.textContent?.includes(`Ensemble ${test_model.n_estimators} models`),
    ).toBe(test_model.n_estimators > 1)
    expect(meta_info.textContent).not.toContain(`Missing preds`)
    const discovery_detail = document.querySelector(`section.discovery-detail`)
    expect(
      discovery_detail?.querySelector(`h2`)?.textContent?.replaceAll(/\s+/g, ` `),
    ).toContain(`Discovery: energy and convex hull diagnostics`)
    expect(doc_query(`.energy-parity-controls .missing-preds`).textContent).toContain(
      `Missing preds: ${test_model.metrics?.discovery?.full_test_set?.missing_preds}`,
    )

    const links = document.querySelectorAll(`.links a`)
    const expected_link_count = [
      test_model.repo,
      test_model.paper,
      test_model.docs,
      test_model.doi,
      pypi,
    ].filter(Boolean).length
    expect(links.length).toBeGreaterThanOrEqual(expected_link_count)
    const rank_layout = getComputedStyle(doc_query(`.rank-card`))
    expect(rank_layout.rowGap).toBe(rank_layout.columnGap)
    for (const control of document.querySelectorAll(
      `.links :is(a, button), .rank-card a`,
    )) {
      const style = getComputedStyle(control)
      expect([``, `auto`, `0px`]).toContain(style.minHeight)
      expect(style.paddingTop).toBe(style.paddingBottom)
    }

    const authors = document.querySelectorAll(`.authors li`)
    expect(authors).toHaveLength(test_model.authors.length)
    for (const [idx, yaml_author] of test_model.authors.entries()) {
      const author_elem = authors[idx]
      expect(author_elem.textContent).toContain(yaml_author.name)
      expect(
        !yaml_author.affiliation ||
          author_elem.textContent?.includes(yaml_author.affiliation),
      ).toBe(true)
      const email_link = author_elem.querySelector<HTMLElement>(`[href^="mailto:"]`)
      expect(Boolean(email_link)).toBe(Boolean(yaml_author.email))
      if (email_link) {
        expect(email_link.style.fontSize).toBe(`1.1em`)
        expect(email_link.style.paddingRight).toBe(`0.2em`)
      }
      expect(Boolean(author_elem.querySelector(`[href="${yaml_author.github}"]`))).toBe(
        Boolean(yaml_author.github),
      )
      expect(
        author_elem
          .querySelector(`[href="${yaml_author.orcid}"]`)
          ?.getAttribute(`aria-label`),
      ).toBe(yaml_author.orcid ? `ORCID` : undefined)
      expect(author_elem.querySelector(`img.org-logo`)?.getAttribute(`src`)).toBe(
        yaml_author.affiliation ? get_org_logo(yaml_author.affiliation)?.src : undefined,
      )
    }

    const expected_trainers = model_details(test_model.model_key).trained_by ?? []
    const trainers = document.querySelectorAll(`.trained-by li`)
    expect(trainers).toHaveLength(expected_trainers.length)
    for (const [idx, trainer] of expected_trainers.entries()) {
      const trainer_el = trainers[idx]
      expect(trainer_el.textContent).toContain(trainer.name)
      expect(
        !trainer.affiliation || trainer_el.textContent?.includes(trainer.affiliation),
      ).toBe(true)
    }

    const model_info = doc_query(`.model-info`)
    const expected_role =
      test_model.targets === `E` ? `Energy predictor` : `Interatomic potential`
    expect(doc_query(`.overview`).textContent).toContain(expected_role)
    expect(model_info.querySelector(`ul`)).toBeNull()
    expect(
      [...model_info.querySelectorAll(`dl`)].map((list) =>
        list.getAttribute(`aria-label`),
      ),
    ).toStrictEqual([`Specifications`, `Discovery protocol`])
    const info_rows = [...model_info.querySelectorAll(`dl > div`)].map((row) => [
      row.querySelector(`dt`)?.textContent,
      row.querySelector(`dd`)?.textContent?.trim().replaceAll(/\s+/g, ` `),
    ])
    expect(info_rows).toStrictEqual([
      [
        `Architecture`,
        test_model.architecture_types.map((arch) => architecture_labels[arch]).join(`, `),
      ],
      [
        `Outputs`,
        `${targets_tooltips[test_model.targets]} ${test_model.targets.replaceAll(`_`, ``)}`,
      ],
      [`Openness`, openness_text(test_model.openness)],
      [
        `Training`,
        `${discovery_task_tooltips[test_model.train_task]} ${test_model.train_task}`,
      ],
      [
        `Evaluation`,
        `${discovery_task_tooltips[test_model.test_task]} ${test_model.test_task}`,
      ],
    ])
    const detail_position = doc_query(`.overview`).compareDocumentPosition(
      doc_query(`.discovery-detail`),
    )
    expect(Boolean(detail_position & Node.DOCUMENT_POSITION_FOLLOWING)).toBe(true)
    expect(
      [...document.querySelectorAll(`.licenses dt`)].map((item) => item.textContent),
    ).toStrictEqual([`Code license`, `Checkpoint license`])
    expect(
      [...document.querySelectorAll(`.licenses dd`)].map((item) =>
        item.textContent?.trim(),
      ),
    ).toStrictEqual([test_model.license.code, test_model.license.checkpoint])

    // one dataset link per training_sets entry
    expect(document.querySelectorAll(`.training-set a`)).toHaveLength(
      test_model.training_sets.length,
    )
    for (const dataset_key of test_model.training_sets)
      expect(doc_query(`.training-set`).textContent).toContain(
        DATASETS[dataset_key].license,
      )

    const hyperparams_tree = doc_query(`.hyperparams .json-tree`)
    expect(
      hyperparams_tree.querySelector(`.json-value.number`)?.textContent?.trim(),
    ).toBe(`0.001`)
    expect(
      hyperparams_tree.querySelector(`.json-value.boolean`)?.textContent?.trim(),
    ).toBe(`true`)
    expect(hyperparams_tree.querySelector(`.json-value.string`)?.textContent).toContain(
      hyperparams.upstream_config.label,
    )
    expect(hyperparams_tree.querySelector(`model`)).toBeNull()
    expect(
      hyperparams_tree.querySelector(
        `.json-tree-header, .collapse-level-btn, .size-hint`,
      ),
    ).toBeNull()
    const training_node = doc_query(`[data-path="training"]`, hyperparams_tree)
    training_node.click()
    await tick()
    expect(hyperparams_tree.querySelector(`.path-breadcrumb`)).toBeNull()
    doc_query<HTMLButtonElement>(`.collapse-toggle`, training_node).click()
    await tick()
    expect(training_node.getAttribute(`aria-expanded`)).toBe(`false`)

    // null md_per_system page data -> no per-system MD section
    expect(document.querySelector(`section.md-per-system`)).toBeNull()
  }, 10_000)

  const model_by_key = (key: string) => {
    const model = MODELS.find(({ model_key }) => model_key === key)
    if (!model) throw new Error(`missing ${key}`)
    return model
  }
  it.each([
    [`bowsr`, `GNN, Bayesian optimization`],
    [`alchembert`, `Transformer`],
    [`mace-mp-0`, `GNN`],
  ])(`displays %s architecture as %s`, (key, expected) => {
    mount_page(model_by_key(key))
    const arch_row = doc_query(`dl[aria-label="Specifications"] > div`)
    expect(arch_row.querySelector(`dd`)?.textContent?.trim()).toBe(expected)
  })

  const model_name = (key: string) => model_by_key(key).model_name
  // multi-hop chain, whose newest end moves as models are added
  const dpa_latest =
    successor_chain(model_by_key(`dpa3-v2-mptrj`)).at(-1)?.model_key ?? ``
  it.each([
    [
      `dpa3-v1-mptrj`,
      `This model is superseded by ${model_name(`dpa3-v2-mptrj`)} (latest: ${model_name(dpa_latest)}) and is not ranked on the leaderboards.`,
      [`dpa3-v2-mptrj`, dpa_latest],
    ],
    [
      `tace-oam-rra-preview`,
      `This model is superseded by ${model_name(`tece-oam-rra-1.0`)} and is not ranked on the leaderboards.`,
      [`tece-oam-rra-1.0`],
    ],
    [`alignn-ff`, `This model is aborted and is not ranked on the leaderboards.`, []],
    [`gnome`, `This model is deprecated and is not ranked on the leaderboards.`, []],
    [`mace-mp-0`, null, []],
  ])(`shows the lifecycle banner for %s`, (key, expected_text, linked_keys) => {
    const model = model_by_key(key)
    mount_page(model)
    if (expected_text) expect(document.querySelector(`.diagnostic-context`)).toBeNull()
    const f1 = model.metrics?.discovery?.unique_prototypes?.F1
    if (expected_text && f1 !== undefined) {
      const card = doc_query(`.rank-card a[href="?diagnostic=discovery#diagnostics"]`)
      expect(doc_query(`strong`, card).textContent).toBe(format_num(f1, `.3`))
      expect(card.querySelector(`small`)).toBeNull()
    }
    const banner = document.querySelector(`.lifecycle-banner`)
    expect(banner?.textContent?.replaceAll(/\s+/g, ` `).trim() ?? null).toBe(
      expected_text,
    )
    expect(
      [...(banner?.querySelectorAll(`a`) ?? [])].map((link) => link.getAttribute(`href`)),
    ).toStrictEqual(linked_keys.map((linked) => `/models/${linked}`))
  })

  it.each([
    `https://pypi.org/project/test-model`,
    `https://pypi.org/project/test-model/`,
    `https://pypi.org/project/test-model/1.2.3/?source=docs#files`,
  ])(`builds the install command from %s`, (pypi) => {
    mount_page({ ...test_model, pypi })
    const install_code = doc_query(`.meta-info code`)
    expect(install_code.textContent?.trim()).toBe(`uv pip install test-model`)
    // identical on every model page, so site search must skip it and the link row
    expect(install_code.hasAttribute(`data-pagefind-ignore`)).toBe(true)
    expect(doc_query(`section.links`).hasAttribute(`data-pagefind-ignore`)).toBe(true)
  })

  it.each([
    [true, `MIT`],
    [false, `MIT`],
    [true, `unreleased`],
    [false, `unreleased`],
  ] as const)(
    `gates run instructions on phonon settings (%s) and checkpoint availability (%s)`,
    (configured, checkpoint) => {
      mount_page({
        ...test_model,
        license: { ...test_model.license, checkpoint },
        hyperparams: configured
          ? { evaluation: { phonons: { protocol: `phonondb-v1` } } }
          : undefined,
      })
      const command = document.querySelector(`.runner-command code`)
      expect(Boolean(command)).toBe(configured && checkpoint !== `unreleased`)
      if (command)
        expect(command.textContent).toBe(
          `uv run scripts/run_phonons.py --model ${test_model.model_key} --print-cmd --dry-run`,
        )
      expect(Boolean(document.querySelector(`.run-model a[href="#dependencies"]`))).toBe(
        checkpoint !== `unreleased`,
      )
      // run instructions follow the environment they reference, not the task scores
      const run_model = document.querySelector(`.run-model`)
      if (run_model) expect(run_model.previousElementSibling?.matches(`.deps`)).toBe(true)
    },
  )

  const authors = `Source: self-reported by the authors`
  it.each([
    [
      `orb-v3`,
      [`Discovery, Geometry Optimization:`, `Phonons:`, `Diatomics:`],
      Array(3).fill(`Source: paper`),
    ],
    [
      `mena-lam-6`,
      [`Discovery:`, `Phonons:`, `Diatomics:`],
      [authors, authors, `Source: paper`],
    ],
  ])(`lists test-set evidence for %s`, (model_key, task_labels, sources) => {
    const model = MODELS.find((entry) => entry.model_key === model_key)
    if (!model) throw new Error(`missing ${model_key}`)
    mount_page(model)
    const items = [...document.querySelectorAll(`section.test-set-informed li`)]
    expect(items.map((item) => item.querySelector(`strong`)?.textContent)).toStrictEqual(
      task_labels,
    )
    expect(
      items.map((item) =>
        item.querySelector(`small`)?.textContent?.split(` (`)[0].trim(),
      ),
    ).toStrictEqual(sources)
    const evidence = model.test_set_informed ?? []
    for (const [idx, { reason, url, location, quote }] of evidence.entries()) {
      const item = items[idx]
      expect(item?.textContent).toContain(reason)
      const link = item?.querySelector<HTMLAnchorElement>(`a`)
      expect(link?.getAttribute(`href`)).toBe(url)
      expect(link?.textContent).toBe(location ?? url)
      expect(item?.querySelector(`blockquote`)?.textContent).toBe(quote)
    }
  })

  it.each([
    [undefined, UNANSWERED_NOTE],
    [[], `The authors state that no benchmark test set informed this model.`],
  ])(`tells test_set_informed=%o apart`, (test_set_informed, text) => {
    mount_page({ ...MODELS[0], test_set_informed })
    const section = doc_query(`section.test-set-informed`)
    expect(section.textContent).toContain(text)
    expect(section.querySelector(`li`)).toBeNull()
  })

  it(`preserves both ends of overflowing dependency details`, () => {
    mount_page({ ...locator_model, hyperparams: undefined })

    expect(document.querySelector(`.hyperparams`)).toBeNull()
    const names = [...document.querySelectorAll(`.deps li > a:first-child`)].map(
      (name) => name.textContent?.trim() ?? ``,
    )
    expect(names).toHaveLength(locator_deps.length)
    expect(names).toStrictEqual(
      names.toSorted((name_a, name_b) =>
        name_a.localeCompare(name_b, `en`, { sensitivity: `base` }),
      ),
    )
    const link = document.querySelector<HTMLAnchorElement>(
      `.deps .dependency-detail[aria-label="${locator_detail}"]`,
    )
    if (!link) throw new Error(`missing dependency detail link`)
    const [leading, trailing] = link.querySelectorAll(`span`)
    if (!leading || !trailing) throw new Error(`missing dependency detail spans`)
    // happy-dom doesn't reflect aria-* attributes to element properties (ariaLabel)
    expect(link.getAttribute(`aria-label`)).toBe(locator_detail)
    expect(link.title).toBe(locator_detail)
    expect(leading.textContent).toBe(locator_detail.slice(0, -10))
    expect(trailing.textContent).toBe(locator_detail.slice(-10))
    expect(getComputedStyle(leading).textOverflow).toBe(`ellipsis`)
  })

  it(`navigates available task diagnostics and keeps unavailable tasks linked to their leaderboard`, async () => {
    await mount_with_url(ModelPage, `http://localhost/models/${test_model.model_key}`, {
      props: {
        data: fixture_data({
          ...test_model,
          metrics: {
            ...test_model.metrics,
            md: { status: `not_available`, reason: `Missing <reference> & metadata.` },
            diatomics: undefined,
          },
        }),
      },
    })

    const rank_links = [...document.querySelectorAll(`.rank-card a`)]
    expect(rank_links).toHaveLength(RANKED_METRICS.length - 1)
    const link_texts = rank_links.map((link) => link.textContent?.trim() ?? ``)
    expect(link_texts.some((text) => text.startsWith(`Discovery F1`))).toBe(true)
    expect(document.querySelector(`.energy-parity-plot`)).toBeNull()
    expect(rank_links.some((link) => link.textContent?.includes(`No results`))).toBe(true)
    // until a task is picked, the hint sits right under the score cards
    expect(doc_query(`.rank-card + .rank-hint`).textContent).toContain(
      `Click a task score`,
    )
    rank_links[0]?.dispatchEvent(new MouseEvent(`mouseenter`))
    await vi.waitFor(() =>
      expect(
        document.querySelector(`.popover`)?.textContent?.trim().replaceAll(/\s+/g, ` `),
      ).toMatch(/^Ranked \d+ of \d+ active models with this metric/),
    )
    expect(doc_query(`.popover strong`).textContent).toMatch(/^\d+ of \d+$/)
    expect(document.querySelector(`.popover br`)).not.toBeNull()
    rank_links[0].dispatchEvent(new MouseEvent(`mouseleave`))
    rank_links[3].dispatchEvent(new MouseEvent(`mouseenter`))
    await vi.waitFor(() =>
      expect(document.querySelector(`.popover`)?.textContent).toContain(
        `Missing <reference> & metadata.`,
      ),
    )
    expect(document.querySelector(`.popover reference`)).toBeNull()
    for (const [idx, link] of rank_links.entries()) {
      if (link.textContent?.includes(`No results`))
        expect(link.getAttribute(`href`)).toMatch(/^\/benchmarks\//)
      else
        expect(link.getAttribute(`href`)).toBe(
          `?diagnostic=${[`discovery`, `geo-opt`, `phonons`][idx]}#diagnostics`,
        )
    }
    rank_links[0].dispatchEvent(new MouseEvent(`click`, { bubbles: true, ctrlKey: true }))
    await tick()
    expect(document.querySelector(`.discovery-detail`)).toBeNull()
    rank_links[0].dispatchEvent(
      new MouseEvent(`click`, { bubbles: true, cancelable: true }),
    )
    await tick()
    expect(query_param(`diagnostic`)).toBe(`discovery`)
    expect(document.querySelector(`.discovery-detail`)).not.toBeNull()
    expect(rank_links[0].getAttribute(`aria-current`)).toBe(`true`)
    expect(document.querySelector(`.rank-hint`)).toBeNull()
    // discovery's leaderboard ignores `models`, so highlight the row via `compare`
    expect(doc_query(`.diagnostic-context a`).getAttribute(`href`)).toBe(
      `/benchmarks/discovery?compare=${test_model.model_key}`,
    )
    rank_links[1].dispatchEvent(new MouseEvent(`click`, { bubbles: true }))
    await tick()
    expect(query_param(`diagnostic`)).toBe(`geo-opt`)
    expect(document.querySelector(`.discovery-detail`)).toBeNull()
    expect(doc_query(`.diagnostic-context a`).getAttribute(`href`)).toBe(
      `/benchmarks/geo-opt?models=${test_model.model_key}`,
    )
    rank_links[2].dispatchEvent(new MouseEvent(`click`, { bubbles: true }))
    await tick()
    expect(doc_query(`.diagnostic-context a`).getAttribute(`href`)).toBe(
      `/benchmarks/phonons?model=${test_model.model_key}`,
    )
  })

  it(`keeps the score-card hint when the selected task has no results`, async () => {
    const md_status_only = {
      ...test_model,
      metrics: { ...test_model.metrics, md: { status: `not_available` as const } },
    }
    await mount_with_url(
      ModelPage,
      `http://localhost/models/${test_model.model_key}?diagnostic=md`,
      { props: { data: fixture_data(md_status_only) } },
    )
    expect(doc_query(`.rank-card + .rank-hint`).textContent).toContain(
      `Click a task score`,
    )
    expect(document.querySelector(`.diagnostic-context`)).toBeNull()
  })

  it(`appends the model to the current comparison in its leaderboard link`, async () => {
    const other = MODELS.find(({ model_key }) => model_key !== test_model.model_key)
    if (!other) throw new Error(`Missing second model`)
    comparison.set([other.model_key, test_model.model_key])
    onTestFinished(() => comparison.keys.clear())
    const url = `http://localhost/models/${test_model.model_key}?diagnostic=discovery`
    await mount_with_url(ModelPage, url, { props: { data: fixture_data(test_model) } })
    expect(doc_query(`.diagnostic-context a`).getAttribute(`href`)).toBe(
      `/benchmarks/discovery?compare=${other.model_key},${test_model.model_key}`,
    )
  })

  it(`renders per-system MD breakdown from page data`, async () => {
    const md_per_system = [
      {
        system: `bulkCu_1000K`,
        temperature_kelvin: 1000,
        vdos_error: 12.3,
        n_atoms: 108,
        run_time_sec: 1200,
      },
      {
        system: `CsSnI3_500K`,
        temperature_kelvin: 500,
        vdos_error: 45.6,
        n_atoms: 135,
        run_time_sec: 800,
      },
    ]
    await mount_with_url(
      ModelPage,
      `http://localhost/models/${test_model.model_key}?diagnostic=md`,
      {
        props: {
          data: fixture_data(
            {
              ...test_model,
              metrics: {
                ...test_model.metrics,
                md: {
                  pred_file: { name: `md.csv.gz`, url: `https://example.com/md.csv.gz` },
                },
              },
            },
            md_per_system,
          ),
        },
      },
    )

    expect(doc_query(`.diagnostic-context a`).getAttribute(`href`)).toBe(
      `/benchmarks/md?compare=${test_model.model_key}`,
    )
    const section = document.querySelector(`section.md-per-system`)
    expect(section?.textContent).toContain(`per-system breakdown`)
    expect(section?.querySelectorAll(`tbody tr`)).toHaveLength(2)
    // only columns present in the rows render (no pressure/RMSE/time cols here)
    const headers = [...(section?.querySelectorAll(`th`) ?? [])].map(header_name)
    expect(headers).toContain(`System`)
    expect(headers).toContain(`ΔvDOS (%)`)
    expect(headers).not.toContain(`ΔP (%)`)
    expect(headers).toContain(`twall (s)`)
  })

  it(`lazy-mounts energy parity plots and observes their size`, async () => {
    const observe = vi.spyOn(ResizeObserver.prototype, `observe`)
    mount_page()
    await tick()
    doc_query<HTMLAnchorElement>(
      `.rank-card a[href="?diagnostic=discovery#diagnostics"]`,
    ).click()
    await tick()

    // only the default tab's plot mounts on load; toggling mounts the other for good
    expect(document.querySelectorAll(`section.energy-parity-plot`)).toHaveLength(1)
    const tab_buttons = document.querySelectorAll<HTMLButtonElement>(
      `.energy-parity-tabs button`,
    )
    // Only loading tabs need spinner space; inactive/finished tabs fit their labels.
    expect(tab_buttons[0].querySelector(`.spinner`)).not.toBeNull()
    expect(tab_buttons[1].querySelector(`.spinner`)).toBeNull()
    tab_buttons[1].click()
    await tick()
    expect(tab_buttons[0].querySelector(`.spinner`)).toBeNull()
    expect(tab_buttons[1].querySelector(`.spinner`)).not.toBeNull()
    tab_buttons[0].click()
    await tick()
    expect(document.querySelectorAll(`section.energy-parity-plot`)).toHaveLength(2)
    expect(observe).toHaveBeenCalledWith(
      document.querySelector(`section.energy-parity-plot`),
    )
    await vi.waitFor(() => {
      expect(document.querySelector(`.energy-parity-tabs .spinner`)).toBeNull()
    })
  })

  it(`restores the active energy parity tab from the energy_tab URL param`, async () => {
    await mount_with_url(
      ModelPage,
      `http://localhost/models/${test_model.model_key}?diagnostic=discovery&energy_tab=each`,
      { props: { data: fixture_data(test_model) } },
    )

    expect(
      document.querySelector(`[aria-label="Energy parity diagnostics"]`),
    ).not.toBeNull()
    const tab_buttons = document.querySelectorAll<HTMLButtonElement>(
      `.energy-parity-tabs button`,
    )
    expect(tab_buttons[0].getAttribute(`aria-checked`)).toBe(`false`)
    expect(tab_buttons[1].getAttribute(`aria-checked`)).toBe(`true`)

    // clicking back to the default tab drops the param from the URL
    tab_buttons[0].click()
    await tick()
    expect(query_param(`energy_tab`)).toBeNull()
  })
})
