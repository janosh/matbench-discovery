import { load } from '#routes/changelog/+page.server.ts'
import Page from '#routes/changelog/+page.svelte'
import { expect, it } from 'vite-plus/test'
import { doc_query, mount } from '../index.ts'

it(`renders changelog Markdown with release headings and linked code`, async () => {
  mount(Page, { target: document.body, props: { data: await load() } })

  // one page title, releases as h2 and their sections (Migration, Features, ...) as h3
  const h1s = [...document.querySelectorAll(`h1`)].map((h1) => h1.textContent)
  expect(h1s).toStrictEqual([`Changelog`])
  expect(document.querySelector(`h2 ~ h3`)).not.toBeNull()
  // newest release (or Unreleased, comparing against main) first; match the shape,
  // not a pinned version, so releases don't break it
  const release_link = doc_query<HTMLAnchorElement>(`h2 a`)
  const version = release_link.textContent ?? ``
  expect(version).toMatch(/^(?:v\d+\.\d+\.\d+|Unreleased)$/)
  const compare_ref = version === `Unreleased` ? `main` : version
  expect(release_link.getAttribute(`href`)).toMatch(
    new RegExp(
      `^https://github\\.com/janosh/matbench-discovery/compare/v[\\d.]+\\.\\.\\.${compare_ref}$`,
    ),
  )
  // PR number or commit SHA
  expect(doc_query(`li a code`).textContent).toMatch(/^(?:#\d+|[\da-f]{7,40})$/)
})
