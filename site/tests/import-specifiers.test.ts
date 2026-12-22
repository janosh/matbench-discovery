import { globSync, readFileSync, statSync } from 'node:fs'
import { dirname, join, normalize } from 'node:path'
import { expect, test } from 'vite-plus/test'
import pkg from '#site/package.json'

// Local imports name the real file, extension included (`#lib/metrics.ts`, `./Card.svelte`,
// `./schema/model.d.ts`): Node runs them natively, TypeScript resolves package.json imports
// without probing, and `#lib/foo.svelte` can't silently pick a `foo.svelte` component over
// `foo.svelte.ts`. oxlint's import/extensions (vite.config.ts) checks static imports as you
// type; this also covers import(), vi.mock(), .md files and that each names an existing file.
const LOCAL_SPECIFIER =
  /(?:from|import|vi\.\w+)\s*\(?\s*[`'"](?<specifier>(?:#\w+|\.{1,2})\/[^`'"]*)[`'"]/g
// targets with no file of their own
const EXEMPT = new Set([
  `src/figs/payloads.d.ts: #figs/<name>...`, // pattern in a comment
  `tests/lib/environment.test.ts: ./data.json.gz`, // written to a temp dir by the test
])

const subpath_roots = Object.entries(pkg.imports)
  .filter(([key]) => key.endsWith(`/*`))
  .map(([key, target]) => [key.slice(0, -1), target.slice(0, -1)] as const)

const is_file = (path: string) => statSync(path, { throwIfNoEntry: false })?.isFile()

test(`local imports name an existing file, extension included`, () => {
  const offenders: string[] = []
  const files = globSync(`{src,tests,scripts}/**/*.{ts,svelte,md}`)
  for (const file of [...files, `vite.config.ts`]) {
    const text = readFileSync(file, `utf8`)
    for (const { groups, index } of text.matchAll(LOCAL_SPECIFIER)) {
      const specifier = groups?.specifier ?? ``
      const path_spec = specifier.split(`?`)[0]
      // SvelteKit's generated route types live outside the source tree
      if (path_spec.endsWith(`/$types`) || EXEMPT.has(`${file}: ${specifier}`)) continue
      const root = subpath_roots.find(([prefix]) => path_spec.startsWith(prefix))
      const target = root
        ? normalize(root[1] + path_spec.slice(root[0].length))
        : join(dirname(file), path_spec)
      if (!is_file(target))
        offenders.push(`${file}:${text.slice(0, index).split(`\n`).length}: ${specifier}`)
    }
  }
  expect(offenders).toStrictEqual([])
})
