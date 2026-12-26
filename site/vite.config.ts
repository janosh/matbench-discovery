import adapter from '@sveltejs/adapter-static'
import type { Adapter } from '@sveltejs/kit'
import { sveltekit } from '@sveltejs/kit/vite'
import { create_markdown, markdown } from 'svelte-widgets/markdown'
import { execFileSync } from 'node:child_process'
import fs from 'node:fs'
import { createRequire } from 'node:module'
import path from 'node:path'
import zlib from 'node:zlib'
import { default_highlighter } from 'svelte-widgets/highlight'
import { heading_anchor_html } from 'svelte-widgets/heading-anchors'
import { make_config } from 'svelte-widgets/vite-config'
import { yaml_plugin } from 'svelte-widgets/yaml'
import type { Plugin } from 'vite-plus'
import { render_data_markdown, slim_client_model_data } from './scripts/markdown-data.ts'
import {
  schema_types,
  schema_yml_path,
  sync_schema_types,
  type SchemaName,
} from './scripts/schema-types.ts'

// vp check runs tsconfig.json's contentMappers only with this set, else it rejects the key.
// Remove once https://github.com/oxc-project/oxc/pull/31011 ships in vite-plus.
process.env.TSRS_LINT_RUN_EXTERNAL_CODE = `1`

// adapter-static, then a Pagefind full-text index of every prerendered page (code blocks
// included, e.g. install commands) in build/pagefind for PageSearch in ModelTools.svelte
const static_adapter_with_search = (): Adapter => {
  const static_adapter = adapter()
  return {
    ...static_adapter,
    async adapt(builder) {
      await static_adapter.adapt(builder)
      const pagefind = await import(`pagefind`) // build-only, so dev and tests skip it
      const check = ({ errors }: { errors: string[] }) => {
        if (errors.length) throw new Error(`Pagefind: ${errors.join(`\n`)}`)
      }
      try {
        const { index, errors } = await pagefind.createIndex()
        check({ errors })
        if (!index) throw new Error(`Pagefind did not create an index`)
        const added = await index.addDirectory({ path: `build` })
        check(added)
        check(await index.writeFiles({ outputPath: `build/pagefind` }))
        builder.log.success(`Pagefind indexed ${added.page_count} pages`)
      } finally {
        await pagefind.close()
      }
    },
  }
}

// sveltekit() plugin options: svelte compiler settings plus kit options (adapter, version)
export const svelte_config = {
  extensions: [`.svelte`, `.md`],
  // Pages use up to 40 stylesheets, most around 1 kB. Without a request for each, they
  // paint 20-50 ms sooner.
  inlineStyleThreshold: 10_000,

  preprocess: [
    markdown(
      create_markdown({
        math: true,
        typography: true,
        highlight: default_highlighter.highlight,
      }),
    ),
    {
      name: `figure-refs`,
      markup: (file: { content: string; filename?: string }) => {
        const filename = file.filename?.replaceAll(`\\`, `/`) ?? ``
        const route = filename.split(`site/src/routes/`)[1] ?? ``

        // Only manuscript figure markdown uses @label/@fig citation-style rewrites.
        if (!route.includes(`discovery-metric-figs`)) return { code: file.content }

        const fig_index: string[] = []

        // Replace figure labels with 'Fig. {n}' and add to fig_index
        let code = file.content.replaceAll(
          /@label:(?<id>(?:fig|tab):[^\s]+)/g,
          (_match, id: string) => {
            if (!fig_index.includes(id)) fig_index.push(id)
            return `<strong id='${id}'>${heading_anchor_html(id)}Fig. ${fig_index.length}</strong>`
          },
        )

        // Resolve references after collecting all labels, including forward references.
        code = code.replaceAll(
          /@(?<id>(?<fig>fig):(?:[a-z0-9]+-?)+)/gi, // Match case-insensitive but replace case-sensitive
          // @(f|F)ig becomes '(f|F)ig. {n}'
          (_full_str, id: string, fig_or_Fig: string) => {
            const id_lower = id.toLowerCase()
            let idx: number | string = fig_index.indexOf(id_lower) + 1
            if (idx === 0) {
              console.warn(
                `Figure id='${id}' not found, expected one of ${fig_index.join(`, `)}`,
              )
              idx = `not found`
            }
            return `<a href="#${id_lower}">${fig_or_Fig}. ${idx}</a>`
          },
        )

        return { code }
      },
    },
  ],

  adapter: static_adapter_with_search(),
  prerender: { entries: [`*`, `/tasks`] },
  // Date.now() diverges across Vite+ SSR/client config loads and breaks hydration.
  version: process.env.NODE_ENV === `production` ? undefined : { name: `dev` },
} satisfies NonNullable<Parameters<typeof sveltekit>[0]>

// Load committed data payloads as parsed ES modules. Figure payloads in site/src/figs
// are typed per payload in src/figs/payloads.d.ts. Two formats: <name>.json.gz
// (static, gzipped) and <name>.jsonl (multi-model, one model per line + a {"_base": {...}} line,
// reassembled with _base.derived flattened beside its identity, without provenance_keys).
// Both embed as JSON.parse('...') (cheap V8 parse; @__PURE__ drops unused payloads).
// .jsonl goes through attach_style (#lib/fig-helpers.ts) so pages import pre-styled models.
const provenance_keys = new Set([`audit`, `schema_version`, `input_artifacts`]) // unused by the site
const json_payload_plugin = (): Plugin => ({
  name: `json-payload`,
  load(id) {
    const file = id.split(`?`)[0]
    if (file.endsWith(`.json.gz`)) {
      const json = zlib.gunzipSync(fs.readFileSync(file)).toString(`utf8`)
      const code = `export default /* @__PURE__ */ JSON.parse(${JSON.stringify(json)})`
      return { code, map: null }
    }
    if (file.endsWith(`.jsonl`)) {
      const base: Record<string, unknown> = {}
      const models: unknown[] = []
      // Python payload validation enforces canonical LF records. The build loader trims
      // lines only to tolerate checkout line-ending conversion while reconstructing data.
      for (const raw of fs.readFileSync(file, `utf8`).split(`\n`)) {
        const line = raw.trim()
        if (!line) continue
        const entry = JSON.parse(line) as Record<string, unknown>
        if (`_base` in entry && Object.keys(entry).length === 1) {
          // oxlint-disable-next-line no-underscore-dangle -- _base is the shared-fields sentinel
          const { derived, ...metadata } = entry._base as Record<string, unknown>
          if (!derived || typeof derived !== `object` || Array.isArray(derived)) {
            throw new TypeError(`${file}: _base.derived must be an object`)
          }
          Object.assign(base, metadata, derived)
        } else models.push(entry)
      }
      const json = JSON.stringify({ ...base, models }, (key, value: unknown) =>
        provenance_keys.has(key) ? undefined : value,
      )
      const code = `import { attach_style } from '#lib/fig-helpers.ts';
export default /* @__PURE__ */ attach_style(JSON.parse(${JSON.stringify(json)}))`
      return { code, map: null }
    }
    return null
  },
})

// YAML imports with Markdown notes rendered; client bundles additionally drop model
// fields only SSR needs (see slim_client_model_data). Vite passes `ssr` per transform.
// Vitest has no client/server split (page tests mount components with server-loaded
// fixtures), so it keeps full data; tests cover slim_client_model_data directly.
const site_yaml_plugin = (): Plugin => {
  const ssr_yaml = yaml_plugin({ transform: render_data_markdown })
  const client_yaml = yaml_plugin({
    transform: async (data, filename) =>
      slim_client_model_data(await render_data_markdown(data, filename), filename),
  })
  return {
    name: ssr_yaml.name,
    enforce: ssr_yaml.enforce,
    transform: (source, id, options) =>
      (options?.ssr || process.env.VITEST ? ssr_yaml : client_yaml).transform(source, id),
  }
}

// Dev-server plugin regenerating src/lib/schema/*.d.ts when a tests/*-schema.yml changes.
// Tests consume the committed declarations; tests/scripts/schema-types.test.ts fails
// when they are stale.
function yaml_schema_to_typescript_plugin(): Plugin {
  const names = Object.keys(schema_types) as SchemaName[]
  // always all of them, since dataset-schema.yml $refs definitions in model-schema.yml
  const sync = () =>
    sync_schema_types(names).catch((error: unknown) =>
      console.error(`Error generating types from tests/*-schema.yml:`, error),
    )
  return {
    name: `yaml-schema-to-typescript`,
    apply: (_config, { command }) => command === `serve` && !process.env.VITEST,
    configureServer(server) {
      const schema_paths = names.map(schema_yml_path)
      void sync()
      server.watcher.add(schema_paths)
      server.watcher.on(`change`, (changed_file) => {
        if (schema_paths.includes(changed_file)) void sync()
      })
    },
  }
}

const config = make_config()
// Vite's bundle loader does not provide import.meta.resolve for the inline Svelte config.
const matterviz_dist = path.dirname(createRequire(import.meta.url).resolve(`matterviz`))
const three_compat = path.resolve(matterviz_dist, `scene/three-compat.js`)

// Every page needs the root layout's static imports: one chunk instead of ~20 small ones
const layout_chunk = { name: `core`, test: /src\/routes\/\+layout\.svelte$/ }

export default {
  ...config, // shared lint/fmt/build
  define: {
    BENCHMARK_REVISION: JSON.stringify({
      commit: execFileSync(`git`, [`rev-parse`, `HEAD`], { encoding: `utf8` }).trim(),
      modified: Boolean(
        execFileSync(`git`, [`status`, `--porcelain`], { encoding: `utf8` }).trim(),
      ),
      captured_at: new Date().toISOString(),
    }),
  },
  fmt: { ...config.fmt, ignorePatterns: [`src/routes/**/*.json`, `src/figs/**/*.json`] },
  lint: {
    ...config.lint,
    rules: {
      ...config.lint.rules,
      // beyond the shared rules
      'eslint/no-loop-func': `error`,
      'typescript/require-await': `error`,
      'typescript/strict-void-return': `error`,
      'promise/catch-or-return': `error`,
      'unicorn/new-for-builtins': `error`,
      'unicorn/no-array-for-each': `error`,
      'unicorn/no-object-as-default-parameter': `error`,
      'unicorn/no-unreadable-array-destructuring': `error`,
      'unicorn/prefer-at': `error`,
      'unicorn/prefer-number-properties': `error`,
      'unicorn/prefer-response-static-json': `error`,
      'unicorn/prefer-spread': `error`,
      'vitest/no-duplicate-hooks': `error`,
      'vitest/prefer-called-times': `error`,
      'vitest/prefer-expect-resolves': `error`,
      'vitest/prefer-mock-promise-shorthand': `error`,
      'vitest/prefer-mock-return-shorthand': `error`,
      // Local imports name their file. ignorePackages would skip `#lib/*` too, so ignore what
      // isn't local instead, plus the bare `#lib` barrel and SvelteKit's generated `./$types`.
      // Resolving each import, the rule also flags `#lib/x.svelte` loading x.svelte.ts.
      // tests/import-specifiers.test.ts covers what oxlint can't see: import(), vi.mock(), .md
      'eslint-plugin-import/extensions': [
        `error`,
        `always`,
        {
          pathGroupOverrides: [`[!#.]*`, `[!#.]*/**`, `#lib`, `**/$types`].map(
            (pattern) => ({ pattern, action: `ignore` }),
          ),
        },
      ],
    },
  },
  plugins: [
    sveltekit(svelte_config),
    site_yaml_plugin(),
    yaml_schema_to_typescript_plugin(),
    json_payload_plugin(),
  ],
  worker: { plugins: () => [json_payload_plugin()] },
  environments: {
    client: {
      build: {
        rolldownOptions: { output: { codeSplitting: { groups: [layout_chunk] } } },
      },
    },
  },

  server: {
    fs: { allow: [`../..`] }, // Needed to import from $root
    port: 3000,
  },

  preview: { port: 3000 },

  test: {
    environment: `happy-dom`, // Faster than jsdom
    css: true,
    pool: `threads`,
    testTimeout: 15_000,
    // undo vi.stubGlobal/vi.stubEnv after every test, so files need no manual cleanup
    unstubGlobals: true,
    unstubEnvs: true,
    setupFiles: `tests/index.ts`,
    dir: `tests`,
    include: [`**/*.test.ts`, `**/*.test.svelte.ts`],
    // matterviz imports @spglib/moyo-wasm whose wasm binary can't load under vitest/node
    // (the .wasm references a missing _bg.js glue), so stub both the bare package and its
    // `/moyo_wasm_bg.wasm?url` subpath with a no-op mock
    alias: [
      {
        find: /^@spglib\/moyo-wasm(?:$|\/moyo_wasm_bg\.wasm)/,
        replacement: path.resolve(`tests/mocks/moyo-wasm.ts`),
      },
    ],
  },

  resolve: {
    dedupe: [`svelte`, `svelte-widgets`],
    conditions: process.env.VITEST ? [`browser`] : undefined,
    alias: [
      // Keep bare Three imports on Matterviz's WebGPU-compatible build to avoid duplicates.
      { find: /^three$/, replacement: three_compat },
      // Both leave the package, so they can't be # subpath imports (Node and TS reject ../
      // targets). Repeated as `paths` in tsconfig.json.
      { find: `$root`, replacement: path.resolve(`..`) },
      { find: `$pkg`, replacement: path.resolve(`../matbench_discovery`) },
    ],
  },
}
