import adapter from '@sveltejs/adapter-static'
import type { Adapter } from '@sveltejs/kit'
import { sveltekit } from '@sveltejs/kit/vite'
import type { JSONSchema4 } from 'json-schema'
import { compile as json_to_ts } from 'json-schema-to-typescript'
import { create_markdown, markdown } from 'svelte-widgets/markdown'
import { execFileSync } from 'node:child_process'
import fs from 'node:fs'
import { createRequire } from 'node:module'
import os from 'node:os'
import path from 'node:path'
import zlib from 'node:zlib'
import { default_highlighter } from 'svelte-widgets/highlight'
import { heading_anchor_html } from 'svelte-widgets/heading-anchors'
import { make_config } from 'svelte-widgets/vite-config'
import { parse_yaml, yaml_plugin } from 'svelte-widgets/yaml'
import ts from 'typescript'
import type { Alias, Plugin } from 'vite'
import pkg from './package.json' with { type: 'json' }
import { render_data_markdown, slim_client_model_data } from './scripts/markdown-data.ts'

// adapter-static, then a Pagefind full-text index of every prerendered page (code blocks
// included, e.g. install commands) in build/pagefind for PageSearch in +layout.svelte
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

  preprocess: [
    // Replace readme links to docs with site-internal links
    // (which don't require browser navigation)
    {
      markup: ({ content }: { content: string }) => ({
        code: content.replaceAll(pkg.homepage as string, ``),
      }),
    },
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
          (_match, id) => {
            if (!fig_index.includes(id)) fig_index.push(id)
            return `<strong id='${id}'>${heading_anchor_html(id)}Fig. ${fig_index.length}</strong>`
          },
        )

        // Resolve references after collecting all labels, including forward references.
        code = code.replaceAll(
          /@(?<id>(?<fig>fig):(?:[a-z0-9]+-?)+)/gi, // Match case-insensitive but replace case-sensitive
          // @(f|F)ig becomes '(f|F)ig. {n}'
          (_full_str, id, fig_or_Fig) => {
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
// reassembled with _base.derived flattened beside its identity/audit metadata).
// Both embed as JSON.parse('...') (cheap V8 parse; @__PURE__ drops unused payloads).
// .jsonl goes through attach_style (#lib/fig-helpers.js) so pages import pre-styled models.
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
      const json = JSON.stringify({ ...base, models })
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

// Custom Vite plugin that watches *-schema.yml files and writes src/lib/schema/*.d.ts
function yaml_schema_to_typescript_plugin(): Plugin {
  const schema_map = {
    'dataset-schema': { type_name: `DatasetRecord`, file_name: `dataset` },
    'label-schema': { type_name: `Label`, file_name: `label` },
    'model-schema': { type_name: `ModelMetadata`, file_name: `model` },
  } as const

  async function yaml_schema_to_ts(file: string): Promise<boolean> {
    try {
      const yaml_content = fs.readFileSync(file, `utf-8`)
      const file_dir = path.dirname(file)

      const parsed_yaml = parse_yaml(yaml_content) as JSONSchema4
      const base_name = path.basename(file, `.yml`)

      const output = schema_map[base_name as keyof typeof schema_map]
      if (!output) throw new Error(`No schema output configured for ${base_name}.yml`)

      const model_metadata_ts = await json_to_ts(parsed_yaml, output.type_name, {
        // mirrors make_config()'s shared fmt options; vp fmt below has the final say
        style: { semi: false, singleQuote: true, printWidth: 90 },
        // no-redundant-type-constituents fires on `string | 'missing'` unions from
        // literal-or-string schema fields and has no oxlint autofix, so suppress it
        // file-wide (index signatures are instead rewritten to Record<> via lint --fix below)
        bannerComment: `// This file is auto-generated from ${base_name}.yml. Do not edit directly.
// oxlint-disable typescript/no-redundant-type-constituents`,
        cwd: file_dir, // Important for $ref resolution between *-schema.yml files
        unreachableDefinitions: true,
      })

      const dts_file = path.resolve(`./src/lib/schema/${output.file_name}.d.ts`)
      // Rewrite json-schema-to-typescript index signatures (`{ [k: string]: T }`)
      // into `Record<string, T>` via the consistent-indexed-object-style autofix,
      // then format in a temp directory so unchanged output never touches watched files
      const vp_cmd = path.resolve(`./node_modules/.bin/vp`)
      const temp_dir = fs.mkdtempSync(path.join(os.tmpdir(), `mbd-schema-`))
      const temp_file = path.join(temp_dir, `${output.file_name}.d.ts`)
      try {
        fs.writeFileSync(temp_file, model_metadata_ts)
        execFileSync(vp_cmd, [`lint`, `--fix`, temp_file])
        execFileSync(vp_cmd, [`fmt`, `--write`, temp_file])

        const generated_ts = fs.readFileSync(temp_file, `utf8`)
        const current_ts = fs.existsSync(dts_file)
          ? fs.readFileSync(dts_file, `utf8`)
          : null
        if (generated_ts === current_ts) return false
        fs.writeFileSync(dts_file, generated_ts)
      } finally {
        fs.rmSync(temp_dir, { recursive: true, force: true })
      }
      return true
    } catch (error) {
      console.error(`Error processing schema file ${file}:`, error)
      return false
    }
  }

  return {
    name: `yaml-schema-to-typescript`,
    // Tests consume the committed declarations; only the dev server regenerates them.
    apply: (_config, { command }) => command === `serve` && !process.env.VITEST,
    configureServer(server) {
      const schema_files = new Set(
        fs
          .readdirSync(`../tests`)
          .filter((file_name) => path.basename(file_name, `.yml`) in schema_map)
          .map((file_name) => {
            const schema_file = path.resolve(`../tests/${file_name}`)
            void yaml_schema_to_ts(schema_file)
            server.watcher.add(schema_file) // Watch each schema file for changes
            return schema_file
          }),
      )

      server.watcher.on(`change`, (changed_file) => {
        if (schema_files.has(changed_file)) void yaml_schema_to_ts(changed_file)
      })
    },
  }
}

// Out-of-package dirs ($root, $pkg) can't be # subpath imports (Node and TS reject ../
// targets), so tsconfig.json paths declares them and Vite aliases are derived from it here.
// Only this repo's compilerOptions are parsed: an own `paths` replaces (not merges with) the
// one from kit's extended $app/tsconfig, which may not exist yet before the first kit sync.
const tsconfig_path_aliases = (): Alias[] => {
  const { config } = ts.readConfigFile(`tsconfig.json`, (file) => ts.sys.readFile(file))
  const paths: Record<string, string[]> = config?.compilerOptions?.paths ?? {}
  return Object.entries(paths).map(([key, [target = ``]]) => {
    if (!key.endsWith(`/*`))
      throw new Error(`Expected only "X/*" tsconfig paths, got ${key}`)
    return { find: key.slice(0, -2), replacement: path.resolve(target.slice(0, -2)) }
  })
}

const config = make_config()
// Vite's bundle loader does not provide import.meta.resolve for the inline Svelte config.
const matterviz_dist = path.dirname(createRequire(import.meta.url).resolve(`matterviz`))
const three_compat = path.resolve(matterviz_dist, `scene/three-compat.js`)

export default {
  ...config, // shared lint/fmt/build
  define: {
    BENCHMARK_REVISION: JSON.stringify({
      commit: execFileSync(`git`, [`rev-parse`, `HEAD`], { encoding: `utf8` }).trim(),
      modified: Boolean(
        execFileSync(`git`, [`status`, `--porcelain`], {
          encoding: `utf8`,
        }).trim(),
      ),
      captured_at: new Date().toISOString(),
    }),
  },
  fmt: {
    ...config.fmt,
    ignorePatterns: [`src/routes/**/*.json`, `src/figs/**/*.json`],
  },
  lint: {
    ...config.lint,
    rules: {
      ...config.lint.rules,
      // Local imports name their file. ignorePackages would skip `#lib/*` too, so ignore what
      // isn't local instead, plus the bare `#lib` barrel and SvelteKit's generated `./$types`.
      // Resolving each import, the rule also flags `#lib/x.svelte` loading x.svelte.ts.
      // tests/import-specifiers.test.ts covers what oxlint can't see: import(), vi.mock(), .md
      'eslint-plugin-import/extensions': [
        `error`,
        `always`,
        {
          pathGroupOverrides: [`[!#.]*`, `[!#.]*/**`, `#lib`, `**/$types`].map(
            (pattern) => ({
              pattern,
              action: `ignore`,
            }),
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

  server: {
    fs: { allow: [`../..`] }, // Needed to import from $root
    port: 3000,
  },

  preview: {
    port: 3000,
  },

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
      ...tsconfig_path_aliases(),
    ],
  },
}
