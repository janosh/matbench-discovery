import type { JSONSchema4 } from 'json-schema'
import { compile as json_to_ts } from 'json-schema-to-typescript'
import { parse_yaml } from 'svelte-widgets/yaml'
import { execFileSync } from 'node:child_process'
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'

// tests/<name>.yml JSON schemas and the src/lib/schema/<file_name>.d.ts each one compiles to
export const schema_types = {
  'dataset-schema': { type_name: `DatasetRecord`, file_name: `dataset` },
  'model-schema': { type_name: `ModelMetadata`, file_name: `model` },
} as const
export type SchemaName = keyof typeof schema_types

const site_dir = path.resolve(import.meta.dirname, `..`)
export const schema_yml_path = (name: SchemaName) =>
  path.resolve(site_dir, `../tests/${name}.yml`)

// Compile tests/<name>.yml schemas to formatted TypeScript declarations and rewrite the
// src/lib/schema/*.d.ts that changed (none if dry_run). Returns the names of stale ones.
export async function sync_schema_types(names: SchemaName[], dry_run = false) {
  // Rewrite json-schema-to-typescript index signatures (`{ [k: string]: T }`) into
  // `Record<string, T>` via the consistent-indexed-object-style autofix, then format,
  // in a temp directory so unchanged output never touches watched files
  const temp_dir = fs.mkdtempSync(path.join(os.tmpdir(), `mbd-schema-`))
  const file_names = names.map((name) => `${schema_types[name].file_name}.d.ts`)
  const temp_files = file_names.map((file_name) => path.join(temp_dir, file_name))
  // Starting vp takes most of the time, so pass it all files at once. It resolves its
  // workspace from cwd, so pin it to site/ for callers anywhere
  const vp = (...args: string[]) =>
    execFileSync(
      path.resolve(site_dir, `node_modules/.bin/vp`),
      [...args, ...temp_files],
      { cwd: site_dir },
    )
  try {
    for (const [idx, name] of names.entries()) {
      const yml_path = schema_yml_path(name)
      const schema = parse_yaml(fs.readFileSync(yml_path, `utf-8`)) as JSONSchema4
      const compiled = await json_to_ts(schema, schema_types[name].type_name, {
        format: false, // vp fmt does it below
        bannerComment: `// This file is auto-generated from ${name}.yml. Do not edit directly.`,
        cwd: path.dirname(yml_path), // for $ref resolution between *-schema.yml files
        unreachableDefinitions: true,
      })
      fs.writeFileSync(temp_files[idx], compiled)
    }
    vp(`lint`, `--fix`)
    vp(`fmt`, `--write`)
    return names.filter((_name, idx) => {
      const generated = fs.readFileSync(temp_files[idx], `utf8`)
      const dts_file = path.resolve(site_dir, `src/lib/schema`, file_names[idx])
      const stale =
        !fs.existsSync(dts_file) || fs.readFileSync(dts_file, `utf8`) !== generated
      if (stale && !dry_run) fs.writeFileSync(dts_file, generated)
      return stale
    })
  } finally {
    fs.rmSync(temp_dir, { recursive: true, force: true })
  }
}

// CLI: `node scripts/schema-types.ts [--check]` rewrites stale src/lib/schema/*.d.ts,
// or with --check lists them and exits 1. Runs in plain Node: under a DOM test
// environment the $ref parser resolves cross-file refs as URLs and fails.
if (import.meta.main) {
  const check = process.argv.includes(`--check`)
  const stale = await sync_schema_types(Object.keys(schema_types) as SchemaName[], check)
  if (check && stale.length) {
    console.error(
      `Stale schema types for ${stale.map((name) => `${name}.yml`).join(`, `)} (run node scripts/schema-types.ts)`,
    )
    process.exit(1)
  }
}
