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
  'label-schema': { type_name: `Label`, file_name: `label` },
  'model-schema': { type_name: `ModelMetadata`, file_name: `model` },
} as const
export type SchemaName = keyof typeof schema_types

const site_dir = path.resolve(import.meta.dirname, `..`)
export const schema_yml_path = (name: SchemaName) =>
  path.resolve(site_dir, `../tests/${name}.yml`)

// Compile tests/<name>.yml to formatted TypeScript declarations and rewrite its
// src/lib/schema/*.d.ts unless up to date (or dry_run). Returns whether it was stale.
export async function sync_schema_types(name: SchemaName, dry_run = false) {
  const { type_name, file_name } = schema_types[name]
  const yml_path = schema_yml_path(name)
  const schema = parse_yaml(fs.readFileSync(yml_path, `utf-8`)) as JSONSchema4
  const compiled = await json_to_ts(schema, type_name, {
    // mirrors make_config()'s shared fmt options; vp fmt below has the final say
    style: { semi: false, singleQuote: true, printWidth: 90 },
    // no-redundant-type-constituents fires on `string | 'missing'` unions from
    // literal-or-string schema fields and has no oxlint autofix, so suppress it
    // file-wide (index signatures are instead rewritten to Record<> via lint --fix below)
    bannerComment: `// This file is auto-generated from ${name}.yml. Do not edit directly.
// oxlint-disable typescript/no-redundant-type-constituents`,
    cwd: path.dirname(yml_path), // for $ref resolution between *-schema.yml files
    unreachableDefinitions: true,
  })
  // Rewrite json-schema-to-typescript index signatures (`{ [k: string]: T }`) into
  // `Record<string, T>` via the consistent-indexed-object-style autofix, then format,
  // in a temp directory so unchanged output never touches watched files
  const vp_cmd = path.resolve(site_dir, `node_modules/.bin/vp`)
  const temp_dir = fs.mkdtempSync(path.join(os.tmpdir(), `mbd-schema-`))
  const temp_file = path.join(temp_dir, `${file_name}.d.ts`)
  try {
    fs.writeFileSync(temp_file, compiled)
    // vp resolves its workspace from cwd, so pin it to site/ for callers anywhere
    execFileSync(vp_cmd, [`lint`, `--fix`, temp_file], { cwd: site_dir })
    execFileSync(vp_cmd, [`fmt`, `--write`, temp_file], { cwd: site_dir })
    const generated = fs.readFileSync(temp_file, `utf8`)
    const dts_file = path.resolve(site_dir, `src/lib/schema/${file_name}.d.ts`)
    const stale =
      !fs.existsSync(dts_file) || fs.readFileSync(dts_file, `utf8`) !== generated
    if (stale && !dry_run) fs.writeFileSync(dts_file, generated)
    return stale
  } finally {
    fs.rmSync(temp_dir, { recursive: true, force: true })
  }
}

// CLI: `node scripts/schema-types.ts [--check]` rewrites stale src/lib/schema/*.d.ts,
// or with --check lists them and exits 1. Runs in plain Node: under a DOM test
// environment the $ref parser resolves cross-file refs as URLs and fails.
if (import.meta.main) {
  const check = process.argv.includes(`--check`)
  const stale: string[] = []
  for (const name of Object.keys(schema_types) as SchemaName[]) {
    if (await sync_schema_types(name, check)) stale.push(`${name}.yml`)
  }
  if (check && stale.length) {
    console.error(
      `Stale schema types for ${stale.join(`, `)} (run node scripts/schema-types.ts)`,
    )
    process.exit(1)
  }
}
