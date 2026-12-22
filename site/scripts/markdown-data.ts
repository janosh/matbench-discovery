import { assert_ok, create_markdown } from 'svelte-widgets/markdown'

const engine = create_markdown({ raw_html: `omit`, frontmatter: false })
// model YAMLs, skipping _-prefixed (template/shared) dirs and files
const MODEL_YAML = /\/models\/[^_][^/]*\/[^_][^/]*\.yml$/u

const record = (value: unknown, context: string): Record<string, unknown> => {
  if (!value || typeof value !== `object` || Array.isArray(value))
    throw new TypeError(`${context}: expected a mapping`)
  return value as Record<string, unknown>
}

async function render_text(value: unknown, context: string, suffix = ``) {
  if (typeof value !== `string`)
    throw new TypeError(`${context}: expected Markdown text, received ${typeof value}`)
  return assert_ok(await engine.render(value + suffix, { filename: context }))
}

// Enrich YAML data during Vite transforms, keeping parsing and mutation out of client modules.
export async function render_data_markdown(
  data: unknown,
  filename: string,
): Promise<unknown> {
  const file = filename.replaceAll(`\\`, `/`)
  const datasets = file.endsWith(`/matbench_discovery/datasets.yml`)
  const data_files = file.endsWith(`/matbench_discovery/data-files.yml`)
  const model = MODEL_YAML.test(file)
  if (!datasets && !data_files && !model) return data
  const entries = record(data, filename)

  if (model) {
    if (entries.notes === undefined) return data
    const notes = record(entries.notes, `${filename}: notes`)
    const html = record((notes.html ??= {}), `${filename}: notes.html`)
    for (const [key, note] of Object.entries(notes)) {
      if (typeof note !== `string` || Object.hasOwn(html, key)) continue
      const rendered = await render_text(note, `${filename}: notes.${key}`)
      if (rendered)
        Object.defineProperty(html, key, {
          value: rendered,
          enumerable: true,
          configurable: true,
          writable: true,
        })
    }
    return data
  }

  let references = ``
  if (data_files) {
    const { _links: links } = entries
    if (typeof links !== `string`)
      throw new TypeError(`${filename}: _links must be a string`)
    references = `\n\n${links}`
  }
  for (const [key, value] of Object.entries(entries)) {
    if (data_files && key.startsWith(`_`)) continue
    const entry = record(value, `${filename}: ${key}`)
    entry[datasets ? `description_html` : `html`] = await render_text(
      entry.description,
      `${filename}: ${key}.description`,
      references,
    )
    if (datasets) {
      entry.slug = key.toLowerCase().replaceAll(/[\s_]+/g, `-`)
      if (entry.notes) {
        const notes = record(entry.notes, `${filename}: ${key}.notes`)
        entry.notes_html = Object.fromEntries(
          await Promise.all(
            Object.entries(notes).map(async ([title, note]) => [
              title,
              await render_text(note, `${filename}: ${key}.notes.${title}`),
            ]),
          ),
        )
      }
    }
  }
  return data
}

// Model YAML fields only the model detail page shows (it receives them from its
// server load). Dropping them from client bundles keeps the eagerly globbed model
// metadata, which every page loads, small.
const SERVER_ONLY_MODEL_KEYS = new Set([`notes`, `environment`, `trained_by`])

// Pages link prediction files by URL and size. Only server loads open and verify the
// local copy that `name` and `md5` identify.
function slim_file_refs(value: unknown): unknown {
  if (Array.isArray(value)) return value.map(slim_file_refs)
  if (!value || typeof value !== `object` || value instanceof Date) return value
  const is_file_ref = Object.hasOwn(value, `md5`)
  return Object.fromEntries(
    Object.entries(value)
      .filter(([key]) => !is_file_ref || (key !== `md5` && key !== `name`))
      .map(([key, entry]) => [key, slim_file_refs(entry)]),
  )
}

// Client-bundle variant of a model YAML (SSR keeps the full data)
export function slim_client_model_data(data: unknown, filename: string): unknown {
  if (!MODEL_YAML.test(filename.replaceAll(`\\`, `/`))) return data
  const kept = Object.entries(record(data, filename)).filter(
    ([key]) => !SERVER_ONLY_MODEL_KEYS.has(key),
  )
  return slim_file_refs(Object.fromEntries(kept))
}
