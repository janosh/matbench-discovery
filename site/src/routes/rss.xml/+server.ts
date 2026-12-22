import { format_num } from 'svelte-widgets/format'
import { by_benchmark_added_desc } from '#lib'
import { MODELS } from '#lib/models.svelte.ts'
import { format_train_set, model_role_from_targets } from '#lib/metrics.ts'
import type { ModelData } from '#lib/types.ts'
import pkg from '#site/package.json'
import { escape_html, strip_html } from 'svelte-widgets/utils'

export const prerender = true

// Ensure homepage URL ends with a slash for consistent path joining
const base_url = pkg.homepage.endsWith(`/`) ? pkg.homepage : `${pkg.homepage}/`

function format_model_for_rss(model: ModelData): string {
  const discovery = model.metrics?.discovery
  // same headline set as the leaderboard and CPS
  const discovery_metrics = discovery?.unique_prototypes ?? discovery?.full_test_set

  const training_set = format_train_set(model.training_sets, model)
  const clean_training_set = strip_html(training_set)

  const metrics_text = discovery_metrics
    ? Object.entries(discovery_metrics)
        .flatMap(([key, value]) =>
          typeof value === `number` ? [`${key}: ${format_num(value)}`] : [],
        )
        .join(`,<br>&nbsp;&nbsp;`)
    : `No metrics available`

  const authors_text = model.authors
    .map(({ name, affiliation }) => `${name}${affiliation ? ` (${affiliation})` : ``}`)
    .join(`, `)

  const model_role = `<p><strong>Role:</strong> ${model_role_from_targets(model.targets).label}</p>`
  const hyperparams = model.hyperparams
    ? `<p><strong>Key Hyperparams:</strong><br>&nbsp;&nbsp;${Object.entries<object>({
        ...model.hyperparams,
      })
        .flatMap(([namespace, values]) =>
          Object.entries(values).map(([key, value]) => {
            const formatted =
              value !== null && typeof value === `object`
                ? JSON.stringify(value)
                : String(value)
            return `${namespace}.${key}: ${formatted}`
          }),
        )
        .join(`,<br>&nbsp;&nbsp;`)}</p>`
    : ``
  const license_info = `<p><strong>License:</strong> ${model.license.code}</p>`
  const paper_published = model.dates.paper_published
    ? `<p><strong>Paper Published:</strong> ${model.dates.paper_published}</p>`
    : ``

  return `
    <h2>${model.model_name}</h2>
    <p><strong>Metrics:</strong><br>&nbsp;&nbsp;${metrics_text}</p>
    <p><strong>Parameters:</strong> ${format_num(model.model_params)}</p>
    ${model_role}
    <p><strong>Targets:</strong> ${model.targets}</p>
    <p><strong>Training Set:</strong> ${clean_training_set}</p>
    ${hyperparams}
    ${license_info}
    <p><strong>Date Added:</strong> ${model.dates.benchmark_added ?? `Unknown`}</p>
    ${paper_published}
    <p><strong>Authors:</strong> ${authors_text}</p>
    <p>
      <a href="${base_url}models/${model.model_key}">View model details</a>
      ${model.paper ? `| <a href="${model.paper}">Read paper</a>` : ``}
      ${model.repo ? `| <a href="${model.repo}">View code repository</a>` : ``}
    </p>
  `.trim()
}

// RSS feed of all models, newest first
export function GET() {
  const sorted_models = MODELS.toSorted(by_benchmark_added_desc)
  const headers = { 'Content-Type': `application/xml` }
  const rss_feed_url = `${base_url}rss.xml`

  const xml = `
    <rss xmlns:atom="http://www.w3.org/2005/Atom" version="2.0">
      <channel>
        <title>${escape_html(pkg.name)}</title>
        <description>${escape_html(pkg.description)}</description>
        <link>${escape_html(pkg.homepage)}</link>
        <atom:link href="${escape_html(rss_feed_url)}" rel="self" type="application/rss+xml"/>
        ${sorted_models
          .map((model) => {
            const model_url = `${base_url}models/${model.model_key}`
            return `
            <item>
              <title>${escape_html(model.model_name)}</title>
              <description><![CDATA[${format_model_for_rss(model)}]]></description>
              <link>${escape_html(model_url)}</link>
              <guid isPermaLink="true">${escape_html(model_url)}</guid>
              <pubDate>${new Date(model.dates.benchmark_added ?? 0).toUTCString()}</pubDate>
            </item>
          `
          })
          .join(``)}
      </channel>
    </rss>
  `.trim()

  return new Response(xml, { headers })
}
