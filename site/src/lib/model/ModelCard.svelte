<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import type { Label, ModelData } from '#lib/types.ts'
  import {
    cost_annotation,
    format_metric,
    get_nested_number,
    label_data_path,
    missing_metric_reason,
    training_set_link,
  } from '#lib/metrics.ts'
  import { is_finite_number } from 'matterviz/utils'
  import { ACTIVE_MODELS, successor_chain } from '#lib/models.svelte.ts'
  import { model_metric_ranks, rank_color, RANKED_METRICS } from '#lib/rankings.ts'
  import pkg from '#site/package.json'
  import { strip_html } from 'svelte-widgets/utils'
  import { Icon, Popover } from 'svelte-widgets'
  import {
    Article,
    Calendar,
    CalendarCheck,
    Database,
    Directory,
    Docs,
    Download,
    Forest,
    GitHub,
    InfoOutline,
    NeuralNetwork,
  } from 'svelte-widgets/icons'
  import { tooltip } from 'svelte-widgets/attachments'

  let {
    model,
    metrics,
    sort_by,
    title_style = ``,
  }: {
    model: ModelData
    metrics: readonly Label[]
    sort_by: string // metric label key (or `Model`) highlighted in the metrics list
    title_style?: string
  } = $props()

  let { model_name, model_key, model_params, training_sets } = $derived(model)
  let ranks = $derived(model_metric_ranks(model_key, ACTIVE_MODELS, RANKED_METRICS))

  let links = $derived([
    [model.repo, `Repo`, GitHub],
    [model.paper, `Paper`, Article],
    [model.docs, `Docs`, Docs],
    [model.checkpoint_url, `Checkpoint`, Download],
    [
      `${pkg.repository}/tree/HEAD/matbench_discovery/models/${model.dirname}`,
      `Files`,
      Directory,
    ],
  ] as const)
  let n_model_params = $derived(format_num(model_params, `.3~s`))
</script>

<h2 id={model_key} style={title_style}>
  <a href="/models/{model_key}">{model_name}</a>
  {#if model.lifecycle !== `active`}
    {const successor = $derived(successor_chain(model).at(-1))}
    <small
      title={successor ? `Replaced by ${successor.model_name}` : `Not ranked`}
      {@attach tooltip()}>
      {model.lifecycle}
    </small>
  {/if}
</h2>
<nav>
  {#each links.filter( ([href]) => href?.startsWith(`http`) ) as [href, title, link_icon] (title)}
    <a {href} target="_blank" rel="noopener">
      <Icon icon={link_icon} />
      {title}
    </a>
  {/each}
</nav>

<section class="metadata">
  <span style="grid-column: span 2">
    <Icon icon={Database} />
    Training data:
    {#each training_sets as train_set_key, idx (train_set_key)}
      {#if idx > 0}
        &nbsp;+&nbsp;
      {/if}
      {const { text, href, title } = $derived(training_set_link(train_set_key))}
      <a {href} {title} {@attach tooltip()}>{text}</a>
    {/each}
  </span>
  <span>
    <Icon icon={Calendar} />
    Added {model.dates.benchmark_added}
  </span>
  {#if model.dates.paper_published}
    <span>
      <Icon icon={CalendarCheck} />
      Published {model.dates.paper_published}
    </span>
  {/if}
  <span>
    <Icon icon={NeuralNetwork} />
    {n_model_params} params
  </span>
  {#if model.n_estimators > 1}
    <span>
      <Icon icon={Forest} />
      Ensemble of {model.n_estimators}
      <span
        title="This result used a model ensemble with {model.n_estimators} members with {n_model_params} parameters each."
        {@attach tooltip()}>
        &nbsp;<Icon icon={InfoOutline} />
      </span>
    </span>
  {/if}
</section>

<section class="metrics">
  <h3 style="margin: 0; font-weight: normal">Metrics</h3>
  <ul>
    {#each metrics as metric (metric.key)}
      {const { key, label, unit, description } = $derived(metric)}
      <!-- resolve by the label's own data path so any metric works (symmetry metrics
      live under metrics.geo_opt.symprec=..., which a hardcoded section merge would miss) -->
      {const value = $derived(get_nested_number(model, label_data_path(metric)))}
      {const has_value = $derived(is_finite_number(value))}
      {const rank_entry = $derived(ranks.find((entry) => entry.metric.key === key))}
      {const cost = $derived(has_value ? cost_annotation(model, metric) : undefined)}
      <li class={{ active: sort_by === key }}>
        <span class="metric-label">{@html label}</span>
        <!-- only this icon opens the explanation, so hovering the row text stays quiet -->
        <Popover
          trigger_mode="hover"
          trap_focus={false}
          aria-label="Metric description"
          style="font-size: 0.7em">
          {#snippet trigger(trigger_props)}
            <button
              type="button"
              class="metric-info"
              aria-label="About {strip_html(label)}"
              {...trigger_props}>
              <Icon icon={InfoOutline} />
            </button>
          {/snippet}
          {#if has_value}
            {@html description}
            {#if cost}<br />{cost}{/if}
          {:else}
            {missing_metric_reason(model, metric)}
          {/if}
        </Popover>
        <strong style="margin-left: auto">
          {#if !is_finite_number(value)}
            n/a
          {:else}
            {format_metric(value, metric)}
            {#if unit !== `s`}<small>{unit ?? ``}</small>{/if}
          {/if}
        </strong>
        {#if has_value && rank_entry}
          <a
            class="metric-rank"
            href={rank_entry.metric.rank_href}
            aria-label="{strip_html(
              label,
            )}: rank {rank_entry.rank} of {rank_entry.n_models}">
            <b style:color={rank_color(rank_entry.rank, rank_entry.n_models)}>
              #{rank_entry.rank}
            </b><span>/{rank_entry.n_models}</span>
          </a>
        {/if}
      </li>
    {/each}
  </ul>
</section>

<style>
  h2 {
    margin: 8pt 0 0;
    text-align: center;
    border-radius: 5pt;
  }
  h2 a {
    color: inherit;
    overflow-wrap: anywhere;
  }
  h2 small {
    vertical-align: middle;
    border: 1px solid;
    border-radius: 3pt;
    padding: 0 3pt;
    font-size: 0.5em;
    font-weight: normal;
  }
  nav {
    font-weight: 250;
    display: flex;
    gap: 5pt 1em;
    flex-wrap: balance;
    place-content: center;
  }
  nav > a {
    display: inline-flex;
    gap: 6pt;
    place-items: center;
  }
  section.metadata {
    display: grid;
    gap: 9pt 5pt;
    grid-template-columns: repeat(2, minmax(0, 1fr));
    font-size: 0.95em;
    align-content: center;
  }
  small {
    font-weight: 100;
    font-size: 8pt;
  }
  section.metrics > ul {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(min(100%, 11em), 1fr));
    gap: 3pt 1em;
    list-style: none;
    padding: 0;
  }
  section.metrics > ul > li {
    font-weight: lighter;
    display: flex;
    align-items: baseline;
    gap: 3pt;
  }
  section.metrics > ul > li :is(.metric-label, strong) {
    padding: 0 4pt;
    border-radius: 3pt;
  }
  button.metric-info {
    display: inline-flex;
    align-self: center;
    translate: 0 0.12em; /* center on the x-height, not cap height: optically level */
    margin-left: -2pt; /* label padding 4pt + li gap 3pt is too far from the label */
    padding: 0;
    font-size: 0.8em;
    color: inherit;
    background: none;
    cursor: pointer;
    opacity: 0.6;
    &:is(:hover, :focus-visible) {
      opacity: 1;
      background: none;
    }
  }
  section.metrics > ul > li.active .metric-label {
    font-weight: bold;
  }
  .metric-rank {
    font-size: 0.75em;
    white-space: nowrap;
    color: var(--text-secondary);
  }
  /* keep long unbroken words from widening the ModelCard container */
  :is(section, nav) {
    word-break: break-word;
  }
</style>
