<script lang="ts">
  import { Icon } from 'svelte-widgets'
  import { format_num } from 'svelte-widgets/format'
  import { Reset } from 'svelte-widgets/icons'
  import InfoIcon from '#lib/InfoIcon.svelte'
  import { CPS_CONFIG, DEFAULT_CPS_CONFIG } from '#lib/combined-scores.svelte.ts'
  import { ALL_METRICS } from '#lib/labels.ts'
  import type { Label } from '#lib/types.ts'
  import { strip_html } from 'svelte-widgets/utils'
  import { tooltip } from 'svelte-widgets/attachments'

  type WeightsConfig = Record<string, Label & { weight: number }>
  let {
    config = CPS_CONFIG,
    default_config = DEFAULT_CPS_CONFIG,
    title_label = ALL_METRICS.CPS,
  }: {
    config?: WeightsConfig
    default_config?: WeightsConfig
    title_label?: Label
  } = $props()

  // a label can't wrap the info button (only its own control), so it targets its input by id
  const uid = $props.id()
  const entries = $derived(Object.entries(config))
  const is_default = $derived(
    entries.every(([key, metric]) => metric.weight === default_config[key].weight),
  )
  const percentage = (weight: number) => format_num(weight * 100, `.1~f`)

  function change_weight(key: string, input: HTMLInputElement) {
    const value = input.valueAsNumber
    if (Number.isFinite(value) && value >= 0 && value <= 100) {
      const others = entries.filter(([other_key]) => other_key !== key)
      const total = others.reduce((sum, [, metric]) => sum + metric.weight, 0)
      config[key].weight = value / 100
      // A sole active component has no remaining proportions; split the rest equally.
      for (const [, metric] of others)
        metric.weight =
          (1 - value / 100) * (total > 0 ? metric.weight / total : 1 / others.length)
    }
    // Restore blank/invalid edits, including when the reactive value did not change.
    input.value = percentage(config[key].weight)
  }

  function reset_weights() {
    for (const [key, metric] of entries) metric.weight = default_config[key].weight
  }
</script>

<div
  class="score-weights"
  role="group"
  aria-label="{strip_html(title_label.label)} weights"
>
  <div class="heading">
    <strong class="with-info">
      <span>{@html title_label.label} weights</span>
      {#if title_label.description}
        <InfoIcon
          text={title_label.description}
          label="About {strip_html(title_label.label)}"
        />
      {/if}
    </strong>
    {#if !is_default}
      <button
        type="button"
        title="Reset {strip_html(title_label.label)} weights"
        aria-label="Reset {strip_html(title_label.label)} weights"
        onclick={reset_weights}
        {@attach tooltip()}
      >
        <Icon icon={Reset} />
      </button>
    {/if}
  </div>
  <div class="inputs">
    {#each entries as [key, metric] (key)}
      <div class="chip">
        <span class="with-info">
          <label for="{uid}-{key}">{@html metric.label}</label>
          {#if metric.description}
            <InfoIcon
              text={metric.description}
              label="About {strip_html(metric.label)}"
            />
          {/if}
        </span>
        <span class="value">
          <input
            id="{uid}-{key}"
            type="number"
            min="0"
            max="100"
            step="any"
            aria-label="{strip_html(metric.label)} weight (%)"
            value={percentage(metric.weight)}
            onchange={(event) => change_weight(key, event.currentTarget)}
          />
          <span aria-hidden="true">%</span>
        </span>
      </div>
    {/each}
  </div>
  <small>Other weights adjust proportionally.</small>
</div>

<style>
  .score-weights {
    width: fit-content;
    max-width: 100%;
    margin: 1em auto;
    font-size: 0.9rem;
  }
  .heading {
    display: flex;
    align-items: center;
    justify-content: space-between;
    margin-bottom: 0.5em;
    button {
      display: flex;
      background: none;
      color: var(--link-color);
      padding: 0 0.2em;
      font: inherit;
    }
  }
  .with-info {
    display: inline-flex;
    align-items: center;
    gap: 0.3em;
  }
  .inputs {
    display: flex;
    flex-wrap: wrap;
    gap: 0.4em;
  }
  .chip {
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 0.6em;
    border: 1px solid var(--border);
    border-radius: 5px;
    padding: 0.1em 0.45em;
    line-height: 1.3;
    &:has(input:focus-visible) {
      outline: 2px solid var(--link-color);
      outline-offset: 1px;
    }
  }
  .value {
    display: flex;
    align-items: baseline;
    color: var(--text-color-muted);
  }
  input {
    field-sizing: content;
    min-width: 2ch;
    padding: 0;
    border: 0;
    outline: none;
    background: transparent;
    color: var(--text-color);
    font: inherit;
    font-variant-numeric: tabular-nums;
    text-align: right;
    appearance: textfield;
    &::-webkit-inner-spin-button,
    &::-webkit-outer-spin-button {
      appearance: none;
      margin: 0;
    }
  }
  small {
    display: block;
    margin-top: 0.5em;
    color: var(--text-color-muted);
    font-size: 0.85em;
  }
</style>
