<script lang="ts">
  import { format_num } from 'svelte-widgets/format'
  import { goto } from '$app/navigation'
  import { ScatterPlot } from 'matterviz/plot'
  import { is_finite_number } from 'matterviz/utils'
  import type { ComponentProps } from 'svelte'
  import type { GitHubActivityData } from '#lib/types.ts'

  let {
    github_data,
    color_scale = { type: `log` },
    ...rest
  }: { github_data: GitHubActivityData[] } & ComponentProps<typeof ScatterPlot> = $props()

  const labels = {
    forks: `GitHub Forks`,
    stars: `GitHub Stars`,
    commits_last_year: `Commits Last Year`,
    contributors: `Contributors`,
  }
  const format = `,.0f`

  let repos = $derived(
    github_data.filter(({ forks, stars, commits_last_year, contributors }) =>
      [forks, stars, commits_last_year, contributors].every(is_finite_number),
    ),
  )
  let series = $derived({
    x: repos.map(({ forks }) => forks),
    y: repos.map(({ stars }) => stars),
    markers: `points` as const,
    point_style: { fill: `#4dabf7` },
    metadata: repos.map(({ name, model_key, commits_last_year, contributors }) => ({
      name,
      model_key,
      commits_last_year,
      contributors,
    })),
    // the log color scale can't show zero commits
    color_values: repos.map(({ commits_last_year }) => Math.max(1, commits_last_year)),
    size_values: repos.map(({ contributors }) => contributors),
    point_label: repos.map(({ name }) => ({
      text: name,
      font_size: `11px`,
      auto_placement: true,
    })),
  })
</script>

<div class="bleed-1400" style="margin-block: 2em">
  <ScatterPlot
    style="height: 600px"
    series={[series]}
    x_axis={{ label: labels.forks, format, range: [0, null] }}
    y_axis={{ label: labels.stars, format, range: [0, null] }}
    color_bar={{ title: labels.commits_last_year, tick_format: `~s` }}
    {color_scale}
    label_placement_config={{ max_neighbors: { count: 3, radius: 40 } }}
    point_events={{
      onclick: ({ point }) => {
        const slug = point.metadata?.model_key
        if (typeof slug === `string`) void goto(`/models/${encodeURIComponent(slug)}`)
      },
    }}
    {...rest}>
    {#snippet tooltip({ x_formatted, y_formatted, metadata })}
      {#if metadata}
        {const { name, commits_last_year, contributors } = $derived(metadata)}
        <strong>{name}</strong><br />
        {labels.forks}: {x_formatted}<br />
        {labels.stars}: {y_formatted}<br />
        {labels.commits_last_year}: {format_num(Number(commits_last_year))}<br />
        {labels.contributors}: {format_num(Number(contributors))}<br />
      {/if}
    {/snippet}
  </ScatterPlot>
</div>
