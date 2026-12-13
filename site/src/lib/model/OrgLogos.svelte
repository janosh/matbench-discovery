<script lang="ts">
  import type { Author, OrgLogo } from '#lib/types.ts'
  import { get_org_logo } from '#lib/labels.ts'
  import { Icon, Popover } from 'svelte-widgets'
  import { Account } from 'svelte-widgets/icons'
  import Logo from '../Logo.svelte'

  let {
    org_logos = [],
    authors,
  }: {
    org_logos?: OrgLogo[]
    authors: [Author, ...Author[]]
  } = $props()

  // Group authors by affiliation
  let entries = $derived.by(() => {
    const groups: { logo?: OrgLogo; label: string; names: string[] }[] = []
    for (const { name, affiliation } of authors) {
      const label = affiliation || `Affiliation n/a`
      let group = groups.find((grp) => grp.label === label)
      if (!group) {
        const logo = affiliation ? get_org_logo(affiliation) : undefined
        group = { logo, label, names: [] }
        groups.push(group)
      }
      if (name) group.names.push(name)
    }
    return groups
  })
</script>

<Popover
  trigger_mode="hover"
  trap_focus={false}
  placement="left"
  aria-label="Authors and affiliations"
  style="white-space: normal; overflow-wrap: anywhere"
>
  {#snippet trigger(trigger_props)}
    <span class="org-preview" role="button" tabindex="0" {...trigger_props}>
      {#each org_logos as logo (logo.name)}
        <Logo {logo} show_title={false} />
      {:else}
        <!-- no author affiliation has a logo (e.g. independent researchers) -->
        <Icon icon={Account} aria-label="Authors" />
      {/each}
    </span>
  {/snippet}
  <div style="display: flex; flex-direction: column; gap: 5px; text-align: left">
    {#each entries as { logo, label, names } (label)}
      <div>
        <div style="display: flex; align-items: center; gap: 6px; font-weight: 600">
          {#if logo}<Logo {logo} show_title={false} />{/if}
          {label}
        </div>
        {#if names.length > 0}
          <div style="opacity: 0.7; font-size: 0.9em">{names.join(`, `)}</div>
        {/if}
      </div>
    {/each}
  </div>
</Popover>

<style>
  .org-preview {
    /* block-level so the table cell centers it: inline-flex sat on the text baseline */
    display: flex;
    align-items: center;
    gap: 0.3em;
    justify-content: center;
    font-size: 1.2em;
  }
</style>
