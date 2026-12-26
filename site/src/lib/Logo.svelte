<script lang="ts">
  import type { OrgLogo } from '#lib/types.ts'
  import { light_logos } from '#lib/labels.ts'
  import { Icon } from 'svelte-widgets'

  // Suppress native titles when a parent supplies a richer tooltip.
  let { logo, show_title = true }: { logo: OrgLogo; show_title?: boolean } = $props()
</script>

{#if logo.icon}
  <span title={show_title ? logo.name : undefined} class="org-logo">
    <Icon icon={logo.icon} aria-label="{logo.name} logo" />
  </span>
{:else}
  <img
    src={logo.src}
    alt="{logo.name} logo"
    title={show_title ? logo.name : undefined}
    decoding="async"
    loading="lazy"
    class={[`org-logo`, !light_logos.has(logo.src) && `dark`]} />
{/if}

<style>
  .org-logo {
    filter: grayscale(100%) brightness(var(--logo-brightness, 1));
    height: 1em;
    vertical-align: middle;
    margin: 0;
  }
  /* dark logos (incl. single-color ones drawn in currentColor, black in an <img>) vanish on a
  dark background: invert them there */
  .org-logo.dark {
    filter: grayscale(100%) invert(var(--dark-logo-invert, 0.9))
      brightness(var(--logo-brightness, 1));
  }
  :global(:root[data-theme='light']) {
    --logo-brightness: 0.5;
    --dark-logo-invert: 0;
  }
</style>
