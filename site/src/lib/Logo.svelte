<script lang="ts" module>
  import { is_dark } from '#lib/labels.ts'
  import { SvelteMap } from 'svelte/reactivity'

  // Dark logos invert in dark mode. Measured once per src by the browser: decode() also
  // waits for SVGs Firefox reports with naturalWidth 0, and a fixed square canvas doesn't
  // depend on the intrinsic size
  const dark_logos = new SvelteMap<string, boolean>()
  const classify = (src: string) => {
    if (dark_logos.has(src)) return
    dark_logos.set(src, false)
    const img = new Image()
    img.src = src
    img.decode().then(
      () => {
        const ctx = new OffscreenCanvas(64, 64).getContext(`2d`)
        if (!ctx) return
        ctx.drawImage(img, 0, 0, 64, 64)
        dark_logos.set(src, is_dark(ctx.getImageData(0, 0, 64, 64).data))
      },
      () => {}, // a broken logo shows its alt text, nothing to classify
    )
  }
</script>

<script lang="ts">
  import type { OrgLogo } from '#lib/types.ts'
  import { Icon } from 'svelte-widgets'

  // Suppress native titles when a parent supplies a richer tooltip.
  let { logo, show_title = true }: { logo: OrgLogo; show_title?: boolean } = $props()

  $effect(() => {
    if (logo.src) classify(logo.src)
  })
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
    class={[`org-logo`, dark_logos.get(logo.src) && `dark`]}
  />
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
