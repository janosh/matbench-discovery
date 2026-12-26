<script lang="ts">
  // Prerenders its content like any other, but leaves that HTML inert until it nears the
  // viewport or, with `on_hover`, until the first hover. Only then does it replace it with the
  // live component, so a page's startup doesn't have to hydrate everything at once.
  import { createRawSnippet, onMount, tick, type Snippet } from 'svelte'
  import { in_view } from 'svelte-widgets/attachments'

  let { children, on_hover = false }: { children: Snippet; on_hover?: boolean } = $props()
  let live = $state(import.meta.env.SSR)
  let box: Element

  // When hydrating, Svelte passes `setup` the prerendered element instead of calling `render`
  const prerendered = createRawSnippet(() => ({
    render: () => `<div></div>`,
    setup: (element) => {
      box = element
    },
  }))

  onMount(() => {
    const start = async () => {
      // hand keyboard focus on from the prerendered nodes to those replacing them
      const focusable = () => [
        ...box.querySelectorAll<HTMLElement>(
          `a, button, input, select, textarea, summary, [tabindex]`,
        ),
      ]
      const focused_idx = focusable().indexOf(document.activeElement as HTMLElement)
      live = true
      if (focused_idx === -1) return
      await tick()
      focusable()[focused_idx]?.focus({ preventScroll: true })
    }
    const begin = () => void start()
    // client-side navigation brings no prerendered HTML
    if (!box.hasChildNodes()) return begin()
    // replacing the content under a finger would swallow its tap
    if (on_hover && matchMedia(`(hover: hover)`).matches) {
      box.addEventListener(`pointerover`, begin, { once: true })
      return undefined
    }
    // the prerendered HTML doesn't reflect query params such as selected models
    if (location.search) return begin()
    return in_view(begin, { once: true, root_margin: `100% 0px` })(box)
  })
</script>

{#snippet content()}<div bind:this={box}>{@render children()}</div>{/snippet}
{@render (live ? content : prerendered)()}
