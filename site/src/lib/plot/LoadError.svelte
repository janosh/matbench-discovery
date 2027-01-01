<script lang="ts">
  import { to_error } from 'svelte-widgets/utils'
  import type { Snippet } from 'svelte'

  // What could not load, a button to recover, and the cause. Without `retry` the button
  // reloads the page, as browsers cache a failed import.
  const {
    error,
    retry = [`Reload page`, () => location.reload()],
    children,
  }: {
    error: unknown
    retry?: [label: string, action: () => void]
    children: Snippet
  } = $props()
</script>

<div class="plot-state" role="alert" style="min-height: 0">
  <p>{@render children()}</p>
  <button onclick={retry[1]}>{retry[0]}</button>
  <details>
    <summary>Asset details</summary>
    {to_error(error).message}
  </details>
</div>
