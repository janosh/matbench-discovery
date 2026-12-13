<script lang="ts">
  import { Icon } from 'svelte-widgets'
  import { InfoOutline } from 'svelte-widgets/icons'
  import { tooltip } from 'svelte-widgets/attachments'

  // the tooltip lives on this icon only, so hovering the text next to it stays quiet.
  // A real button makes it focusable for keyboard users (the tooltip opens on focus and
  // sets aria-describedby) and touch_focus opens it on tap. Safari doesn't focus buttons on
  // tap, so the click focuses it explicitly (mouse-press focus stays ignored by tooltip()).
  const { text, label }: { text: string; label: string } = $props()
</script>

<button
  type="button"
  aria-label={label}
  title={text}
  onclick={(event) => event.currentTarget.focus()}
  {@attach tooltip({ touch_focus: true })}
>
  <Icon icon={InfoOutline} />
</button>

<style>
  button {
    display: inline-flex;
    vertical-align: middle;
    padding: 0;
    font: inherit;
    color: inherit;
    background: none;
    cursor: pointer;
    &:hover {
      background: none;
    }
    & :global(svg) {
      opacity: 0.7;
    }
  }
</style>
