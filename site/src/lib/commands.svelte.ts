import type { CmdAction } from 'svelte-widgets'
import { SvelteMap } from 'svelte/reactivity'

// ⌘K commands that pages and components add while mounted (the layout owns the menu)
export const command_groups = new SvelteMap<symbol, CmdAction[]>()

// Call during component init: the commands stay in the menu until the component unmounts.
// A stable key per caller keeps a group in place when its commands change (e.g. a label).
export const register_commands = (get_actions: () => CmdAction[]): void => {
  const key = Symbol(`commands`)
  $effect(() => void command_groups.set(key, get_actions()))
  $effect(() => () => void command_groups.delete(key))
}
