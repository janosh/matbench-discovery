import changelog from '$root/changelog.md?raw'
import { assert_ok, create_markdown } from 'svelte-widgets/markdown'

export const load = async () => ({
  changelog: assert_ok(
    await create_markdown().render(changelog, {
      filename: `changelog.md`,
    }),
  ),
})
