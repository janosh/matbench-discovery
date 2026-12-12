import { execFileSync } from 'node:child_process'
import { expect, it } from 'vite-plus/test'

// Only the dev server regenerates src/lib/schema/*.d.ts, so this catches schema edits
// committed without it. Plain Node subprocess, see scripts/schema-types.ts. The thrown
// error carries the script's stderr when stale.
it(`committed schema types match their schemas`, () => {
  const script = `${import.meta.dirname}/../../scripts/schema-types.ts`
  const check = () =>
    execFileSync(process.execPath, [script, `--check`], { stdio: `pipe` })
  expect(check).not.toThrow()
}, 60_000)
