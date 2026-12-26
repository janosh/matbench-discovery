import LazyHydrate from '#lib/plot/LazyHydrate.svelte'
import { createRawSnippet, hydrate, tick, unmount } from 'svelte'
import { expect, it, onTestFinished, vi } from 'vite-plus/test'
import { doc_query, hold_intersections } from '../index.ts'

const controls = (state: string) =>
  `<p><b>${state}</b><button></button><select></select></p>`
const children = createRawSnippet(() => ({ render: () => controls(`live`) }))

it.each([
  // on_hover, query, has a mouse, states at once, in view and after a hover
  [`waits for the viewport`, false, ``, true, [`prerendered`, `live`, `live`]],
  [`can wait for a hover`, true, ``, true, [`prerendered`, `prerendered`, `live`]],
  [
    `waits for no hover on touch screens`,
    true,
    ``,
    false,
    [`prerendered`, `live`, `live`],
  ],
  [
    `doesn't wait if query params may change it`,
    false,
    `?a=1`,
    true,
    [`live`, `live`, `live`],
  ],
])(`%s, keeping focus`, async (_label, on_hover, query, matches, states) => {
  history.replaceState(null, ``, `/${query}`)
  vi.spyOn(globalThis, `matchMedia`).mockReturnValue({ matches } as MediaQueryList)
  const warn = vi.spyOn(console, `warn`)
  const reveal = hold_intersections()
  // take over the server's markup of the component
  document.body.innerHTML = `<!--[--><div>${controls(`prerendered`)}</div><!----><!--]-->`
  doc_query(`select`).focus()
  const focus = vi.spyOn(HTMLElement.prototype, `focus`)
  const instance = hydrate(LazyHydrate, {
    target: document.body,
    props: { children, on_hover },
  })
  onTestFinished(() => unmount(instance))
  const hover = () => doc_query(`div`).dispatchEvent(new Event(`pointerover`))
  for (const [idx, act] of [() => {}, reveal, hover].entries()) {
    act()
    await tick()
    expect(doc_query(`b`).textContent).toBe(states[idx])
  }
  await vi.waitFor(() => expect(document.activeElement).toBe(doc_query(`select`)))
  expect(focus).toHaveBeenCalledExactlyOnceWith({ preventScroll: true })
  expect(warn).not.toHaveBeenCalled()
})
