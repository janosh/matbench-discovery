import pkg from '#site/package.json'

export const prerender = true

// Not a page: loading the site's layout and scripts first would only delay the redirect.
// Static hosting cannot see URL fragments, so the browser resolves old dataset anchors.
const html = `<!doctype html>
<html lang="en">
  <head>
    <meta charset="utf-8" />
    <title>Data • ${pkg.title}</title>
    <link rel="canonical" href="${pkg.homepage}/benchmarks" />
    <script>
      const destinations = new Map([
        ['wbm', '/benchmarks/discovery#test-set'],
        ['phonondb', '/benchmarks/phonons#test-set'],
        ['dynamat', '/benchmarks/md#test-set'],
        ['diatomics', '/benchmarks/diatomics#test-set'],
        ['training-data', '/data/sets'],
      ])
      const { hash, origin, search } = location
      const anchor = hash.slice(1).replace(/-title$/, '')
      const target = new URL(destinations.get(anchor) ?? '/benchmarks' + hash, origin)
      target.search = search
      location.replace(target.href)
    </script>
  </head>
  <body>
    Benchmark data is now part of <a href="/benchmarks">Benchmarks</a>.
  </body>
</html>`
// the prerenderer writes data.html only for this exact type
export const GET = () => new Response(html, { headers: { 'Content-Type': `text/html` } })
