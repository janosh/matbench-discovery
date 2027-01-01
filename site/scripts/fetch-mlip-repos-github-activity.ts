// Auto-generates mlip-github-activity.json from matbench_discovery/models/*/*.yml (active models only).
// Fails on any unreadable YAML, corrupt cache or GitHub API error instead of
// silently publishing stale or partial data.
// Usage: vp run fetch:github-activity [--force-refresh]
// Set GITHUB_TOKEN env var to avoid rate limits
import { parse_yaml } from 'svelte-widgets/yaml'
import { glob, mkdir, readFile, stat, writeFile } from 'node:fs/promises'
import { join } from 'node:path'
import process from 'node:process'
import { setTimeout as sleep } from 'node:timers/promises'
import type { GitHubActivityData as RepoData } from '../src/lib/types.ts'

const site_root = join(import.meta.dirname, `..`)
const cache_dir = join(site_root, `.cache`)
const output_file = join(site_root, `src/routes/models/mlip-github-activity.json`)
const models_dir = join(site_root, `../matbench_discovery/models`)

const CACHE_TTL_MS = 24 * 60 * 60 * 1000 // 24 hours
const force_refresh = process.argv.includes(`--force-refresh`)

type ModelInfo = Pick<RepoData, `name` | `model_key` | `repo`>
type ModelYaml = Record<`model_name` | `model_key` | `lifecycle`, string> & {
  repo: string | null
}

// one entry per GitHub repo of an active model, named after the first model using it
const load_repos_from_models = async (): Promise<ModelInfo[]> => {
  const repos_map = new Map<string, ModelInfo>()
  const yml_paths = await Array.fromAsync(glob(`*/*.yml`, { cwd: models_dir }))
  for (const yml_path of yml_paths.toSorted()) {
    let data: ModelYaml
    try {
      data = parse_yaml(await readFile(join(models_dir, yml_path), `utf-8`)) as ModelYaml
    } catch (error) {
      throw new Error(`Failed to parse ${yml_path}`, { cause: error })
    }
    if (data.lifecycle !== `active`) continue

    const repo = /github\.com\/(?<repo>[^/]+\/[^/]+)/
      .exec(data.repo ?? ``)
      ?.groups?.repo.replace(/\.git$/, ``)
    if (!repo || repos_map.has(repo)) continue
    const { model_name, model_key } = data
    repos_map.set(repo, { name: model_name.split(`-`)[0], model_key, repo })
  }
  return [...repos_map.values()]
}

const get_cached = async (cache_file: string): Promise<RepoData | null> => {
  if (force_refresh) return null
  try {
    if (Date.now() - (await stat(cache_file)).mtimeMs > CACHE_TTL_MS) return null
  } catch (error) {
    // only a missing file is an expected miss; other fs errors must surface
    if (error instanceof Error && `code` in error && error.code === `ENOENT`) return null
    throw error
  }
  const cached = JSON.parse(await readFile(cache_file, `utf-8`)) as Partial<RepoData>
  if (!cached.name || !cached.repo || cached.stars === undefined) {
    throw new Error(`Corrupt GitHub stats cache ${cache_file}, delete it to refetch`)
  }
  return cached as RepoData
}

const headers: Record<string, string> = { Accept: `application/vnd.github+json` }
if (process.env.GITHUB_TOKEN) headers.Authorization = `Bearer ${process.env.GITHUB_TOKEN}`

const fetch_github = async (path: string) => {
  const res = await fetch(`https://api.github.com/repos/${path}`, { headers })
  if (!res.ok) throw new Error(`${path}: ${res.status} ${res.statusText}`)
  return res
}

// total count from the Link header's last page, or the length of an unpaginated list
const fetch_count = async (path: string): Promise<number> => {
  const res = await fetch_github(path)
  const last_page = /page=(?<page>\d+)>; rel="last"/.exec(res.headers.get(`Link`) ?? ``)
  return last_page?.groups
    ? Number(last_page.groups.page)
    : ((await res.json()) as unknown[]).length
}

const get_github_stats = async (model_info: ModelInfo): Promise<RepoData> => {
  const { repo } = model_info
  const cache_file = join(cache_dir, `${repo.replace(`/`, `_`)}.json`)
  const cached = await get_cached(cache_file)
  if (cached) {
    console.info(`✓ ${repo} (cached)`)
    return { ...cached, ...model_info } // the model's key or name may have changed
  }

  const { stargazers_count: stars, forks_count: forks } = (await (
    await fetch_github(repo)
  ).json()) as { stargazers_count: number; forks_count: number }
  const year_ago = new Date()
  year_ago.setFullYear(year_ago.getFullYear() - 1)
  const commits_last_year = await fetch_count(
    `${repo}/commits?since=${year_ago.toISOString()}&per_page=1`,
  )
  const contributors = await fetch_count(`${repo}/contributors?per_page=1&anon=true`)
  const data = { ...model_info, stars, forks, commits_last_year, contributors }

  await mkdir(cache_dir, { recursive: true })
  await writeFile(cache_file, JSON.stringify(data))
  console.info(
    `✓ ${repo}: ${stars}★ ${forks}f ${commits_last_year}c ${contributors}contrib`,
  )
  await sleep(300)
  return data
}

const results: RepoData[] = []
for (const model_info of await load_repos_from_models()) {
  results.push(await get_github_stats(model_info))
}
await writeFile(output_file, `${JSON.stringify(results, null, 2)}\n`)
console.info(`Saved ${results.length} repos`)
