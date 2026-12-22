// Auto-generates mlip-github-activity.json from matbench_discovery/models/*/*.yml (active models only).
// Fails on any unreadable YAML, corrupt cache or GitHub API error instead of
// silently publishing stale or partial data.
// Usage: pnpm fetch:github-activity [--force-refresh]
// Set GITHUB_TOKEN env var to avoid rate limits
import { parse_yaml } from 'svelte-widgets/yaml'
import { mkdir, readdir, readFile, stat, writeFile } from 'node:fs/promises'
import { join } from 'node:path'
import process from 'node:process'

const site_root = join(import.meta.dirname, `..`)
const project_root = join(site_root, `..`)
const cache_dir = join(site_root, `.cache`)
const output_file = join(site_root, `src/routes/models/mlip-github-activity.json`)
const models_dir = join(project_root, `matbench_discovery/models`)

const CACHE_TTL_MS = 24 * 60 * 60 * 1000 // 24 hours
const force_refresh = process.argv.includes(`--force-refresh`)

type RepoData = {
  name: string
  model_key: string
  repo: string
  stars: number
  forks: number
  commits_last_year: number
  contributors: number
}

const extract_github_repo = (url: string | null): string | null => {
  if (!url) return null
  const match = /github\.com\/(?<repo>[^/]+\/[^/]+)/.exec(url)
  return match?.groups?.repo.replace(/\.git$/, ``) ?? null
}

type ModelInfo = { name: string; model_key: string; repo: string }

const load_repos_from_models = async (): Promise<ModelInfo[]> => {
  // Map repo -> model info for active models
  const repos_map = new Map<string, ModelInfo>()

  const model_dirs = (await readdir(models_dir, { withFileTypes: true })).filter(
    (dir_entry) => dir_entry.isDirectory(),
  )
  model_dirs.sort((left_dir, right_dir) => left_dir.name.localeCompare(right_dir.name))

  for (const dir_entry of model_dirs) {
    const model_dir = join(models_dir, dir_entry.name)
    const files = await readdir(model_dir)
    const yml_files = files.filter((file) => file.endsWith(`.yml`))
    yml_files.sort((left_file, right_file) => left_file.localeCompare(right_file))

    for (const yml_file of yml_files) {
      const yml_path = join(model_dir, yml_file)
      let data: {
        model_name?: string
        model_key?: string
        repo?: string
        lifecycle?: string
      }
      try {
        data = parse_yaml(await readFile(yml_path, `utf-8`)) as typeof data
      } catch (error) {
        throw new Error(`Failed to parse ${yml_path}`, { cause: error })
      }

      if (data.lifecycle !== `active`) continue

      const repo_url = extract_github_repo(data.repo ?? null)
      if (repo_url && data.model_name && data.model_key && !repos_map.has(repo_url)) {
        // Only add if repo not already present (first active model wins)
        const label = data.model_name.split(`-`)[0] || data.model_name
        repos_map.set(repo_url, {
          name: label,
          model_key: data.model_key,
          repo: repo_url,
        })
      }
    }
  }

  return Array.from(repos_map.values())
}

// only a missing file is an expected miss; other fs errors must surface
const is_missing_file = (error: unknown): boolean =>
  error instanceof Error && `code` in error && error.code === `ENOENT`

const is_cache_fresh = async (cache_file: string): Promise<boolean> => {
  if (force_refresh) return false
  try {
    return Date.now() - (await stat(cache_file)).mtimeMs < CACHE_TTL_MS
  } catch (error) {
    if (is_missing_file(error)) return false
    throw error
  }
}

const get_cached = async (cache_file: string): Promise<RepoData | null> => {
  if (!(await is_cache_fresh(cache_file))) return null
  const cached = JSON.parse(await readFile(cache_file, `utf-8`)) as Partial<RepoData>
  if (!cached.name || !cached.repo || cached.stars === undefined) {
    throw new Error(`Corrupt GitHub stats cache ${cache_file}, delete it to refetch`)
  }
  return cached as RepoData
}

const fetch_github = async (url: string, headers: Record<string, string>) => {
  const res = await fetch(url, { headers })
  if (!res.ok) throw new Error(`${res.status} ${res.statusText}`)
  return res
}

const get_count_from_pagination = (link: string | null) => {
  const match = /page=(?<page>\d+)>; rel="last"/.exec(link ?? ``)
  return match?.groups ? Math.trunc(Number(match.groups.page)) : null
}

// total count from the Link header's last page, or the length of an unpaginated list
const count_from_response = async (res: Response): Promise<number> =>
  get_count_from_pagination(res.headers.get(`Link`)) ??
  ((await res.json()) as unknown[]).length

const get_github_stats = async (
  model_info: ModelInfo,
  token: string | null,
  cache_file: string,
): Promise<RepoData> => {
  const { name, model_key, repo } = model_info
  const cached = await get_cached(cache_file)
  if (cached) {
    // Update model_key in case it changed (cache only stores GitHub stats)
    cached.model_key = model_key
    cached.name = name
    console.info(`✓ ${repo} (cached)`)
    return cached
  }

  const headers: Record<string, string> = { Accept: `application/vnd.github+json` }
  if (token) headers.Authorization = `Bearer ${token}`

  // Fetch repo info
  const repo_res = await fetch_github(`https://api.github.com/repos/${repo}`, headers)
  const repo_data = (await repo_res.json()) as {
    stargazers_count: number
    forks_count: number
  }

  // Fetch commit count (last year)
  const year_ago = new Date()
  year_ago.setFullYear(year_ago.getFullYear() - 1)
  const commits_res = await fetch_github(
    `https://api.github.com/repos/${repo}/commits?since=${year_ago.toISOString()}&per_page=1`,
    headers,
  )
  const commits_last_year = await count_from_response(commits_res)

  // Fetch contributor count
  const contrib_res = await fetch_github(
    `https://api.github.com/repos/${repo}/contributors?per_page=1&anon=true`,
    headers,
  )
  const contributors = await count_from_response(contrib_res)
  const data: RepoData = {
    name,
    model_key,
    repo,
    stars: repo_data.stargazers_count,
    forks: repo_data.forks_count,
    commits_last_year,
    contributors,
  }

  // Cache the result
  await mkdir(cache_dir, { recursive: true })
  await writeFile(cache_file, JSON.stringify(data))
  console.info(
    `✓ ${repo}: ${data.stars}★ ${data.forks}f ${data.commits_last_year}c ${data.contributors}contrib`,
  )
  return data
}

const main = async () => {
  let existing_map = new Map<string, RepoData>()
  try {
    const data = JSON.parse(await readFile(output_file, `utf-8`)) as RepoData[]
    existing_map = new Map(data.map((entry) => [entry.repo, entry]))
  } catch (error) {
    if (!is_missing_file(error)) throw error // missing on first run: start fresh
  }

  const repos = await load_repos_from_models()
  const token = process.env.GITHUB_TOKEN ?? null
  const results: RepoData[] = []

  for (const info of repos) {
    const { repo } = info
    const existing = existing_map.get(repo)
    const cache_file = join(cache_dir, `${repo.replace(`/`, `_`)}.json`)
    const merged_existing = existing ? { ...existing, ...info } : null

    if (merged_existing && (await is_cache_fresh(cache_file))) {
      results.push(merged_existing)
      continue
    }

    results.push(await get_github_stats(info, token, cache_file))
    await new Promise((resolve) => {
      setTimeout(resolve, 300)
    })
  }

  await writeFile(output_file, `${JSON.stringify(results, null, 2)}\n`)
  console.info(`Saved ${results.length}/${repos.length} repos`)
}

main().catch((error: unknown) => {
  console.error(`Fatal:`, error)
  process.exitCode = 1
})
