declare const BENCHMARK_REVISION: {
  commit: string
  modified: boolean
  captured_at: string
}

interface ImportMetaEnv {
  readonly VITE_ENERGY_PARITY_ASSET_BASE_URL?: string
  readonly VITE_KAPPA_PARITY_ASSET_BASE_URL?: string
}

declare module '*.md' {
  import type { Component } from 'svelte'
  const component: Component
  export default component
}

declare module '*.json.gz' {
  // data-only payloads, decompressed at build time by the json_payload plugin in
  // vite.config.ts. Figure payloads are typed in src/figs/payloads.d.ts.
  const data: unknown
  export default data
}

declare module '#lib/diatomics-dft.json.gz' {
  // VASP homonuclear references: functional -> formula -> curve on its own distance grid
  type Curve = { distances: number[]; energies: number[]; forces: number[][][] }
  type Spin = { magmoms: ([number, number] | null)[]; spin_candidates: (string | null)[] }
  const data: Record<string, Record<string, Curve & Spin>>
  export default data
}

declare module '*.jsonl' {
  // line-delimited multi-model figure payloads, reassembled at build time by the
  // json_payload plugin in vite.config.ts, typed per payload in src/figs/payloads.d.ts
  const data: unknown
  export default data
}

declare module '*package.json' {
  const pkg: Record<string, unknown>
  export default pkg
}

declare module '*/datasets.yml' {
  import type { Dataset } from '#lib/types.ts'
  const data: Record<string, Dataset>
  export default data
}

declare module '*data-files.yml' {
  export interface DataFile {
    url: string
    path: string
    description: string
    html?: string // Rendered from description during the YAML build transform
    figshare?: string
    md5?: string
  }
  // Index signature allows DataFile entries, _links is the only string metadata field
  // Code filters keys starting with '_' when iterating over file entries
  interface DataFiles {
    [K: string]: DataFile | string
    _links: string
    mp_trj_original: DataFile
  }
  const data_files: DataFiles
  export default data_files
}

declare module '*modeling-tasks.yml' {
  export interface SubTask {
    label: string
    description: string
  }

  export interface ModelingTask {
    label: string
    description: string
    subtasks?: Record<string, SubTask>
  }

  interface ModelingTasks {
    [key: string]: ModelingTask
    geo_opt: ModelingTask
    discovery: ModelingTask
    phonons: ModelingTask
    diatomics: ModelingTask
    md: ModelingTask
  }
  const tasks: ModelingTasks
  export default tasks
}

declare module '*mlip-github-activity.json' {
  import type { GitHubActivityData } from '#lib/types.ts'
  const data: GitHubActivityData[]
  export default data
}
