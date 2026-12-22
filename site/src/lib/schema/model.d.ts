// This file is auto-generated from model-schema.yml. Do not edit directly.
// oxlint-disable typescript/no-redundant-type-constituents

export type ModelMetadata = {
  model_name: string
  model_key: string
  /**
   * Upstream package / checkpoint version label (semver, date, tag, …).
   */
  model_version: string | null
  dates: Dates
  /**
   * New submissions are pending (validated but kept off the leaderboard) until ingestion adds their site payloads and sets them active.
   */
  lifecycle: 'pending' | 'active' | 'superseded' | 'deprecated' | 'aborted'
  /**
   * model_key of the newer model replacing this one
   */
  superseded_by?: string
  /**
   * @minItems 1
   */
  authors: [Person, ...Person[]]
  trained_by?: Person[]
  repo: NullableHttpUrl
  doi: NullableHttpUrl
  paper: NullableHttpUrl
  /**
   * Model documentation / homepage URL (not the code repo).
   */
  docs?: HttpUrl | null
  pypi?: NullableHttpUrl
  pr_url: NullableHttpUrl
  checkpoint_url: NullableHttpUrl
  license: {
    /**
     * License for the model code
     */
    code:
      | 'MIT'
      | 'Apache-2.0'
      | 'CC-BY-4.0'
      | 'CC0-1.0'
      | 'CC-BY-SA-4.0'
      | 'CC-BY-NC-4.0'
      | 'CC-BY-NC-SA-4.0'
      | 'GPL-3.0'
      | 'BSD-3-Clause'
      | 'LGPL-3.0'
      | 'Meta Research'
      | 'ASL'
      | 'PolyForm-Noncommercial-1.0.0'
      | 'unreleased'
    code_url?: NullableHttpUrl
    /**
     * License for the model checkpoint
     */
    checkpoint:
      | 'MIT'
      | 'Apache-2.0'
      | 'CC-BY-4.0'
      | 'CC0-1.0'
      | 'CC-BY-SA-4.0'
      | 'CC-BY-NC-4.0'
      | 'CC-BY-NC-SA-4.0'
      | 'GPL-3.0'
      | 'BSD-3-Clause'
      | 'LGPL-3.0'
      | 'Meta Research'
      | 'ASL'
      | 'PolyForm-Noncommercial-1.0.0'
      | 'unreleased'
    checkpoint_url?: NullableHttpUrl
  }
  environment: Environment
  /**
   * Dataset keys validated against matbench_discovery/datasets.yml in registry tests.
   *
   * @minItems 1
   */
  training_sets: [string, ...string[]]
  /**
   * Optional model-size label (e.g. 10M, L, XL).
   */
  size?: string
  /**
   * Whether this checkpoint is a fine-tune of another training run.
   */
  fine_tune?: boolean
  /**
   * Evidence that benchmark test sets (their results or their materials) informed training, tuning or checkpoint selection of this model or a checkpoint it builds on. Scores on the listed tasks are flagged on leaderboards. Pending submissions must answer, with [] if none did.
   */
  test_set_informed?: TestSetEvidence[]
  hyperparams?: Hyperparams
  notes?: Notes
  model_params: number
  /**
   * Ensemble size. Omit for single models (default 1); only set when > 1.
   *
   */
  n_estimators?: number
  training_cost?: TrainingCost
  train_task: 'RP2RE' | 'RS2RE' | 'S2E' | 'S2RE' | 'S2EF' | 'S2EFS' | 'S2EFSM'
  test_task: 'IP2E' | 'IS2E' | 'IS2RE' | 'IS2RE-SR'
  /**
   * @minItems 1
   */
  architecture_types: [ArchitectureType, ...ArchitectureType[]]
  targets: TargetType
  /**
   * Training energies include MP2020 anion and +U corrections (e.g. CHGNet), so the discovery runner uses predicted energies as-is instead of correcting them again. Omit when the model predicts raw DFT energies.
   */
  mp2020_corrected_targets?: true
  metrics?: {
    phonons?: PhononMetrics
    geo_opt?: GeoOptMetrics
    discovery?: DiscoveryMetrics
    diatomics?: DiatomicsMetrics
    md?: MdMetrics
  }
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "http_url".
 */
export type HttpUrl = string
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "nullable_http_url".
 */
export type NullableHttpUrl = HttpUrl | null
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "TestSetEvidence".
 */
export type TestSetEvidence = {
  /**
   * Benchmark tasks whose test set this evidence shows informed the model.
   *
   * @minItems 1
   */
  tasks: [
    'discovery' | 'geo_opt' | 'phonons' | 'diatomics' | 'md',
    ...('discovery' | 'geo_opt' | 'phonons' | 'diatomics' | 'md')[],
  ]
  /**
   * authors = self-reported by the model authors (PR, issue or correspondence), paper = stated in a publication, code = found in training code, configs or data splits.
   */
  source: 'authors' | 'paper' | 'code'
  /**
   * One sentence on how the test set informed the model.
   */
  reason: string
  /**
   * Where the evidence can be checked, e.g. an arXiv abstract, or for authors and code a PR comment, a link pinned to a commit or a Figshare file.
   */
  url: string
  /**
   * Section, page, table, figure or equation in the paper (required for papers), or the file and lines in the code.
   */
  location?: string
  /**
   * Short verbatim excerpt the assessment rests on.
   */
  quote?: string
}
/**
 * Channels per spherical-harmonic degree, e.g. 128x0e+64x1o+32x2e.
 *
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "irreps".
 */
export type Irreps = string
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "ArchitectureType".
 */
export type ArchitectureType =
  | 'gnn'
  | 'transformer'
  | 'random_forest'
  | 'fingerprint'
  | 'bayesian_optimization'
  | 'unknown'
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "TargetType".
 */
export type TargetType =
  | 'E'
  | 'EF_G'
  | 'EF_D'
  | 'EFS_G'
  | 'EFSH_G'
  | 'EFS_D'
  | 'EFS_GM'
  | 'EFS_DM'
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "PhononMetrics".
 */
export type PhononMetrics = {
  /**
   * Exception note for a task without full results, explained in `reason`. Omit for complete tasks, whose coverage is derived from their results.
   */
  status?: 'partial' | 'not_available' | 'not_applicable' | 'pending'
  reason?: string | null
  kappa_103?: KappaMetrics
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "KappaMetrics".
 */
export type KappaMetrics = {
  pred_file?: NullableFileRef
  force_file?: NullableFileRef
  phonon_file?: NullableFileRef
  run_info_file?: NullableFileRef
  harmonic?: HarmonicRun
  cost?: Cost
  κ_SRME: number
  κ_SRE: number
  κ_SRD: number
  κ_failure_rate: number
  imaginary_mode_rate: number
  spectrum_w1: number
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "nullable_file_ref".
 */
export type NullableFileRef = FileRef | null
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "GeoOptMetrics".
 */
export type GeoOptMetrics = {
  /**
   * Exception note for a task without full results, explained in `reason`. Omit for complete tasks, whose coverage is derived from their results.
   */
  status?: 'partial' | 'not_available' | 'not_applicable' | 'pending'
  reason?: string | null
  pred_file?: NullableFileRef
  /**
   * MD5 of the relaxed structures used for both symmetry analyses.
   */
  analysis_input_md5?: string
  format_version?: 2
  index_file?: FileRef
  rmsd_auc?: number
  'symprec=1e-5'?: {
    n_sym_ops_mae: number
    symmetry_decrease: number
    symmetry_match: number
    symmetry_preservation: number | null
    symmetry_recovery: number | null
    n_symmetry_changes: number
    symmetry_increase: number
    symmetry_lateral: number
    n_structures: number
    analysis_file?: NullableFileRef
  }
  'symprec=1e-2'?: {
    n_sym_ops_mae: number
    symmetry_decrease: number
    symmetry_match: number
    symmetry_preservation: number | null
    symmetry_recovery: number | null
    n_symmetry_changes: number
    symmetry_increase: number
    symmetry_lateral: number
    n_structures: number
    analysis_file?: NullableFileRef
  }
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "DiscoveryMetrics".
 */
export type DiscoveryMetrics = {
  /**
   * Exception note for a task without full results, explained in `reason`. Omit for complete tasks, whose coverage is derived from their results.
   */
  status?: 'partial' | 'not_available' | 'not_applicable' | 'pending'
  reason?: string | null
  pred_file?: NullableFileRef
  run_info_file?: NullableFileRef
  cost?: Cost
  full_test_set?: DiscoveryMetricsSet
  unique_prototypes?: DiscoveryMetricsSet
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "DiatomicsMetrics".
 */
export type DiatomicsMetrics = {
  /**
   * Exception note for a task without full results, explained in `reason`. Omit for complete tasks, whose coverage is derived from their results.
   */
  status?: 'partial' | 'not_available' | 'not_applicable' | 'pending'
  reason?: string | null
  pred_file?: NullableFileRef
  cost?: Cost
  excluded_formula_reasons?: Record<string, string>
  tortuosity?: number
  energy_diff_flips?: number
  energy_jump?: number
  pbe_wall_dist_mae?: number
  pbe_energy_mae?: number
  pbe_bond_length_error?: number
  pbe_well_depth_error?: number
  pbe_force_mae?: number
  pbe_vib_freq_error?: number
  pbe_vib_freq_coverage?: {
    n_valid: number
    n_eligible: number
    failed_elements: string[]
    missing_elements: string[]
  }
  force_flips?: number
  force_total_variation?: number
  force_jump?: number
  force_energy_mismatch?: number
  reproducibility?: Reproducibility
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "Reproducibility".
 */
export type Reproducibility = {
  checked: string
  status: 'reproduced' | 'drifted' | 'inconclusive'
  cause?: 'protocol_change' | 'environment_change' | 'nondeterministic' | 'unknown'
  note?: string
  tolerance: 0.001
  /**
   * @minItems 1
   */
  runs: [
    {
      label: string
      file: FileRef
    },
    ...{
      label: string
      file: FileRef
    }[],
  ]
  rel_changes: Record<string, number>
  repeat_rel_change?: number
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "MdMetrics".
 */
export type MdMetrics = {
  /**
   * Exception note for a task without full results, explained in `reason`. Omit for complete tasks, whose coverage is derived from their results.
   */
  status?: 'partial' | 'not_available' | 'not_applicable' | 'pending'
  reason?: string | null
  pred_file?: NullableFileRef
  cost?: Cost
  energy_rmse?: number
  force_rmse?: number
  rdf_error?: number
  adf_error?: number
  vdos_error?: number
  pressure_mae?: number
  pressure_wasserstein?: number
  pressure_error?: number
  pressure_score?: number
  n_systems?: number
  reproducibility?: Reproducibility
}
/**
 * License type:
 * - MIT: Massachusetts Institute of Technology
 * - CC-BY-4.0: Creative Commons Attribution 4.0 International
 * - CC0-1.0: Creative Commons Zero public domain dedication
 * - CC-BY-NC-4.0: Creative Commons Attribution-NonCommercial 4.0 International
 * - CC-BY-NC-SA-4.0: Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International
 * - CC-BY-SA-4.0: Creative Commons Attribution-ShareAlike 4.0 International
 * - GPL-3.0: GNU General Public v3.0
 * - BSD-3-Clause: Berkeley Software Distribution 3-Clause
 * - LGPL-3.0: GNU Lesser General Public License v3.0
 * - ASL: Academic Software License
 * - PolyForm-Noncommercial-1.0.0: PolyForm Noncommercial License 1.0.0
 * - unreleased: No license since not released
 *
 *
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "license_enum".
 */
export type LicenseEnum =
  | 'MIT'
  | 'Apache-2.0'
  | 'CC-BY-4.0'
  | 'CC0-1.0'
  | 'CC-BY-SA-4.0'
  | 'CC-BY-NC-4.0'
  | 'CC-BY-NC-SA-4.0'
  | 'GPL-3.0'
  | 'BSD-3-Clause'
  | 'LGPL-3.0'
  | 'Meta Research'
  | 'ASL'
  | 'PolyForm-Noncommercial-1.0.0'
  | 'unreleased'

/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "Dates".
 */
export interface Dates {
  benchmark_added: string | null
  paper_published: string | null
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "person".
 */
export interface Person {
  name: string
  affiliation?: string
  email?: string
  url?: HttpUrl
  orcid?: HttpUrl
  github?: HttpUrl
  corresponding?: boolean
}
/**
 * Isolated runner / provenance environment. CALCULATORS registers its spec under the Model enum name (model_key with dashes and dots as underscores).
 *
 *
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "Environment".
 */
export interface Environment {
  /**
   * Provenance dependency specs shown on the site. Without ``project``, these are also installed via ``uv run --with``. With ``project``, the project's pyproject.toml owns install resolution and these pins are display-only (keep them aligned with that project).
   *
   * @minItems 1
   */
  dependencies: [string, ...string[]]
  /**
   * Python version pin for the isolated uv runner (e.g. '3.12'). Use 3.11 only when a dependency stack requires it (e.g. older torch wheels).
   *
   */
  python_version: string
  /**
   * Extra ``uv --find-links`` URLs for the non-project runner path. Ignored when ``project`` is set (put find-links in that project's pyproject).
   *
   */
  find_links?: HttpUrl[]
  /**
   * Extra ``uv --extra-index-url`` entries for the non-project runner path. Ignored when ``project`` is set.
   *
   */
  extra_index_urls?: HttpUrl[]
  /**
   * Optional path to a uv project whose pyproject.toml owns dependency resolution (``uv run --project … --isolated``). Use when ``--with`` cannot express needed overrides (e.g. EquFlash).
   *
   */
  project?: string | null
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "Hyperparams".
 */
export interface Hyperparams {
  evaluation?: {
    /**
     * How the WBM structures scored by the geo_opt and discovery tasks were relaxed.
     */
    geo_opt?: {
      /**
       * Geometry-optimization force convergence threshold in eV/Å.
       */
      max_force?: number
      max_steps?: number
      struct_optimizer: 'FIRE' | 'BFGS' | 'LBFGS' | 'GOQN' | 'custom'
      cell_filter?: 'FrechetCellFilter' | 'ExpCellFilter' | 'none' | null
    }
    phonons?: PhononSettings
    md?: {
      /**
       * Calculator mode of the MD runs if it differs from the other tasks.
       */
      calc_mode: string
    }
    /**
     * Floating-point precision of the calculator.
     */
    dtype?: 'float32' | 'float64'
    /**
     * Whether CUDA matrix products may use TF32 precision.
     */
    tf32?: boolean
    test_time_augmentation_points?: number
    /**
     * How predictions are combined over test-time augmentation points.
     */
    tta_aggregation?: 'min' | 'mean' | 'median'
    /**
     * How predictions are combined over ensemble members.
     */
    ensemble_aggregation?: 'min' | 'mean' | 'median'
  }
  architecture?: {
    /**
     * Graph construction cutoff radius in Å.
     */
    graph_construction_radius?: number
    /**
     * Maximum graph neighbors; null means unlimited.
     */
    max_neighbors?: number | null
    /**
     * Number of message-passing (interaction) layers.
     */
    n_layers?: number
    /**
     * Width of the node features, as a channel count or irreps (128x0e+64x1o, without e/o if the model ignores parity). A list starts with the embedding, followed by one entry per layer.
     */
    channels?: number | Irreps | [Irreps, Irreps, ...Irreps[]]
    /**
     * Highest spherical-harmonic degree of the edge directions. If the node features stop at a lower degree (Lmax in TACE, max_L in MACE), channels or upstream_config says so.
     */
    l_max?: number
    /**
     * Highest order m kept in SO(2) convolutions.
     */
    m_max?: number
    /**
     * Number of neighbor features multiplied per layer (body order minus one).
     */
    correlation_order?: number
    attention_heads?: number
    /**
     * Number and type of radial basis functions, e.g. 8 Bessel.
     */
    radial_basis?: string
    /**
     * Smooth cutoff function, e.g. Polynomial(p=6).
     */
    envelope?: string
    /**
     * Cutoff radius of three-body (angle) terms in Å.
     */
    three_body_cutoff?: number
    /**
     * Whether the model adds a ZBL short-range repulsion.
     */
    zbl?: boolean
  }
  /**
   * If the model was trained in several stages, notes.training says which one this describes.
   */
  training?: {
    /**
     * Optimizer with its settings, e.g. AdamW(weight_decay=0.001). Join several with ` + `.
     */
    optimizer?: string
    /**
     * Peak learning rate, i.e. after any warmup and before any decay.
     */
    learning_rate?: number
    /**
     * Schedule with its settings, including warmup and final learning rate, e.g. CosineWarmupLR(warmup_epochs=0.1, min_lr=1e-6). WSD is warmup-stable-decay.
     */
    learning_rate_schedule?: string
    /**
     * Global batch size, i.e. structures per batch summed over devices.
     */
    batch_size?: number
    epochs?: number
    /**
     * Number of optimizer steps.
     */
    steps?: number
    /**
     * One loss for all targets or one per target, e.g. MAE energy, L2MAE force, Huber(delta=0.01) stress. Several losses without targets mean the source doesn't say which applies to which. L2MAE is the mean L2 norm of the error vectors. Slash-separated deltas apply to bins of increasing force magnitude.
     */
    loss?: string
    loss_weights?: {
      energy?: number
      force?: number
      stress?: number
      virial?: number
      magmom?: number
      hessian?: number
      /**
       * Denoising of non-equilibrium structures.
       */
      dens?: number
    }
    /**
     * Gradient clipping threshold and whether it caps the total gradient norm or each component's value, e.g. 10 norm.
     */
    gradient_clip?: string
    /**
     * Decay of the exponential moving average of the weights.
     */
    ema_decay?: number
  }
  /**
   * Settings without a shared architecture or training key, under the names the model's own code uses.
   */
  upstream_config?: Record<string, unknown>
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "PhononSettings".
 */
export interface PhononSettings {
  protocol: 'phonondb-v1'
  displacement_distance?: number
  /**
   * @minItems 1
   * @maxItems 1
   */
  temperatures?: [300]
  struct_optimizer?: 'FIRE' | 'BFGS' | 'LBFGS' | 'GOQN'
  cell_filter?: 'FrechetCellFilter' | 'ExpCellFilter' | 'none' | null
  max_steps?: number
  max_force?: number
  symprec?: number
  relax_symprec?: number
  enforce_relax_symm?: boolean
  conductivity_broken_symm?: boolean
  is_plusminus?: true | false | 'auto'
  batch_size?: number
  max_atoms_per_batch?: number | null
  relaxation_mode?: 'single-stage' | 'two-stage' | 'none'
  save_forces?: boolean
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "Notes".
 */
export interface Notes {
  /**
   * What the model is (architecture, design, intended applications).
   */
  description?: string
  /**
   * How the checkpoint was trained (data, stages, recipe, ablations, test-set overlap).
   */
  training?: string
  /**
   * How the benchmark predictions were produced (hardware, precision, engines, reruns, missing predictions) and task-specific caveats.
   */
  evaluation?: string
  /**
   * Known model deficiencies (e.g. discontinuities, unphysical short-range behavior).
   */
  limitations?: string
  /**
   * Provenance for reproducing or verifying the submission (reproduction commands, pinned commits, checkpoint hashes, DOIs, release dates).
   */
  reproducibility?: string
  /**
   * Filled at site build time with the other keys rendered to HTML.
   */
  html?: Record<string, string>
}
/**
 * Reported training hardware/cost. Omit the whole field when unknown — do not add a placeholder reason.
 *
 *
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "TrainingCost".
 */
export interface TrainingCost {
  /**
   * @minItems 1
   */
  entries: [TrainingCostEntry, ...TrainingCostEntry[]]
  /**
   * Optional note about how cost was estimated or aggregated.
   */
  reason?: string
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "TrainingCostEntry".
 */
export interface TrainingCostEntry {
  /**
   * Accelerator / device label (e.g. NVIDIA H100).
   */
  hardware: string
  /**
   * Number of devices used.
   */
  count: number
  /**
   * Wall hours per device. Total device-hours = count × hours_per_device.
   */
  hours_per_device: number
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "FileRef".
 */
export interface FileRef {
  name: string
  url?: HttpUrl
  size?: number
  md5?: string
}
/**
 * Harmonic-only rerun supplementing the kappa_103 conductivity run.
 *
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "HarmonicRun".
 */
export interface HarmonicRun {
  phonon_file: FileRef
  force_file?: FileRef
  run_info_file: FileRef
  cost?: Cost
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "Cost".
 */
export interface Cost {
  source: 'runner' | 'salvaged' | 'author_reported' | 'estimated'
  hardware: string
  device?: 'cuda' | 'cpu' | 'gpu' | 'mps'
  dtype?: 'float64' | 'float32' | 'bfloat16' | 'float16'
  acceleration?: (
    | 'cuequivariance'
    | 'openequivariance'
    | 'torch_aot_inductor'
    | 'prophet_kernels'
    | 'tight_padding'
    | 'hyff_compiled'
  )[]
  n_shards?: number
  n_processes?: number
  run_time_sec?: number
  load_time_sec?: number
  max_rss_gb?: number
  max_gpu_mem_gb?: number
}
/**
 * This interface was referenced by `undefined`'s JSON-Schema
 * via the `definition` "DiscoveryMetricsSet".
 */
export interface DiscoveryMetricsSet {
  F1: number
  DAF: number
  Precision: number
  Recall: number
  Accuracy: number
  TP: number
  FP: number
  TN: number
  FN: number
  MAE: number
  RMSE: number
  R2: number
  missing_preds: number
}
