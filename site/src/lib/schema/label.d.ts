// This file is auto-generated from label-schema.yml. Do not edit directly.
// oxlint-disable typescript/no-redundant-type-constituents

/**
 * This interface was referenced by `Label`'s JSON-Schema
 * via the `definition` "http_url".
 */
export type HttpUrl = string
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
 * This interface was referenced by `Label`'s JSON-Schema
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
 * This interface was referenced by `Label`'s JSON-Schema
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

export type Label = Record<string, unknown>
/**
 * This interface was referenced by `Label`'s JSON-Schema
 * via the `definition` "Label".
 */
export interface Label1 {
  /**
   * Unique identifier for the metric
   */
  key: string
  /**
   * Model-data field name when it differs from key (e.g. columns whose row key must be unique while reading a shared YAML field name like run_time_sec)
   */
  property?: string
  /**
   * Short label for the metric
   */
  short?: string
  /**
   * Full label for the metric
   */
  label: string
  /**
   * Group header label
   */
  group?: string
  /**
   * Description of the metric
   */
  description?: string
  /**
   * Path to the metric in the model metadata
   */
  path?: string
  /**
   * Unit of the metric
   */
  unit?: string
  /**
   * Range of possible values for the metric
   *
   * @minItems 2
   * @maxItems 2
   */
  range?: [number, number]
  /**
   * Whether the metric is visible
   */
  visible?: boolean
  /**
   * d3-format string
   */
  format?: string
  /**
   * Table edge the column stays pinned to while scrolling sideways
   */
  pin?: 'left' | 'right'
  /**
   * Whether the metric is sortable
   */
  sortable?: boolean
  /**
   * Sort direction: higher is better, lower is better, or null for no sorting
   */
  better?: 'higher' | 'lower' | null
  /**
   * CSS string for cell style
   */
  cell_style?: string
  /**
   * CSS string for cell style
   */
  style?: string
  /**
   * Symprec value for the metric
   */
  symprec?: string
  /**
   * Scale type for the metric
   */
  scale_type?: 'log' | 'linear'
}
/**
 * This interface was referenced by `Label`'s JSON-Schema
 * via the `definition` "DiscoveryMetricsLabels".
 */
export interface DiscoveryMetricsLabels {
  Accuracy: Label1
  F1: Label1
  DAF: Label1
  Precision: Label1
  Recall: Label1
  MAE: Label1
  R2: Label1
  RMSE: Label1
}
/**
 * This interface was referenced by `Label`'s JSON-Schema
 * via the `definition` "MetadataLabels".
 */
export interface MetadataLabels {
  model_name: Label1
  training_sets: Label1
  targets: Label1
  benchmark_added: Label1
  links: Label1
  n_training_materials: Label1
  n_training_structures: Label1
  training_gpu_hours: Label1
  checkpoint_license: Label1
  code_license: Label1
  'Run Time (h)': Label1
  org: Label1
}
/**
 * This interface was referenced by `Label`'s JSON-Schema
 * via the `definition` "HyperparamLabels".
 */
export interface HyperparamLabels {
  model_params: Label1
  graph_construction_radius: Label1
  max_force: Label1
  max_steps: Label1
  struct_optimizer: Label1
  cell_filter: Label1
  displacement_distance: Label1
  batch_size: Label1
  epochs: Label1
  n_layers: Label1
  learning_rate: Label1
  max_neighbors: Label1
  n_estimators: Label1
}
/**
 * This interface was referenced by `Label`'s JSON-Schema
 * via the `definition` "GeoOptSymmetryMetricsLabels".
 */
export interface GeoOptSymmetryMetricsLabels {
  'symmetry_match_1e-2': Label1
  'symmetry_preservation_1e-2': Label1
  'symmetry_recovery_1e-2': Label1
  'symmetry_decrease_1e-2': Label1
  'symmetry_increase_1e-2': Label1
  'symmetry_match_1e-5': Label1
  'symmetry_preservation_1e-5': Label1
  'symmetry_recovery_1e-5': Label1
  'symmetry_decrease_1e-5': Label1
  'symmetry_increase_1e-5': Label1
}
/**
 * This interface was referenced by `Label`'s JSON-Schema
 * via the `definition` "MdMetricsLabels".
 */
export interface MdMetricsLabels {
  md_energy_rmse: Label1
  md_force_rmse: Label1
  md_rdf_error: Label1
  md_adf_error: Label1
  md_vdos_error: Label1
  md_pressure_mae: Label1
  md_pressure_wasserstein: Label1
  md_pressure_score: Label1
  md_pressure_error: Label1
  md_combined_score: Label1
  md_run_time_sec: Label1
  md_time_multiplier: Label1
  md_max_gpu_mem_gb: Label1
  md_max_rss_gb: Label1
}
