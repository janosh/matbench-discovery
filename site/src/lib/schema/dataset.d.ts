// This file is auto-generated from dataset-schema.yml. Do not edit directly.

/**
 * This interface was referenced by `DatasetRecord`'s JSON-Schema
 * via the `definition` "http_url".
 */
export type HttpUrl = string
/**
 * License type:
 * - MIT: Massachusetts Institute of Technology
 * - Apache-2.0: Apache License 2.0
 * - CC-BY-4.0: Creative Commons Attribution 4.0 International
 * - CC0-1.0: Creative Commons Zero public domain dedication
 * - CC-BY-NC-4.0: Creative Commons Attribution-NonCommercial 4.0 International
 * - CC-BY-NC-SA-4.0: Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International
 * - CC-BY-SA-4.0: Creative Commons Attribution-ShareAlike 4.0 International
 * - GPL-3.0: GNU General Public v3.0
 * - BSD-3-Clause: Berkeley Software Distribution 3-Clause
 * - LGPL-3.0: GNU Lesser General Public License v3.0
 * - Meta Research: custom license of a Meta FAIR model
 * - ASL: Academic Software License
 * - PolyForm-Noncommercial-1.0.0: PolyForm Noncommercial License 1.0.0
 * - unreleased: No license since not released
 *
 *
 * This interface was referenced by `DatasetRecord`'s JSON-Schema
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
 * Computational or experimental method used to generate the data
 *
 * This interface was referenced by `DatasetRecord`'s JSON-Schema
 * via the `definition` "method_enum".
 */
export type MethodEnum = 'DFT' | 'experiment' | 'ML' | 'GW' | 'DMFT' | 'MD'
/**
 * DFT code used for calculations
 *
 * This interface was referenced by `DatasetRecord`'s JSON-Schema
 * via the `definition` "dft_code_enum".
 */
export type DftCodeEnum =
  | 'VASP'
  | 'Quantum ESPRESSO'
  | 'CASTEP'
  | 'AbInit'
  | 'FHI-aims'
  | 'CP2K'
  | 'ORCA'
  | 'Psi4'
  | 'Various'
/**
 * Exchange-correlation functional used in DFT calculations
 *
 * This interface was referenced by `DatasetRecord`'s JSON-Schema
 * via the `definition` "functional_enum".
 */
export type FunctionalEnum =
  | 'PBE'
  | 'RPBE'
  | 'PBEsol'
  | 'PBE+U'
  | 'SCAN'
  | 'SCAN+U'
  | 'r2SCAN'
  | 'r2SCAN+U'
  | 'HSE'
  | 'HSE06'
  | 'PBE0'
  | 'wB97M-V'
  | 'wB97M-D3BJ'
  | 'wB97X'
  | 'B3LYP'
  | 'optB88-vdW'
  | 'TB-mBJ'
  | 'Various'
/**
 * Pseudopotentials used in DFT calculations
 *
 * This interface was referenced by `DatasetRecord`'s JSON-Schema
 * via the `definition` "pseudo_potentials_enum".
 */
export type PseudoPotentialsEnum = 'PBE' | 'PBE_52' | 'PBE_54' | 'PBE_64' | 'Various'

export type DatasetRecord = Record<string, Dataset>
/**
 * This interface was referenced by `DatasetRecord`'s JSON-Schema
 * via the `definition` "person".
 */
export interface Person {
  name: string
  affiliation?: string
  email?: string
  url?: HttpUrl
  orcid?: string
  github?: string
  corresponding?: boolean
}
/**
 * This interface was referenced by `DatasetRecord`'s JSON-Schema
 * via the `definition` "dataset".
 */
export interface Dataset {
  /**
   * Full name of the dataset
   */
  name: string
  /**
   * Slugified name of the dataset
   */
  slug?: string
  /**
   * Version of the dataset
   */
  version?: string
  /**
   * Detailed description of the dataset
   */
  description: string
  /**
   * HTML version of the dataset description
   */
  description_html?: string
  notes?: Record<string, string>
  notes_html?: Record<string, string>
  /**
   * Number of atomic configurations, or null when no comparable count is reported; explain counting scope in notes
   */
  n_structures: number | null
  /**
   * Number of unique materials in the dataset
   */
  n_materials?: number
  /**
   * Number of stable materials in the dataset
   */
  n_stable_materials?: number
  /**
   * Number of unique stable materials in the dataset
   */
  n_uniq_stable_materials?: number
  /**
   * How structures were generated or selected
   */
  sampling?: string
  /**
   * Documented prediction targets, which may vary across subsets
   *
   * @minItems 1
   */
  targets?: [string, ...string[]]
  /**
   * Reported element count when no explicit element list is available
   */
  n_elements?: number
  /**
   * Symbols of the chemical elements included in the dataset
   */
  elements?: string[]
  /**
   * Temperature range of structures in the dataset (e.g., '0-5000 K')
   */
  temperature_range?: string
  /**
   * Pressure range of structures in the dataset (e.g., '0-1000 GPa')
   */
  pressure_range?: string
  /**
   * Primary URL for the dataset
   */
  url: string
  /**
   * URL to download the dataset
   */
  download_url?: string
  /**
   * DOI reference for the dataset
   */
  doi: string
  /**
   * Other datasets this dataset contains or is derived from
   */
  contains?: string[]
  /**
   * Availability of the full corpus counted in this entry, independent of license restrictions
   */
  access: 'public' | 'partial' | 'unreleased'
  /**
   * Primary purpose of this dataset entry; subsets may be used for other purposes
   */
  role: 'training' | 'validation' | 'test' | 'repository'
  /**
   * Whether the dataset is a static release or dynamically updated
   */
  static?: boolean
  /**
   * Whether the dataset is allowed for compliant model submissions
   */
  compliant?: boolean
  /**
   * Benchmark tasks whose test materials this dataset contains beyond what the benchmark already handles (e.g. MPtrj's WBM prototypes are excluded by the unique-prototypes subset). Models trained on it must flag these tasks in test_set_informed.
   *
   * @minItems 1
   */
  test_overlap?: [
    'discovery' | 'geo_opt' | 'phonons' | 'diatomics' | 'md',
    ...('discovery' | 'geo_opt' | 'phonons' | 'diatomics' | 'md')[],
  ]
  /**
   * License under which the dataset is published
   */
  license:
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
   * URL to the OPTIMADE API endpoint or null if none
   */
  optimade_api?: null | HttpUrl
  /**
   * URL to the native API endpoint/documentation or null if none
   */
  native_api?: null | HttpUrl
  /**
   * People or organizations who created the dataset
   */
  created_by?: Person[]
  /**
   * Date when the dataset was created
   */
  date_created: string
  /**
   * Method(s) used to generate the data
   */
  method?: MethodEnum | MethodEnum[]
  /**
   * Parameters and methods used to generate the dataset
   */
  params?: {
    /**
     * DFT code(s) used for calculations
     */
    code?: DftCodeEnum | DftCodeEnum[]
    /**
     * Version of the DFT code used
     */
    code_version?: string
    /**
     * Exchange-correlation functional(s) used
     */
    functional?: FunctionalEnum | FunctionalEnum[]
    /**
     * Pseudopotential(s) used
     */
    pseudopotentials?: PseudoPotentialsEnum | PseudoPotentialsEnum[]
    /**
     * Plane-wave kinetic energy cutoff
     */
    energy_cutoff?: string
    /**
     * k-point sampling density with its unit
     */
    kpoint_density?: string
    /**
     * Dispersion correction added to the functional
     */
    dispersion?: string
    /**
     * Atomic orbital basis set(s)
     */
    basis?: string | string[]
  }
}
