"""Enums used as keys/accessors for dicts and dataframes across Matbench Discovery."""

import functools
import keyword
import os
import re
from enum import StrEnum, auto, unique
from glob import glob
from typing import Any, Self, override

import yaml

from matbench_discovery import DEFAULT_CACHE_DIR, PKG_DIR, artifact_path
from matbench_discovery.remote.download import resolve_verified_file

# axis-label unit suffix
EV_PER_ATOM = "<span style='font-size: 0.8em; font-weight: lighter;'>(eV/atom)</span>"


class LabelEnum(StrEnum):
    """StrEnum whose members carry a pretty label."""

    def __new__(cls, val: str, label: str = "") -> Self:
        """Create a member with value ``val``."""
        member = str.__new__(cls, val)
        member._value_ = val
        member.__dict__["label"] = label
        return member

    @property
    def label(self) -> str:
        """Pretty label, read-only."""
        return self.__dict__["label"]


@unique
class Key(LabelEnum):
    """Keys used to access dataframes columns."""

    dft_energy = "uncorrected_energy", "DFT Energy"
    e_form_dft = (
        "e_form_per_atom_mp2020_corrected",
        f"DFT E<sub>form</sub> {EV_PER_ATOM}",
    )
    e_form_raw = (
        "e_form_per_atom_uncorrected",
        f"DFT raw E<sub>form</sub> {EV_PER_ATOM}",
    )
    e_form_wbm = "e_form_per_atom_wbm", f"WBM E<sub>form</sub> {EV_PER_ATOM}"
    # prediction column of model discovery CSVs
    e_form_pred = "e_form_per_atom", f"Predicted E<sub>form</sub> {EV_PER_ATOM}"
    each_true = "e_above_hull_mp2020_corrected_ppd_mp", "E<sub>MP hull dist</sub>"
    each_wbm = "e_above_hull_wbm", "E<sub>WBM hull dist</sub>"

    init_protostructure_spglib = (
        "protostructure_spglib_initial_structure",
        "Protostructure Label for Initial Structure using spglib",
    )
    protostructure_spglib = (
        "protostructure_spglib",
        "Protostructure Label for Relaxed Structure using spglib",
    )
    international_spg_name = "international_spg_name", "International space group name"
    spg_num_diff = "spg_num_diff", "Difference in space group number"
    n_sym_ops_diff = "n_sym_ops_diff", "Difference in number of symmetry operations"
    # space group changed but the number of symmetry operations did not
    symmetry_lateral = "symmetry_lateral", "Lateral symmetry change"
    structure_rmsd_vs_dft = "structure_rmsd_vs_dft", "RMSD of structure to DFT"
    rmsd_auc = "rmsd_auc", "RMSD AUC"

    # keep in sync with model-schema.yml
    missing_preds = "missing_preds", "Missing predictions"

    uniq_proto = "unique_prototype", "Unique prototype"

    # Thermal conductivity related keys
    kappa_tot_rta = (
        "kappa_tot_rta",
        "Total thermal conductivity (relaxation time approximation)",
    )
    kappa_tot_avg = "kappa_tot_avg", "Average total thermal conductivity"
    kappa_p_rta = "kappa_p_rta", "Particle-like thermal conductivity (RTA)"
    kappa_c = "kappa_c", "Thermal conductivity correction"
    mode_kappa_tot_rta = (
        "mode_kappa_tot_rta",
        "Mode-resolved total thermal conductivity (RTA)",
    )
    mode_kappa_tot_avg = (
        "mode_kappa_tot_avg",
        "Mode-resolved average thermal conductivity",
    )
    true_kappa_tot_avg = "true_kappa_tot_avg", "True average total thermal conductivity"

    # Diatomic curve metrics
    tortuosity = "tortuosity", "Tortuosity (unitless)"
    force_flips = "force_flips", "Force Flips (count)"
    energy_jump = "energy_jump", "Energy Jump (eV)"
    energy_diff_flips = "energy_diff_flips", "Energy Diff Flips (count)"
    force_total_variation = "force_total_variation", "Force Total Variation (eV/Å)"
    force_jump = "force_jump", "Force Jump (eV/Å)"
    force_energy_mismatch = "force_energy_mismatch", "Force-Energy Mismatch (eV/Å)"
    pbe_wall_dist_mae = "pbe_wall_dist_mae", "PBE Wall Distance MAE (Å)"
    pbe_energy_mae = "pbe_energy_mae", "PBE Energy MAE (eV)"
    pbe_bond_length_error = "pbe_bond_length_error", "PBE Bond Length Error (Å)"
    pbe_well_depth_error = "pbe_well_depth_error", "PBE Well Depth Error (eV)"
    pbe_force_mae = "pbe_force_mae", "PBE Force MAE (eV/Å)"
    pbe_vib_freq_error = "pbe_vib_freq_error", "PBE Vib. Freq. Error (cm⁻¹)"

    # Identity, structure and composition columns
    mat_id = "material_id", "Material ID"
    task_id = "task_id", "Task ID"
    formula = "formula", "Formula"
    n_sites = "n_sites", "Number of Sites"
    n_structures = "n_structures", "Number of Structures"
    atom_nums = "atom_nums", "Atomic Numbers"
    atomic_number = "atomic_number", "Atomic Number"
    structure = "structure", "Structure"
    init_struct = "init_struct", "Initial Structure"
    final_struct = "final_struct", "Final Structure"
    computed_structure_entry = "computed_structure_entry", "Computed Structure Entry"
    protostructure = "protostructure", "Protostructure Label"

    # Energies, forces and other DFT outputs
    form_energy = "form_energy", "Formation Energy (eV/atom)"
    formation_energy_per_atom = (
        "formation_energy_per_atom",
        "MP Formation Energy (eV/atom)",
    )
    bandgap_pbe = "bandgap_pbe", "PBE Band Gap (eV)"
    forces = "forces", "Forces (eV/Å)"
    stress = "stress", "Stress (eV/Å³)"
    stress_trace = "stress_trace", "Stress Trace (eV/Å³)"
    magmoms = "magmoms", "Magnetic Moments (μ<sub>B</sub>)"

    # Symmetry analysis
    spg_num = "spg_num", "Space Group Number"
    init_spg_num = "init_spg_num", "Initial Space Group Number"
    final_spg_num = "final_spg_num", "Final Space Group Number"
    hall_num = "hall_num", "Hall number"
    hall_symbol = "hall_symbol", "Hall symbol"
    wyckoff_symbols = "wyckoff_symbols", "Wyckoff symbols"
    n_sym_ops = "n_sym_ops", "Total number of symmetries"
    n_sym_ops_mae = (
        "n_sym_ops_mae",
        "Mean Absolute Error in Number of Symmetry Operations",
    )
    symprec = "symprec", "Symmetry Precision"
    angle_tolerance = "angle_tolerance", "Angle Tolerance"
    symmetry_match = "symmetry_match", "Symmetry Match"
    symmetry_preservation = "symmetry_preservation", "Symmetry Preservation"
    symmetry_recovery = "symmetry_recovery", "Symmetry Recovery"
    n_symmetry_changes = "n_symmetry_changes", "DFT Space Group Changes"
    symmetry_decrease = "symmetry_decrease", "Symmetry Decrease"
    symmetry_increase = "symmetry_increase", "Symmetry Increase"
    max_pair_dist = "max_pair_dist", "Maximum Pair Distance (Å)"

    # Phonons
    ph_freqs = "ph_freqs", "Phonon Frequencies (THz)"
    has_imag_ph_modes = "has_imag_ph_modes", "Has Imaginary Phonon Modes"
    mode_weights = "mode_weights", "Mode Weights"
    q_points = "q_points", "q-Points"
    sre = "sre", "Symmetric Relative Error"
    srd = "srd", "Symmetric Relative Difference"
    srme = "srme", "Symmetric Relative Mean Error"


@unique
class TestSubset(LabelEnum):
    """Which subset of the test data to use for evaluation."""

    __test__ = False  # stop pytest from thinking this is a unit test

    uniq_protos = "unique_prototypes", "Unique Structure Prototypes"
    full_test_set = "full_test_set", "Full Test Set"


MODEL_KEY_PATTERN = re.compile(r"[a-z0-9]+(?:[.-][a-z0-9]+)*")
# each model family's YAMLs, readme, envs and scripts ship inside the package so pip
# installs see the same registry as clones; prediction artifacts live in the cache dir
MODELS_DIR = f"{PKG_DIR}/models"


def _model_members() -> dict[str, tuple[auto, str, dict[str, Any]]]:
    """Map each non-aborted model YAML's enum name (its model_key with - and . as _)
    to its path relative to MODELS_DIR and its content, rejecting invalid or colliding
    keys.
    """
    members: dict[str, tuple[auto, str, dict[str, Any]]] = {}
    key_owners: dict[str, str] = {}
    for yaml_path in sorted(glob(f"{MODELS_DIR}/[!_]*/[!_]*.yml")):
        with open(yaml_path, encoding="utf-8") as file:
            # libyaml parses all model YAMLs ~8x faster than PyYAML's pure-Python loader
            metadata = yaml.load(file, Loader=yaml.CSafeLoader)
        if not isinstance(metadata, dict):
            raise TypeError(f"{yaml_path} must contain a YAML mapping")
        model_key = metadata.get("model_key")
        if not isinstance(model_key, str) or not MODEL_KEY_PATTERN.fullmatch(model_key):
            raise TypeError(f"{yaml_path} has invalid {model_key=}")
        if owner := key_owners.get(model_key):
            raise ValueError(f"{model_key=} collides in {owner} and {yaml_path}")
        key_owners[model_key] = yaml_path
        if metadata.get("lifecycle") == "aborted":
            continue
        name = model_key.replace("-", "_").replace(".", "_")
        if not name.isidentifier() or keyword.iskeyword(name) or name in members:
            raise ValueError(f"{yaml_path} has invalid or duplicate enum name {name!r}")
        rel_path = os.path.relpath(yaml_path, MODELS_DIR).replace("\\", "/")
        members[name] = auto(), rel_path, metadata
    return dict(sorted(members.items()))  # name order, as the members were written


class Model(StrEnum):
    """Registry of non-aborted model YAML files, built from MODELS_DIR at import.

    YAML ``model_key`` values determine member names. YAML metadata also provides
    lifecycle, metrics, hyperparams, package versions, links, and submission details.
    """

    def __new__(cls, val: str, rel_path: str, metadata: dict[str, Any]) -> Self:
        """Create a member identified by ``val`` and holding its YAML path relative to
        MODELS_DIR and that file's content.
        """
        # pass val to str.__new__ so the member's underlying string content is its
        # value. Without it, every member is the empty string "", so str.__eq__ and
        # str.__hash__ (inherited, not overridden) make all members compare equal and
        # hash to 0, silently collapsing any set/dict/`in` use of members.
        obj = str.__new__(cls, val)
        obj._value_ = val
        obj.__dict__.update(rel_path=rel_path, metadata=metadata)
        return obj

    @override
    def __repr__(self) -> str:
        """Model.<name>, without the default <Model.name: 'value'> noise."""
        return f"{type(self).__name__}.{self.name}"

    locals().update(_model_members())  # one member per non-aborted model YAML

    @property
    def rel_path(self) -> str:
        """YAML path relative to MODELS_DIR."""
        return self.__dict__["rel_path"]

    @functools.cached_property
    def metadata(self) -> dict[str, Any]:
        """Metadata associated with the model, as of import: pop it from the member's
        __dict__ to read a changed YAML file again.
        """
        with open(self.yaml_path, encoding="utf-8") as file:
            return yaml.load(file, Loader=yaml.CSafeLoader)  # libyaml, ~8x faster

    @property
    def label(self) -> str:
        """Pretty label associated with the model."""
        return self.metadata["model_name"]

    @property
    def key(self) -> str:
        """Key associated with the file URL."""
        return self.metadata["model_key"]

    @property
    def family(self) -> str:
        """Model family directory derived from the YAML parent path."""
        return os.path.basename(os.path.dirname(self.rel_path))

    @property
    def artifact_dir(self) -> str:
        """Per-model artifact directory ``models/<family>/<key>``, relative to the cache
        dir (see artifact_path).

        Derived from the YAML path (whose stem is the model_key, as the registry
        tests enforce) so it needs no metadata read.
        """
        return f"models/{os.path.splitext(self.rel_path)[0]}"

    @property
    def metrics(self) -> dict[str, Any]:
        """Metrics associated with the model."""
        return self.metadata.get("metrics") or {}  # bare `metrics:` loads as None

    @property
    def yaml_path(self) -> str:
        """YAML file path associated with the model."""
        return f"{MODELS_DIR}/{self.rel_path}"

    def _metric_pred_path(
        self,
        metrics_key: str,
        *,
        nested_key: str | None = None,
        file_key: str = "pred_file",
    ) -> str | None:
        """Resolve a metrics file ref to a local path, downloading when a URL is set."""
        # deferred: keeps ruamel.yaml and filelock out of every enums import
        from matbench_discovery.model_yaml import (
            file_ref_name,
            file_ref_url,
            validate_artifact_path,
        )

        section = self.metrics.get(metrics_key) or {}
        for key in nested_key.split(".") if nested_key else ():
            section = section.get(key) or {}
        pred_file = section.get(file_key) or {}
        if not (rel_path := file_ref_name(pred_file)):
            return None
        validate_artifact_path(rel_path, self.artifact_dir)
        abs_path = artifact_path(rel_path)
        return resolve_verified_file(
            abs_path,
            url=file_ref_url(pred_file),
            label=self.label,
            md5=pred_file.get("md5"),
        )

    @property
    def discovery_path(self) -> str:
        """Prediction file path associated with the model."""
        if (pred_path := self._metric_pred_path("discovery")) is None:
            raise ValueError(
                f"metrics.discovery.pred_file not found in {self.rel_path!r}"
            )
        return pred_path

    @property
    def geo_opt_path(self) -> str | None:
        """Geo-opt prediction path, downloading when a URL is present."""
        return self._metric_pred_path("geo_opt")

    @property
    def geo_opt_index_path(self) -> str | None:
        """Geo-opt index sidecar path, downloading when a URL is present."""
        return self._metric_pred_path("geo_opt", file_key="index_file")

    @property
    def geo_opt_analysis_path(self) -> str | None:
        """Paired symmetry Parquet of both precisions, downloading when a URL is set."""
        return self._metric_pred_path(
            "geo_opt", nested_key="symprec=1e-5", file_key="analysis_file"
        )

    @property
    def has_geo_opt_analysis(self) -> bool:
        """Whether the model has relaxed structures and their symmetry analysis."""
        geo = self.metrics.get("geo_opt") or {}
        analysis = geo.get("symprec=1e-5") or {}
        return bool(geo.get("pred_file") and analysis.get("analysis_file"))

    @property
    def kappa_103_path(self) -> str | None:
        """Phonon kappa_103 prediction path, downloading when a URL is present."""
        return self._metric_pred_path("phonons", nested_key="kappa_103")

    def _kappa_103_sidecar_path(self, file_key: str) -> str | None:
        """A κ run's sidecar from ``kappa_103.harmonic`` for a harmonic-only rerun,
        else from ``kappa_103``, downloading when a URL is present.
        """
        kappa_103 = (self.metrics.get("phonons") or {}).get("kappa_103") or {}
        nested_key = "kappa_103.harmonic" if kappa_103.get("harmonic") else "kappa_103"
        return self._metric_pred_path(
            "phonons", nested_key=nested_key, file_key=file_key
        )

    @property
    def kappa_103_phonon_path(self) -> str | None:
        """Harmonic phonon sidecar (FC2, band path, eigenvectors, DOS)."""
        return self._kappa_103_sidecar_path("phonon_file")

    @property
    def kappa_103_force_path(self) -> str | None:
        """FC2 and, unless the rerun was harmonic-only, FC3 force sets (HDF5)."""
        return self._kappa_103_sidecar_path("force_file")

    @property
    def md_path(self) -> str | None:
        """MD prediction path, downloading when a URL is present."""
        return self._metric_pred_path("md")

    @property
    def md_rollout_path(self) -> str | None:
        """Packed MD trajectories (tar), downloading when a URL is present."""
        return self._metric_pred_path("md", file_key="rollout_file")

    @property
    def diatomics_path(self) -> str | None:
        """Diatomics prediction path, downloading when a URL is present."""
        return self._metric_pred_path("diatomics")

    @property
    def is_active(self) -> bool:
        """Whether the model participates in current benchmark views."""
        return self.metadata["lifecycle"] == "active"

    @classmethod
    def active(cls) -> tuple[Self, ...]:
        """Active models included by default in plots, metrics, and eval scripts."""
        return tuple(model for model in cls if model.is_active)

    @classmethod
    def from_ref(cls, ref: str) -> Self:
        """Resolve an enum name or model_key, whatever its casing and punctuation."""
        if member := cls._missing_(ref):  # noqa: PLC2801 (cls(ref) raises on a miss)
            return member
        raise ValueError(f"{ref!r} not found in Model enum names or keys")

    @override
    @classmethod
    def _missing_(cls, value: object) -> Self | None:
        """Normalize casing and punctuation before matching member names, which turns
        a model_key into its name (see _model_members).

        Lets CLI arguments like --models mace-mp-0 resolve to mace_mp_0.
        """
        if not isinstance(value, str):
            return None
        name = re.sub(r"[^a-z0-9]+", "_", value.casefold()).strip("_")
        return cls.__members__.get(name)


class DataFiles(StrEnum):
    """Data-file registry whose paths and metadata come from ``data-files.yml``.

    Members are identified by their YAML key (auto() makes each value its name).
    """

    @override
    def __repr__(self) -> str:
        """DataFiles.<name>, without the default <DataFiles.name: 'value'> noise."""
        return f"{type(self).__name__}.{self.name}"

    all_mp_tasks = auto()
    mp_computed_structure_entries = auto()
    mp_elemental_ref_entries = auto()
    mp_energies = auto()
    mp_trj_original = auto()
    mp_trj_extxyz = auto()
    wbm_computed_structure_entries = auto()
    wbm_relaxed_atoms = auto()
    wbm_initial_structures = auto()
    wbm_initial_atoms = auto()
    wbm_summary = auto()
    wbm_summary_2023 = auto()
    wbm_symmetry = auto()
    phonondb_pbe_103_structures = auto()
    phonondb_pbe_103_kappa_no_nac = auto()
    dynamat_v1_0_md_trajectories = auto()
    diatomics_dft_reference = auto()

    @functools.cached_property
    def yaml(self) -> dict[str, dict[str, str]]:
        """All entries of ``data-files.yml``, keyed by member name."""
        with open(f"{PKG_DIR}/data-files.yml", encoding="utf-8") as file:
            return yaml.safe_load(file)

    @property
    def url(self) -> str:
        """URL associated with the file."""
        return self.yaml[self.name]["url"]

    @property
    def label(self) -> str:
        """No pretty label for DataFiles, use name instead."""
        return self.name

    @property
    def rel_path(self) -> str:
        """Path from the canonical ``data-files.yml`` registry entry."""
        return self.yaml[self.name]["path"]

    @property
    def path(self) -> str:
        """Local path of the file, downloaded if missing and MD5-checked."""
        return resolve_verified_file(
            f"{DEFAULT_CACHE_DIR}/{self.rel_path}",
            url=self.url,
            label=self.name,
            md5=self.yaml[self.name]["md5"],
        )
