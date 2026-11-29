"""Resumable, sharded PhononDB thermal-conductivity benchmark pipeline."""

from __future__ import annotations

import copy
import glob
import gzip
import hashlib
import json
import math
import os
import sys
import time
import traceback
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import asdict, dataclass, replace
from datetime import UTC, datetime
from typing import IO, TYPE_CHECKING, Any, Literal
from urllib.parse import quote

import pandas as pd
from filelock import FileLock
from tqdm import tqdm

from matbench_discovery import ROOT, atomic_output_path, file_digest, json_ready
from matbench_discovery.ase_relax import canonical_filter_name, canonical_optimizer_name
from matbench_discovery.enums import DataFiles, Key, Model
from matbench_discovery.hpc import (
    LOAD_CHARGED,
    check_resume_labels,
    material_id_from_atoms,
    material_id_hash,
    memory_peaks,
    merge_audit_metadata,
    model_supports_elements,
    partition_material_ids,
    reset_gpu_peak_memory,
)
from matbench_discovery.phonons import check_imaginary_freqs, force_sets
from matbench_discovery.phonons.adapters import StandardKappaAdapter, get_kappa_adapter
from matbench_discovery.phonons.schema import normalize_kappa_result

if TYPE_CHECKING:
    from ase import Atoms
    from ase.calculators.calculator import Calculator

# v3: harmonic analysis failures are separate from conductivity failures
KAPPA_RECORD_SCHEMA_VERSION = 3
# v4: removed the per-model ignore_imaginary_freqs leniency from KappaSettings
# v5: material_id_hash is order-independent, shared with the discovery runner
KAPPA_MANIFEST_SCHEMA_VERSION = 5
PHONONDB_N_STRUCTURES = 103
KAPPA_MANIFEST_FILE = "manifest.json"
KAPPA_RECORD_DIR = "records"
# per-material sidecar folders inside a shard dir, keyed by the KappaRecord field that
# stores the shard-relative path
SidecarAttribute = Literal["force_file", "phonon_file"]
SIDECAR_DIRS: dict[SidecarAttribute, str] = {
    "force_file": "forces",
    "phonon_file": "phonons",
}
DRY_RUN_MAX_FC3_EVALUATIONS = 8
KAPPA_PROTOCOL = "phonondb-v1"

RelaxationMode = Literal["single-stage", "two-stage", "none"]
PlusMinusSetting = bool | Literal["auto"]


@dataclass(frozen=True)
class KappaSettings:
    """Validated model-specific protocol for the PhononDB kappa benchmark."""

    # PhononDB-PBE reference force sets use 0.03 Å for every fc2 and fc3 displacement
    displacement_distance: float = 0.03
    temperatures: tuple[float, ...] = (300.0,)
    ase_optimizer: str = "FIRE"
    ase_filter: str | None = "FrechetCellFilter"
    max_steps: int = 300
    force_max: float = 1e-4
    symprec: float = 1e-5
    relax_symprec: float = 0.01
    enforce_relax_symm: bool = True
    conductivity_broken_symm: bool = False
    is_plusminus: PlusMinusSetting = "auto"
    batch_size: int = 1
    max_atoms_per_batch: int | None = None
    relaxation_mode: RelaxationMode = "single-stage"
    # raw FC2/FC3 force sets as an HDF5 sidecar (phonons.force_sets), ~42 MB/model
    save_forces: bool = True
    harmonic_only: bool = False

    def __post_init__(self) -> None:
        """Canonicalize names and reject physically or structurally invalid values."""
        for field_name in (
            "displacement_distance",
            "force_max",
            "symprec",
            "relax_symprec",
        ):
            value = getattr(self, field_name)
            if (
                isinstance(value, bool)
                or not isinstance(value, int | float)
                or not math.isfinite(value)
                or value <= 0
            ):
                raise ValueError(
                    f"{field_name} must be positive and finite, got {value}"
                )
        for field_name, minimum, requirement in (
            ("max_steps", 0, "a non-negative integer"),
            ("batch_size", 1, "a positive integer"),
        ):
            value = getattr(self, field_name)
            if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
                raise ValueError(f"{field_name} must be {requirement}, got {value}")
        if self.max_atoms_per_batch is not None and (
            isinstance(self.max_atoms_per_batch, bool)
            or not isinstance(self.max_atoms_per_batch, int)
            or self.max_atoms_per_batch < 1
        ):
            raise ValueError(
                "max_atoms_per_batch must be a positive integer or null, got "
                f"{self.max_atoms_per_batch}"
            )
        if not isinstance(self.ase_optimizer, str):
            raise TypeError("ase_optimizer must be a string")
        if self.ase_filter is not None and not isinstance(self.ase_filter, str):
            raise TypeError("ase_filter must be a string or null")
        if any(isinstance(temperature, bool) for temperature in self.temperatures):
            raise TypeError("temperatures must contain numbers, not booleans")
        temperatures = tuple(float(temperature) for temperature in self.temperatures)
        if not temperatures or any(
            not math.isfinite(temperature) or temperature <= 0
            for temperature in temperatures
        ):
            raise ValueError(
                f"temperatures must contain positive finite values, got {temperatures}"
            )
        if temperatures != (300.0,):
            raise ValueError(
                f"{KAPPA_PROTOCOL} requires temperatures=(300,), got {temperatures}"
            )
        if self.relaxation_mode not in {"single-stage", "two-stage", "none"}:
            raise ValueError(
                "relaxation_mode must be one of single-stage, two-stage, none; "
                f"got {self.relaxation_mode!r}"
            )
        for field_name in (
            "enforce_relax_symm",
            "conductivity_broken_symm",
            "save_forces",
            "harmonic_only",
        ):
            if not isinstance(getattr(self, field_name), bool):
                raise TypeError(f"{field_name} must be a boolean")
        if not (isinstance(self.is_plusminus, bool) or self.is_plusminus == "auto"):
            raise TypeError("is_plusminus must be a boolean or 'auto'")

        filter_name = canonical_filter_name(self.ase_filter)
        object.__setattr__(self, "temperatures", temperatures)
        object.__setattr__(
            self, "ase_optimizer", canonical_optimizer_name(self.ase_optimizer)
        )
        object.__setattr__(self, "ase_filter", filter_name)

    def validate_for_adapter(self, adapter_name: str) -> None:
        """Reject execution options ignored by the selected adapter."""
        if self.batch_size != 1 and adapter_name not in {"pet", "equflash"}:
            raise ValueError(f"batch_size is unsupported by {adapter_name}")
        if self.max_atoms_per_batch is None:
            return
        if adapter_name != "equflash":
            raise ValueError(f"max_atoms_per_batch is unsupported by {adapter_name}")
        if self.batch_size != 1:
            raise ValueError(
                "batch_size and max_atoms_per_batch are mutually exclusive"
            )

    @classmethod
    def from_mapping(cls, data: Mapping[str, Any]) -> KappaSettings:
        """Construct settings from a versioned protocol and sparse overrides."""
        overrides = dict(data)
        protocol = overrides.pop("protocol", None)
        if protocol != KAPPA_PROTOCOL:
            raise ValueError(
                f"hyperparams.evaluation.kappa protocol must be {KAPPA_PROTOCOL!r}, "
                f"got {protocol!r}"
            )
        return cls(**overrides)

    @classmethod
    def from_model(cls, model_ref: str) -> KappaSettings:
        """Load a model's versioned ``hyperparams.evaluation.kappa`` protocol."""
        model = Model.from_ref(model_ref)
        hyperparams = model.metadata.get("hyperparams")
        if not isinstance(hyperparams, dict):
            raise TypeError(f"{model.name} hyperparams must be a mapping")
        evaluation = hyperparams.get("evaluation")
        if not isinstance(evaluation, dict):
            raise TypeError(f"{model.name} hyperparams.evaluation must be a mapping")
        kappa_data = evaluation.get("kappa")
        if not isinstance(kappa_data, dict):
            raise TypeError(
                f"{model.name} has no verified hyperparams.evaluation.kappa settings"
            )
        return cls.from_mapping(kappa_data)

    @property
    def digest(self) -> str:
        """Return a deterministic SHA-256 hash of the protocol settings."""
        payload = json.dumps(
            json_ready(asdict(self)),
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
        return hashlib.sha256(payload.encode()).hexdigest()


@dataclass(frozen=True)
class KappaRunManifest:
    """Immutable identity and deterministic assignments for one sharded run."""

    model_key: str
    dataset_path: str
    dataset_hash: str
    material_ids: tuple[str, ...]
    material_id_hash: str
    n_shards: int
    assignments: tuple[tuple[str, ...], ...]
    settings: KappaSettings
    settings_hash: str
    adapter_name: str
    source_hash: str
    checkpoint_hash: str | None
    # detected runtime (hpc.detect_runtime); dtype None if the backend hides it
    dtype: str | None
    device: str
    dry_run: bool = False
    schema_version: int = KAPPA_MANIFEST_SCHEMA_VERSION

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> KappaRunManifest:
        """Hydrate and validate a manifest from JSON data."""
        schema_version = int(data.get("schema_version", -1))
        settings_data = data.get("settings")
        if not isinstance(settings_data, dict):
            raise TypeError("Kappa manifest settings must be a mapping")
        manifest = cls(
            model_key=str(data["model_key"]),
            dataset_path=str(data["dataset_path"]),
            dataset_hash=str(data["dataset_hash"]),
            material_ids=tuple(map(str, data["material_ids"])),
            material_id_hash=str(data["material_id_hash"]),
            n_shards=int(data["n_shards"]),
            assignments=tuple(
                tuple(map(str, assignment)) for assignment in data["assignments"]
            ),
            settings=KappaSettings(**settings_data),
            settings_hash=str(data["settings_hash"]),
            adapter_name=str(data["adapter_name"]),
            source_hash=str(data["source_hash"]),
            checkpoint_hash=_optional_str(data.get("checkpoint_hash")),
            dtype=_optional_str(data.get("dtype")),
            device=str(data["device"]),
            dry_run=bool(data.get("dry_run", False)),
            schema_version=schema_version,
        )
        manifest.validate()
        return manifest

    def validate(self) -> None:
        """Reject malformed assignments, hashes, and unsupported schema versions."""
        if self.schema_version != KAPPA_MANIFEST_SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported kappa manifest schema {self.schema_version}, "
                f"expected {KAPPA_MANIFEST_SCHEMA_VERSION}"
            )
        if self.n_shards < 1 or len(self.assignments) != self.n_shards:
            raise ValueError(
                f"Manifest has {len(self.assignments)} assignments for "
                f"{self.n_shards} shards"
            )
        assigned_ids = [
            material_id for assignment in self.assignments for material_id in assignment
        ]
        if len(assigned_ids) != len(set(assigned_ids)):
            raise ValueError("Kappa manifest assignments contain duplicate IDs")
        if set(assigned_ids) != set(self.material_ids):
            raise ValueError("Kappa manifest assignments do not cover its material IDs")
        if self.material_id_hash != material_id_hash(self.material_ids):
            raise ValueError("Kappa manifest material_id_hash is invalid")
        if self.settings_hash != self.settings.digest:
            raise ValueError("Kappa manifest settings_hash is invalid")
        self.settings.validate_for_adapter(self.adapter_name)
        if self.dtype not in {"float64", "float32", "bfloat16", "float16", None}:
            raise ValueError(f"Kappa manifest has invalid dtype {self.dtype!r}")
        if self.device not in {"cpu", "cuda", "gpu", "mps"}:  # gpu: JAX/TensorFlow
            raise ValueError(f"Kappa manifest has invalid device {self.device!r}")


@dataclass(frozen=True)
class KappaComputation:
    """One in-memory material result before its atomic record is written."""

    result: dict[str, Any]
    forces: dict[str, Any] | None
    error: str | None
    # harmonic band path, eigenvectors, DOS and thermal properties from FC2
    # (see matbench_discovery.phonons.harmonic); None when FC2 or its export failed
    phonons: dict[str, Any] | None = None


def _optional_str(value: object) -> str | None:
    """Coerce a JSON value to str, keeping None."""
    return None if value is None else str(value)


@dataclass(frozen=True)
class KappaRecord:
    """One durable per-material result and its execution provenance."""

    material_id: str
    result: dict[str, Any]
    error: str | None
    run_metadata: dict[str, Any]
    force_file: str | None = None
    phonon_file: str | None = None
    schema_version: int = KAPPA_RECORD_SCHEMA_VERSION

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> KappaRecord:
        """Hydrate and validate one gzip record."""
        result = data.get("result")
        metadata = data.get("run_metadata")
        if not isinstance(result, dict) or not isinstance(metadata, dict):
            raise TypeError("Kappa record result and run_metadata must be mappings")
        record = cls(
            material_id=str(data["material_id"]),
            result=normalize_kappa_result(result),
            error=_optional_str(data.get("error")),
            run_metadata=dict(metadata),
            force_file=_optional_str(data.get("force_file")),
            phonon_file=_optional_str(data.get("phonon_file")),
            schema_version=int(data["schema_version"]),
        )
        if record.schema_version != KAPPA_RECORD_SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported kappa record schema {record.schema_version}, "
                f"expected {KAPPA_RECORD_SCHEMA_VERSION}"
            )
        result_id = record.result.get(str(Key.mat_id))
        if result_id != record.material_id:
            raise ValueError(
                f"Kappa record ID mismatch: {record.material_id!r} != {result_id!r}"
            )
        return record


@dataclass(frozen=True)
class MergedKappaRun:
    """A complete, strictly validated set of PhononDB material records."""

    shard_dir: str
    manifest: KappaRunManifest
    records: tuple[KappaRecord, ...]
    run_metadata: dict[str, Any]


@dataclass(frozen=True)
class KappaArtifacts:
    """Final prediction, force-set, harmonic-phonon, and provenance artifact paths."""

    pred_file_path: str
    run_info_path: str
    force_file_path: str | None
    phonon_file_path: str
    predictions: pd.DataFrame
    n_failed: int


def checkpoint_digest(checkpoint: str | None) -> str | None:
    """Hash checkpoint bytes when local, otherwise hash its supplied identifier. POSIX
    caches the digest by file stat; Windows rehashes since its ctime is creation time.
    """
    if checkpoint is None:
        return None
    if not os.path.isfile(checkpoint):
        return hashlib.sha256(checkpoint.encode()).hexdigest()
    if sys.platform == "win32":
        return file_digest(checkpoint)
    file_stats = os.stat(checkpoint)
    stat_key = {
        "size": file_stats.st_size,
        "mtime_ns": file_stats.st_mtime_ns,
        "ctime_ns": file_stats.st_ctime_ns,
    }
    cache_path = f"{checkpoint}.sha256.json"
    with FileLock(f"{cache_path}.lock"):
        if os.path.isfile(cache_path):
            with open(cache_path, encoding="utf-8") as file:
                cache_data = json.load(file)
            if {key: cache_data[key] for key in stat_key} == stat_key:
                return cache_data["sha256"]
        digest = file_digest(checkpoint)
        atomic_write_json(cache_path, stat_key | {"sha256": digest})
    return digest


def kappa_source_paths(adapter: StandardKappaAdapter, model_key: str) -> set[str]:
    """Resolve every source file whose bytes define a kappa run's outputs.

    Any module that shapes predictions or sidecars belongs here: one that is missing
    leaves the digest unmoved across an edit, so a resume keeps stale outputs written
    by the previous code version.
    """
    from matbench_discovery import ase_relax, calculators, hpc, phonons
    from matbench_discovery.phonons import harmonic, schema, thermal_conductivity

    source_paths = {
        os.path.realpath(ase_relax.__file__),
        os.path.realpath(__file__),
        os.path.realpath(calculators.__file__),
        # harmonic is imported inside harmonic_phonons, so the adapter MRO loop below
        # never sees it; without this a band-path change would leave the hash unmoved
        # and a resume would keep sidecars written by the previous convention
        os.path.realpath(harmonic.__file__),
        os.path.realpath(hpc.__file__),
        os.path.realpath(phonons.__file__),
        os.path.realpath(force_sets.__file__),
        os.path.realpath(schema.__file__),
        os.path.realpath(thermal_conductivity.__file__),
        os.path.realpath(f"{ROOT}/models/run_kappa.py"),
    }
    if (calc_spec := calculators.CALCULATORS.get(model_key)) and calc_spec.project:
        source_paths.add(os.path.realpath(f"{ROOT}/{calc_spec.project}/pyproject.toml"))
    for adapter_class in type(adapter).mro():
        if (module := sys.modules.get(adapter_class.__module__)) and (
            module_file := getattr(module, "__file__", None)
        ):
            source_paths.add(os.path.realpath(module_file))
    return source_paths


def kappa_source_digest(adapter: StandardKappaAdapter, model_key: str) -> str:
    """Hash shared runner, pipeline, calculator, schema, and adapter source files."""
    source_hasher = hashlib.sha256()
    for source_path in sorted(kappa_source_paths(adapter, model_key)):
        if not os.path.isfile(source_path):
            raise FileNotFoundError(f"Kappa source file not found: {source_path}")
        source_hasher.update(os.path.basename(source_path).encode())
        with open(source_path, mode="rb") as file:
            source_hasher.update(file.read())
    return source_hasher.hexdigest()


def load_phonondb_atoms(
    dataset_path: str | None = None,
    *,
    model_key: str,
    dry_run: bool = False,
    dry_run_size: int = 1,
) -> dict[str, Atoms]:
    """Load the canonical 103 structures and optionally retain a smoke-test subset of
    the smallest structures whose elements model_key supports.
    """
    from ase.io import read

    path = dataset_path or DataFiles.phonondb_pbe_103_structures.path
    atoms_list = read(path, format="extxyz", index=":")
    atoms_by_id: dict[str, Atoms] = {}
    for atoms in atoms_list:
        material_id = material_id_from_atoms(atoms)
        if material_id in atoms_by_id:
            raise ValueError(f"Duplicate PhononDB material ID {material_id!r}")
        atoms_by_id[material_id] = atoms
    if len(atoms_by_id) != PHONONDB_N_STRUCTURES:
        raise ValueError(
            f"Expected {PHONONDB_N_STRUCTURES} unique PhononDB structures, "
            f"got {len(atoms_by_id)}"
        )
    if not dry_run:
        return atoms_by_id
    candidates = [
        (material_id, atoms)
        for material_id, atoms in atoms_by_id.items()
        if model_supports_elements(model_key, atoms.get_chemical_symbols())
    ]
    if not 1 <= dry_run_size <= len(candidates):
        raise ValueError(
            f"dry_run_size must be in [1, {len(candidates)}] (PhononDB structures "
            f"{model_key} supports), got {dry_run_size}"
        )
    candidates.sort(key=lambda item: (len(item[1]), item[0]))
    return dict(candidates[:dry_run_size])


def build_kappa_manifest(
    *,
    model_key: str,
    atoms_by_id: Mapping[str, Atoms],
    dataset_path: str,
    settings: KappaSettings,
    adapter: StandardKappaAdapter,
    n_shards: int,
    dtype: str | None,
    device: str,
    checkpoint: str | None = None,
    dry_run: bool = False,
) -> KappaRunManifest:
    """Build the deterministic immutable manifest expected by every shard."""
    material_ids = tuple(atoms_by_id)
    assignments = tuple(map(tuple, partition_material_ids(atoms_by_id, n_shards)))
    effective_settings = dry_run_settings(settings) if dry_run else settings
    manifest = KappaRunManifest(
        model_key=model_key,
        dataset_path=os.path.abspath(dataset_path),
        dataset_hash=file_digest(dataset_path),
        material_ids=material_ids,
        material_id_hash=material_id_hash(material_ids),
        n_shards=n_shards,
        assignments=assignments,
        settings=effective_settings,
        settings_hash=effective_settings.digest,
        adapter_name=adapter.name,
        source_hash=kappa_source_digest(adapter, model_key),
        checkpoint_hash=checkpoint_digest(checkpoint),
        dtype=dtype,
        device=device,
        dry_run=dry_run,
    )
    manifest.validate()
    return manifest


def ensure_kappa_manifest(shard_dir: str, expected_manifest: KappaRunManifest) -> None:
    """Atomically create a run manifest or require an exact existing match."""
    os.makedirs(shard_dir, exist_ok=True)
    manifest_path = f"{shard_dir}/{KAPPA_MANIFEST_FILE}"
    with FileLock(f"{manifest_path}.lock"):
        if os.path.isfile(manifest_path):
            existing_manifest = read_kappa_manifest(manifest_path)
            if existing_manifest != expected_manifest:
                differing_fields = [
                    field_name
                    for field_name in expected_manifest.__dataclass_fields__
                    if getattr(existing_manifest, field_name)
                    != getattr(expected_manifest, field_name)
                ]
                raise ValueError(
                    "Existing kappa run manifest does not match this run; "
                    f"different fields: {differing_fields}"
                )
        else:
            atomic_write_json(manifest_path, asdict(expected_manifest))


def read_kappa_manifest(path: str) -> KappaRunManifest:
    """Read and validate one immutable kappa run manifest."""
    with open(path, encoding="utf-8") as file:
        data = json.load(file)
    if not isinstance(data, dict):
        raise TypeError(f"Kappa manifest {path} must contain a mapping")
    return KappaRunManifest.from_dict(data)


def record_filename(material_id: str) -> str:
    """Return a reversible filesystem-safe filename for one material ID."""
    return f"{quote(material_id, safe='-_.')}.json.gz"


def record_path(shard_dir: str, material_id: str) -> str:
    """Return the durable record path for one material."""
    return f"{shard_dir}/{KAPPA_RECORD_DIR}/{record_filename(material_id)}"


def read_kappa_record(path: str) -> KappaRecord:
    """Read and validate one atomic gzip material record."""
    with gzip.open(path, mode="rt", encoding="utf-8") as file:
        data = json.load(file)
    if not isinstance(data, dict):
        raise TypeError(f"Kappa record {path} must contain a mapping")
    return KappaRecord.from_dict(data)


def should_calculate_conductivity(
    *,
    has_imaginary_modes: bool,
    broken_symmetry: bool,
    settings: KappaSettings,
) -> bool:
    """Gate conductivity on a dynamically stable, symmetry-preserving relaxation.

    Imaginary modes mean the harmonic reference is unstable, so BTE conductivity is
    not physically well-defined and the material scores the maximum SRME penalty.
    """
    return (
        not settings.harmonic_only
        and not has_imaginary_modes
        and (settings.conductivity_broken_symm or not broken_symmetry)
    )


def calculate_kappa_for_structure(
    *,
    atoms: Atoms,
    calculator: Calculator,
    settings: KappaSettings,
    adapter: StandardKappaAdapter,
    log_file: str | None = None,
    max_fc3_evaluations: int | None = None,
) -> KappaComputation:
    """Run the common relax → FC2 → gate → FC3 → conductivity flow."""
    material_id = material_id_from_atoms(atoms)
    atoms = copy.deepcopy(atoms)
    formula = atoms.info.get("name")
    result: dict[str, Any] = {
        str(Key.mat_id): material_id,
        str(Key.formula): str(formula) if formula else atoms.get_chemical_formula(),
        "errors": [],
        "error_traceback": [],
    }
    forces: dict[str, Any] | None = None
    phonons: dict[str, Any] | None = None
    error: str | None = None
    error_stage = "Relax"
    try:
        relaxation = adapter.relax(atoms, calculator, settings, log_file=log_file)
        atoms = relaxation.atoms
        result |= {
            str(Key.init_spg_num): relaxation.initial_spg_num,
            str(Key.final_spg_num): relaxation.final_spg_num,
            "max_stress": relaxation.max_stress,
            "reached_max_steps": relaxation.reached_max_steps,
            "n_steps": relaxation.n_steps,
            "broken_symmetry": (relaxation.initial_spg_num != relaxation.final_spg_num),
            "redirected_to_symmetry": relaxation.redirected_to_symmetry,
        }
        error_stage = "ForceConstant"
        phono3py = adapter.init_phono3py(atoms, settings)
        phono3py, fc2_set, frequencies = adapter.calculate_fc2(
            phono3py, calculator, settings
        )
        has_imaginary_modes = check_imaginary_freqs(frequencies)
        result |= {
            str(Key.has_imag_ph_modes): has_imaginary_modes,
            # the BZ grid repeats symmetry-equivalent surface q-points, which would bias
            # the unweighted spectrum W1 of rows without conductivity (mode_weights is
            # NaN there); grg2bzg selects each regular-grid point once (Gamma stays
            # first), the uniform-weight equivalent of the weighted irreducible grid
            # that conductivity rows overwrite this with
            str(Key.ph_freqs): frequencies[phono3py.grid.grg2bzg],
        }
        if settings.save_forces:
            forces = force_sets.force_set_from_phono3py(phono3py, fc2_set)
        # Harmonic analysis owns its failures: normalization treats result.errors as
        # conductivity failures, so placing a sidecar error there destroys valid kappa.
        try:
            phonons = adapter.harmonic_phonons(phono3py, settings)
            result["phonon_errors"] = phonons["errors"]
        except Exception as exc:  # noqa: BLE001 - sidecar is optional, kappa is not
            result["phonon_errors"] = {
                "harmonic": {
                    "message": f"{type(exc).__name__}: {exc}",
                    "traceback": traceback.format_exc(),
                }
            }
        if should_calculate_conductivity(
            has_imaginary_modes=has_imaginary_modes,
            broken_symmetry=bool(result["broken_symmetry"]),
            settings=settings,
        ):
            fc3_set = adapter.calculate_fc3(
                phono3py, calculator, settings, max_evaluations=max_fc3_evaluations
            )
            if forces is not None:
                forces = force_sets.add_fc3_forces(forces, phono3py, fc3_set)
            phono3py.produce_fc3(symmetrize_fc3r=True)
            error_stage = "Conductivity"
            from matbench_discovery.phonons import thermal_conductivity as ltc

            _phono3py, kappa_data, _conductivity = ltc.calculate_conductivity(
                phono3py, temperatures=settings.temperatures
            )
            result.update(kappa_data)
        else:
            result["conductivity_skipped"] = True
    except Exception as exc:  # noqa: BLE001 - every material failure is persisted
        error = f"{error_stage}Error: {type(exc).__name__}: {exc}"
        result["errors"].append(error)
        result["error_traceback"].append(traceback.format_exc())
    return KappaComputation(
        normalize_kappa_result(result), forces, error, phonons=phonons
    )


def _write_sidecar(
    shard_dir: str,
    attribute: SidecarAttribute,
    material_id: str,
    data: Mapping[str, Any] | None,
) -> str | None:
    """Write one per-material sidecar and return its shard-relative path (or None)."""
    if data is None:
        return None
    if attribute == "force_file":
        file_name = f"{force_sets.material_group_name(material_id)}.h5"
        relative_path = f"{SIDECAR_DIRS[attribute]}/{file_name}"
        force_sets.write_force_set_file(f"{shard_dir}/{relative_path}", data)
    else:
        relative_path = f"{SIDECAR_DIRS[attribute]}/{record_filename(material_id)}"
        atomic_write_json(f"{shard_dir}/{relative_path}", data)
    return relative_path


def run_kappa_shard(
    *,
    calculator: Calculator,
    model_key: str,
    atoms_by_id: Mapping[str, Atoms],
    dataset_path: str,
    shard_dir: str,
    shard_index: int,
    n_shards: int,
    settings: KappaSettings,
    adapter: StandardKappaAdapter | None = None,
    checkpoint: str | None = None,
    dtype: str | None = "float64",
    device: str = "cpu",
    retry_failures: bool = False,
    dry_run: bool = False,
    runtime: Mapping[str, Any],
) -> tuple[KappaRecord, ...]:
    """Run or resume one atom-balanced shard with atomic records per material.

    Each record's run metadata holds ``runtime``
    (calculators.load_calculator_with_runtime) with the manifest's dtype/device, its
    run time and memory peaks (accumulated over retries) and the process's model
    load if it is the process's first computed material (hpc.LOAD_CHARGED).
    """
    adapter = adapter or get_kappa_adapter(model_key)
    manifest = build_kappa_manifest(
        model_key=model_key,
        atoms_by_id=atoms_by_id,
        dataset_path=dataset_path,
        settings=settings,
        adapter=adapter,
        n_shards=n_shards,
        dtype=dtype,
        device=device,
        checkpoint=checkpoint,
        dry_run=dry_run,
    )
    settings = manifest.settings
    ensure_kappa_manifest(shard_dir, manifest)
    if not 0 <= shard_index < n_shards:
        raise ValueError(
            f"shard_index must be in [0, {n_shards - 1}], got {shard_index}"
        )

    for sub_dir in (KAPPA_RECORD_DIR, *SIDECAR_DIRS.values()):
        os.makedirs(f"{shard_dir}/{sub_dir}", exist_ok=True)
    calculator = adapter.prepare_calculator(calculator, settings)
    assigned_ids = manifest.assignments[shard_index]
    runtime = {**runtime, **_manifest_provenance(manifest)}
    labels_checked = False

    for material_id in tqdm(
        assigned_ids, desc=f"{model_key} kappa shard {shard_index}"
    ):
        output_path = record_path(shard_dir, material_id)
        with FileLock(f"{output_path}.lock"):
            existing_record = (
                read_kappa_record(output_path) if os.path.isfile(output_path) else None
            )
            if existing_record is not None:
                validate_record_provenance(existing_record, manifest)
                force_exists = (
                    existing_record.force_file is not None
                    and os.path.isfile(f"{shard_dir}/{existing_record.force_file}")
                )
                phonon_exists = (
                    existing_record.phonon_file is not None
                    and os.path.isfile(f"{shard_dir}/{existing_record.phonon_file}")
                )
                failed = existing_record.error is not None or bool(
                    existing_record.result.get("phonon_errors")
                )
                complete = phonon_exists and (not settings.save_forces or force_exists)
                if not failed and complete:
                    continue
                if failed and not retry_failures:
                    continue
            if not labels_checked:  # first pending material
                # earlier records (incl. retried ones) must share this run's labels
                for other_id in assigned_ids:
                    if os.path.isfile(other_path := record_path(shard_dir, other_id)):
                        previous = read_kappa_record(other_path).run_metadata
                        check_resume_labels(previous, runtime, other_path)
                labels_checked = True

            reset_gpu_peak_memory(runtime)
            start_time = time.perf_counter()
            computation = calculate_kappa_for_structure(
                atoms=atoms_by_id[material_id],
                calculator=calculator,
                settings=settings,
                adapter=adapter,
                log_file=(
                    f"{shard_dir}/relaxations/{quote(material_id, safe='-_.')}.log"
                ),
                max_fc3_evaluations=(
                    DRY_RUN_MAX_FC3_EVALUATIONS if manifest.dry_run else None
                ),
            )
            elapsed = time.perf_counter() - start_time
            previous = existing_record.run_metadata if existing_record else {}
            metadata = {  # a retry accumulates the earlier attempts' cost
                **runtime,
                **{key: runtime[key] + previous.get(key, 0) for key in LOAD_CHARGED},
                "run_time_sec": elapsed + previous.get("run_time_sec", 0),
                "shard_index": shard_index,
                "completed_at": datetime.now(UTC).isoformat(),
            }
            # successes only: a failure may never have reached the GPU
            succeeded = computation.error is None
            for key, value in memory_peaks(runtime, succeeded=succeeded).items():
                metadata[key] = max(value, previous.get(key, value))
            if existing_record is not None:
                metadata["retry_count"] = previous.get("retry_count", 0) + 1
            runtime = {**runtime, **LOAD_CHARGED}
            record = KappaRecord(
                material_id=material_id,
                result=computation.result,
                error=computation.error,
                run_metadata=metadata,
                force_file=_write_sidecar(
                    shard_dir, "force_file", material_id, computation.forces
                ),
                phonon_file=_write_sidecar(
                    shard_dir, "phonon_file", material_id, computation.phonons
                ),
            )
            atomic_write_json(output_path, asdict(record))

    records = tuple(
        read_kappa_record(record_path(shard_dir, material_id))
        for material_id in assigned_ids
    )
    for record in records:
        validate_record_provenance(record, manifest)
    return records


def _manifest_provenance(manifest: KappaRunManifest) -> dict[str, Any]:
    """Return immutable manifest fields copied into record and run metadata."""
    return {
        "model_key": manifest.model_key,
        "dataset_hash": manifest.dataset_hash,
        "settings_hash": manifest.settings_hash,
        "source_hash": manifest.source_hash,
        "checkpoint_hash": manifest.checkpoint_hash,
        "dtype": manifest.dtype,
        "device": manifest.device,
    }


def validate_record_provenance(record: KappaRecord, manifest: KappaRunManifest) -> None:
    """Require a record's immutable run hashes to match its manifest."""
    expected = _manifest_provenance(manifest)
    mismatches = {
        key: (record.run_metadata.get(key), value)
        for key, value in expected.items()
        if record.run_metadata.get(key) != value
    }
    if mismatches:
        raise ValueError(
            f"Record {record.material_id!r} provenance does not match manifest: "
            f"{mismatches}"
        )


def _validate_sidecars(
    records: Sequence[KappaRecord], *, shard_dir: str, attribute: SidecarAttribute
) -> None:
    """Require every successful record's sidecar to exist inside its shard folder."""
    sidecar_root = os.path.realpath(f"{shard_dir}/{SIDECAR_DIRS[attribute]}")
    for record in records:
        relative_path: str | None = getattr(record, attribute)
        if record.error is None and relative_path is None:
            if attribute == "phonon_file" and record.result.get("phonon_errors"):
                continue
            raise ValueError(
                f"Successful record {record.material_id!r} is missing {attribute}"
            )
        if relative_path is None:
            continue
        source_path = os.path.realpath(f"{shard_dir}/{relative_path}")
        if os.path.commonpath(
            (sidecar_root, source_path)
        ) != sidecar_root or not os.path.isfile(source_path):
            raise ValueError(
                f"Invalid {attribute} sidecar for {record.material_id}: {source_path}"
            )


def merge_kappa_shards(
    shard_dir: str,
    *,
    model_key: str,
    expected_material_ids: Sequence[str] | None = None,
    require_103: bool = False,
) -> MergedKappaRun:
    """Strictly merge complete records, rejecting missing, extra, or mixed runs."""
    manifest = read_kappa_manifest(f"{shard_dir}/{KAPPA_MANIFEST_FILE}")
    if manifest.model_key != model_key:
        raise ValueError(
            f"Manifest model {manifest.model_key!r} does not match {model_key!r}"
        )

    if expected_material_ids is None:
        expected_material_ids = manifest.material_ids
    expected_ids = tuple(map(str, expected_material_ids))
    if len(expected_ids) != len(set(expected_ids)):
        raise ValueError("Expected kappa material IDs contain duplicates")
    if expected_ids != manifest.material_ids:
        raise ValueError(
            "Expected kappa material IDs do not exactly match the manifest"
        )
    if require_103 and len(expected_ids) != PHONONDB_N_STRUCTURES:
        raise ValueError(
            f"A complete kappa merge requires {PHONONDB_N_STRUCTURES} IDs, "
            f"got {len(expected_ids)}"
        )

    expected_paths = {
        os.path.normpath(record_path(shard_dir, material_id))
        for material_id in expected_ids
    }
    actual_paths = {
        os.path.normpath(path)
        for path in glob.glob(f"{shard_dir}/{KAPPA_RECORD_DIR}/*.json.gz")
    }
    if actual_paths != expected_paths:
        missing_paths = sorted(expected_paths - actual_paths)
        extra_paths = sorted(actual_paths - expected_paths)
        raise ValueError(
            "Kappa records do not match complete manifest coverage: "
            f"missing={missing_paths}, extra={extra_paths}"
        )

    records = tuple(
        read_kappa_record(record_path(shard_dir, material_id))
        for material_id in expected_ids
    )
    for expected_id, record in zip(expected_ids, records, strict=True):
        if record.material_id != expected_id:
            raise ValueError(
                f"Kappa record order/ID mismatch: {record.material_id!r} != "
                f"{expected_id!r}"
            )
        validate_record_provenance(record, manifest)

    _validate_sidecars(records, shard_dir=shard_dir, attribute="phonon_file")
    if manifest.settings.save_forces:
        _validate_sidecars(records, shard_dir=shard_dir, attribute="force_file")

    run_metadata: dict[str, Any] = {
        **merge_audit_metadata(
            [record.run_metadata for record in records], strict=True
        ),
        **_manifest_provenance(manifest),
        "n_shards": manifest.n_shards,
        "n_structures": len(records),
        "n_failed": sum(record.error is not None for record in records),
        "n_phonon_failed": sum(
            bool(record.result.get("phonon_errors")) for record in records
        ),
        "dataset_path": manifest.dataset_path,
        "settings": asdict(manifest.settings),
        "adapter": manifest.adapter_name,
    }
    return MergedKappaRun(
        shard_dir=os.path.abspath(shard_dir),
        manifest=manifest,
        records=records,
        run_metadata=run_metadata,
    )


def write_kappa_artifacts(
    merged_run: MergedKappaRun, *, pred_file_path: str
) -> KappaArtifacts:
    """Write normalized predictions plus force, phonon and provenance sidecars.

    Sidecar paths derive from the prediction file stem: ``{stem}-run-info.json``,
    ``{stem}-phonons.json.gz`` and, when forces were saved, ``{stem}-forces.h5``
    (phonons.force_sets).
    """
    artifact_stem = (
        pred_file_path.removesuffix(".json.gz")
        if pred_file_path.endswith(".json.gz")
        else os.path.splitext(pred_file_path)[0]
    )
    run_info_path = f"{artifact_stem}-run-info.json"
    candidate_force_path = (
        f"{artifact_stem}-forces.h5"
        if merged_run.manifest.settings.save_forces
        else None
    )
    phonon_file_path = f"{artifact_stem}-phonons.json.gz"
    shard_dir = os.path.realpath(merged_run.shard_dir)
    for path in (pred_file_path, run_info_path, candidate_force_path, phonon_file_path):
        if path is None:
            continue
        artifact_path = os.path.realpath(path)
        if os.path.commonpath((shard_dir, artifact_path)) == shard_dir:
            raise ValueError(
                f"Refusing to write final artifact inside shard directory: "
                f"{artifact_path}"
            )

    rows = [record.result for record in merged_run.records]
    atomic_write_json(pred_file_path, rows)

    atomic_write_json(
        run_info_path,
        {
            "run_metadata": merged_run.run_metadata,
            "manifest": asdict(merged_run.manifest),
        },
    )

    if candidate_force_path is not None:
        force_sets.merge_force_set_files(
            candidate_force_path,
            (
                (record.material_id, f"{merged_run.shard_dir}/{record.force_file}")
                for record in merged_run.records
                if record.force_file is not None
            ),
        )
    stream_phonon_artifact(
        phonon_file_path, records=merged_run.records, shard_dir=merged_run.shard_dir
    )

    df_predictions = pd.DataFrame(rows)
    df_predictions = df_predictions.set_index(str(Key.mat_id), drop=False)
    return KappaArtifacts(
        pred_file_path=pred_file_path,
        run_info_path=run_info_path,
        force_file_path=candidate_force_path,
        phonon_file_path=phonon_file_path,
        predictions=df_predictions,
        n_failed=sum(record.error is not None for record in merged_run.records),
    )


def write_json_records(
    output_file: IO[str], records: Iterable[Mapping[str, Any]]
) -> None:
    """Write a JSON array holding one record per line.

    Streaming keeps the writer from holding every record at once (merged harmonic
    sidecars can exceed a GB compressed). The one-record-per-line layout is only
    for readability: the output is ordinary JSON, not newline-delimited JSON.
    """
    output_file.write("[\n")
    for n_written, record in enumerate(records):
        if n_written:
            output_file.write(",\n")
        # dumps uses the C encoder; dump iterates through each scalar in Python.
        output_file.write(
            json.dumps(json_ready(record), sort_keys=True, allow_nan=False)
        )
    output_file.write("\n]")


def stream_phonon_artifact(
    path: str, *, records: Sequence[KappaRecord], shard_dir: str
) -> None:
    """Atomically stream per-material harmonic sidecars into one gzip JSON array.

    Records without the sidecar (failed before the producing stage) are skipped, so the
    array may hold fewer entries than the prediction file; each entry carries its
    material ID.
    """

    def sidecar_payloads() -> Iterator[dict[str, Any]]:
        """Read each record's sidecar, stamped with the record's authoritative ID."""
        for record in records:
            relative_path = record.phonon_file
            if relative_path is None:
                continue
            with gzip.open(
                f"{shard_dir}/{relative_path}", mode="rt", encoding="utf-8"
            ) as source_file:
                sidecar_data = json.load(source_file)
            if not isinstance(sidecar_data, dict):
                raise TypeError(
                    f"phonon_file sidecar for {record.material_id} must be a dict"
                )
            yield {**sidecar_data, str(Key.mat_id): record.material_id}

    with (
        atomic_output_path(path) as temporary_path,
        gzip.open(
            temporary_path, mode="wt", encoding="utf-8", compresslevel=1
        ) as output_file,
    ):
        write_json_records(output_file, sidecar_payloads())


def _harmonic_record_from_force_set(
    args: tuple[str, str, Sequence[int]],
) -> tuple[str, dict[str, Any] | str]:
    """One material's sidecar record refit from its stored FC2 force set, or the
    error that kept the runner from writing one (ProcessPoolExecutor target).
    """
    from matbench_discovery.phonons.harmonic import harmonic_data_from_phono3py

    force_path, material_id, q_point_mesh = args
    try:  # a failing material gets no record, as in the runner, not a failed run
        ph3 = force_sets.load_phono3py(force_path, material_id)
        ph3.mesh_numbers = list(q_point_mesh)
        ph3.produce_fc2(symmetrize_fc2=True)  # as thermal_conductivity.fc2_frequencies
        record = harmonic_data_from_phono3py(ph3)
    except Exception as exc:  # noqa: BLE001 - reported to the caller per material
        return material_id, f"{type(exc).__name__}: {exc}"
    return material_id, {**record, str(Key.mat_id): material_id}


def phonon_artifact_from_force_sets(
    force_path: str, path: str, *, max_workers: int | None = None
) -> dict[str, str]:
    """Derive a kappa run's harmonic sidecar from its force sets, without MLIP calls.

    Refits symmetrized FC2 on each material's PhononDB q-point mesh as the runner
    does after its FC2 force calls, then streams the records stream_phonon_artifact
    would have written, sorted by material ID instead of in run order. float32 force
    storage bounds the FC2 refit error near 1e-7 relative (measured: 5.6e-8 against
    a runner-written sidecar, 2e-6 THz on its band frequencies). Returns the errors
    of materials whose harmonic analysis raised, which get no record, like in the
    runner; raises if none succeeds.
    """
    from concurrent.futures import ProcessPoolExecutor

    q_point_meshes = {
        material_id: atoms.info["q_point_mesh"]
        for material_id, atoms in load_phonondb_atoms(model_key="").items()
    }
    jobs = [
        (force_path, material_id, q_point_meshes[material_id])
        for material_id in sorted(force_sets.material_ids(force_path))
    ]
    errors: dict[str, str] = {}

    def records(
        results: Iterable[tuple[str, dict[str, Any] | str]],
    ) -> Iterator[dict[str, Any]]:
        for material_id, result in results:
            if isinstance(result, str):
                errors[material_id] = result
            else:
                yield result

    with (
        ProcessPoolExecutor(max_workers=max_workers) as executor,
        atomic_output_path(path) as temporary_path,
        gzip.open(
            temporary_path, mode="wt", encoding="utf-8", compresslevel=1
        ) as output_file,
    ):
        write_json_records(
            output_file, records(executor.map(_harmonic_record_from_force_set, jobs))
        )
        if len(errors) == len(jobs):  # raising here discards the temporary file
            raise ValueError(f"no harmonic data from any force set in {force_path}")
    return errors


def dry_run_settings(settings: KappaSettings) -> KappaSettings:
    """Cap relaxation and force-sidecar work for a one-structure smoke test."""
    return replace(
        settings,
        max_steps=min(settings.max_steps, 2),
        save_forces=settings.harmonic_only,
    )


def atomic_write_json(path: str, data: object) -> None:
    """Atomically write strict JSON, gzip-compressed when ``path`` ends in ``.gz``."""
    open_fn = gzip.open if path.endswith(".gz") else open
    with (
        atomic_output_path(path) as temporary_path,
        open_fn(temporary_path, mode="wt", encoding="utf-8") as file,
    ):
        json.dump(json_ready(data), file, sort_keys=True, allow_nan=False)
        file.flush()
        os.fsync(file.fileno())
