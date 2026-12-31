"""Shared WBM discovery relaxation, sharding, merge, and artifact pipeline."""

from __future__ import annotations

import gzip
import json
import os
import time
from dataclasses import asdict, dataclass, field, replace
from numbers import Integral
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
from filelock import FileLock
from pymatgen.core import Structure
from pymatgen.entries.compatibility import MaterialsProject2020Compatibility
from pymatgen.entries.computed_entries import ComputedStructureEntry
from pymatgen.io.ase import AseAtomsAdaptor
from tqdm import tqdm

from matbench_discovery import atomic_write_json, json_ready
from matbench_discovery.calculators import CalcModel, model_key_of
from matbench_discovery.cost import merge_audit_metadata
from matbench_discovery.datasets import ase_atoms_from_zip
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.relaxation import (
    CUSTOM_OPTIMIZER,
    NO_CELL_FILTER,
    resolve_cell_filter,
    resolve_optimizer,
    run_optimizer,
)
from matbench_discovery.relaxed_structures import write_geo_opt_file
from matbench_discovery.runs import (
    check_resume_labels,
    material_id_from_atoms,
    material_id_hash,
    memory_peaks,
    model_supports_elements,
    reset_gpu_peak_memory,
)
from matbench_discovery.wbm import load_df_wbm, wbm_elemental_ref_energies

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from ase import Atoms
    from ase.calculators.calculator import Calculator

# schema 2: segment_start events (process runtime), records with run time + memory
# v3: header model_key holds the hyphenated YAML model_key, not the Model enum name;
# settings.struct_optimizer was ase_optimizer
# v4: settings gained max_stress
DISCOVERY_SHARD_SCHEMA_VERSION = 4
DEFAULT_DRY_RUN_STRUCTURES = 4
ARCHIVED_DISCOVERY_MODELS: dict[str, str] = dict.fromkeys(
    ("equflash_29m_oam", "equflashv2_45m_oam"),
    "batched runtime requires an unsupported --no-deps install",
)


@dataclass(frozen=True)
class RelaxationSettings:
    """ASE geometry-relaxation settings, all None but the optimizer if it's custom."""

    max_force: float | None = 0.05
    max_steps: int | None = 500
    struct_optimizer: str = "FIRE"
    cell_filter: str | None = "FrechetCellFilter"
    max_stress: float | None = None  # GPa, None if max_force also covers the cell

    def __post_init__(self) -> None:
        """Validate settings and canonicalize the cell-filter name."""
        if self.struct_optimizer == CUSTOM_OPTIMIZER:
            ase_settings = (
                self.max_force,
                self.max_steps,
                self.cell_filter,
                self.max_stress,
            )
            if any(setting is not None for setting in ase_settings):
                raise ValueError(f"custom relaxations take no ASE settings, got {self}")
            return
        if self.max_force is None or not 0 < self.max_force < np.inf:
            raise ValueError(
                f"max_force must be positive and finite, got {self.max_force}"
            )
        if self.max_steps is None or self.max_steps < 0:
            raise ValueError(f"max_steps must be non-negative, got {self.max_steps}")
        resolve_optimizer(self.struct_optimizer)  # raises if unknown
        if resolve_cell_filter(self.cell_filter) is None:
            object.__setattr__(self, "cell_filter", None)
        if self.max_stress is not None and (
            not 0 < self.max_stress < np.inf or self.cell_filter is None
        ):
            raise ValueError(
                "max_stress must be positive and finite and needs a cell filter, "
                f"got {self}"
            )
        # ASE's PreconLBFGS compares stress in eV/Å³ to max_force: 0.05 accepts 8 GPa,
        # https://gitlab.com/ase/ase/-/work_items/2079
        if (
            self.struct_optimizer == "PreconLBFGS"
            and self.cell_filter
            and self.max_stress is None
        ):
            raise ValueError("PreconLBFGS with a cell filter needs max_stress")

    @classmethod
    def from_model(
        cls, model: CalcModel, **overrides: float | str | None
    ) -> RelaxationSettings:
        """Load a model YAML's settings, replaced by any overrides that aren't None.

        The "emt" debug calculator has no YAML, so it gets the field defaults.

        Raises:
            ValueError: If neither YAML nor overrides give a setting (a missing
                cell_filter must not pass for null, a fixed cell) or overrides are given
                for a custom relaxation.
        """
        changes: dict[str, Any] = {
            key: val for key, val in overrides.items() if val is not None
        }
        if model == "emt":
            return cls(**changes)
        hyperparams = model.metadata.get("hyperparams", {})
        geo_opt = hyperparams.get("evaluation", {}).get("geo_opt", {})
        if geo_opt.get("struct_optimizer") == CUSTOM_OPTIMIZER:
            if changes:
                raise ValueError(f"{model} relaxation is custom, got {changes}")
            return cls(None, None, CUSTOM_OPTIMIZER, None)
        settings = geo_opt | changes
        if changes.get("cell_filter") == NO_CELL_FILTER:  # a fixed cell has no stress
            settings["max_stress"] = changes.get("max_stress")
        if missing := asdict(cls()).keys() - settings.keys() - {"max_stress"}:
            raise ValueError(f"{model} YAML lacks evaluation.geo_opt {sorted(missing)}")
        return cls(**settings)


@dataclass(frozen=True)
class RelaxationRecord:
    """One attempted WBM relaxation, including failures for complete coverage.

    The defaults describe a failed attempt; successful relaxations set them all.
    ``run_time_sec`` is the attempt's wall time and the memory fields the segment's
    peaks up to it (runs.memory_peaks, RSS includes loading WBM), so a
    later-killed segment's cost still counts after resuming. ``converged`` is None for
    custom relaxations that report only a step count.
    """

    material_id: str
    structure: dict[str, Any] | None = None
    energy: float | None = None
    converged: bool | None = False
    n_steps: int = 0
    error: str | None = None
    run_time_sec: float = 0.0
    max_rss_gb: float | None = None
    max_gpu_mem_gb: float | None = None
    gpu_mem_in_use_gb: float | None = None


@dataclass(frozen=True)
class ShardHeader:
    """Immutable metadata identifying one deterministic discovery shard."""

    model_key: str
    shard_index: int
    n_shards: int
    assigned_material_ids: tuple[str, ...]
    dataset_size: int
    dataset_id_hash: str
    settings: RelaxationSettings
    schema_version: int = DISCOVERY_SHARD_SCHEMA_VERSION


@dataclass
class ShardSegment:
    """One execution (OS process) of a resumable shard: its segment_start runtime
    (calculators.load_calculator) and the records it wrote.
    """

    runtime: dict[str, Any]
    material_ids: list[str] = field(default_factory=list)

    def cost_unit(
        self, records_by_id: Mapping[str, RelaxationRecord]
    ) -> dict[str, Any]:
        """Merge unit: runtime, summed record run time, final memory peaks."""
        records = [records_by_id[material_id] for material_id in self.material_ids]
        return {
            **self.runtime,
            "run_time_sec": sum(rec.run_time_sec for rec in records),
            "max_rss_gb": records[-1].max_rss_gb,
            "max_gpu_mem_gb": records[-1].max_gpu_mem_gb,
            "gpu_mem_in_use_gb": max(
                (
                    rec.gpu_mem_in_use_gb
                    for rec in records
                    if rec.gpu_mem_in_use_gb is not None
                ),
                default=None,
            ),
        }


@dataclass(frozen=True)
class LoadedShard:
    """Parsed shard header, records and execution segments."""

    header: ShardHeader
    records: tuple[RelaxationRecord, ...]
    segments: tuple[ShardSegment, ...]


@dataclass(frozen=True)
class MergedDiscoveryRun:
    """Strictly validated records and provenance from a complete shard set."""

    records: tuple[RelaxationRecord, ...]
    run_metadata: dict[str, Any]


@dataclass(frozen=True)
class DiscoveryArtifacts:
    """Final discovery prediction, geometry-optimization and run-info artifacts."""

    pred_file_path: str
    geo_opt_file_path: str
    run_info_path: str
    predictions: pd.DataFrame
    n_success: int
    n_failed: int


def load_wbm_atoms(
    model: CalcModel,
    *,
    dry_run: bool = False,
) -> dict[str, Atoms]:
    """Load WBM initial structures and optionally select a small smoke-test subset."""
    read_limit = 2048 if dry_run else None
    atoms_list = ase_atoms_from_zip(DataFiles.wbm_initial_atoms.path, limit=read_limit)
    atoms_by_id: dict[str, Atoms] = {}
    for atoms in atoms_list:
        material_id = material_id_from_atoms(atoms)
        if material_id in atoms_by_id:
            raise ValueError(f"Duplicate WBM structure {material_id!r}")
        atoms_by_id[material_id] = atoms

    expected_ids = list(map(str, load_df_wbm().index))
    if not dry_run:
        missing_ids = set(expected_ids) - set(atoms_by_id)
        extra_ids = set(atoms_by_id) - set(expected_ids)
        if missing_ids or extra_ids:
            raise ValueError(
                f"WBM atoms/summary coverage mismatch: {len(missing_ids)} missing, "
                f"{len(extra_ids)} extra"
            )
        return {material_id: atoms_by_id[material_id] for material_id in expected_ids}

    candidate_ids = [
        material_id
        for material_id in expected_ids
        if material_id in atoms_by_id
        and model_supports_elements(
            model, atoms_by_id[material_id].get_chemical_symbols()
        )
    ]
    selected_ids = candidate_ids[:DEFAULT_DRY_RUN_STRUCTURES]
    if not selected_ids:
        raise ValueError(f"No dry-run-compatible WBM structures found for {model}")
    return {material_id: atoms_by_id[material_id] for material_id in selected_ids}


def relax_atoms(
    atoms: Atoms,
    calculator: Calculator,
    settings: RelaxationSettings,
) -> RelaxationRecord:
    """Relax one structure with ASE and return a serializable success record."""
    material_id = material_id_from_atoms(atoms)
    atoms = atoms.copy()
    atoms.calc = calculator
    n_steps, converged = 0, False
    if settings.struct_optimizer == CUSTOM_OPTIMIZER:
        relaxer: Any = calculator  # ASE's Calculator type has no relax method
        result = relaxer.relax(atoms)
        # A custom optimizer with a stopping criterion can report convergence.
        if isinstance(result, tuple):
            n_steps, converged = result
        else:
            n_steps, converged = result, None
    elif settings.max_steps and settings.max_force:
        filter_cls = resolve_cell_filter(settings.cell_filter)
        # Any: ASE's optimizers are annotated for Atoms only but also take a Filter
        relax_target: Any = atoms if filter_cls is None else filter_cls(atoms)
        optimizer_cls = resolve_optimizer(settings.struct_optimizer)
        optimizer = optimizer_cls(relax_target, logfile=None)
        converged = run_optimizer(
            optimizer,
            atoms,
            max_force=settings.max_force,
            max_stress=settings.max_stress,
            max_steps=settings.max_steps,
        )
        n_steps = optimizer.get_number_of_steps()

    energy = float(atoms.get_potential_energy())
    if not np.isfinite(energy):
        raise ValueError(f"{material_id} produced non-finite energy {energy}")
    # verbosity=0 halves the file by skipping Cartesian coordinates and lattice
    # parameters, which follow from the matrix and fractional coordinates
    relaxed = AseAtomsAdaptor.get_structure(atoms)
    structure = relaxed.as_dict(verbosity=0)
    # verbosity=0 also omits explicit labels, even on disordered sites.
    for site, data in zip(relaxed, structure["sites"], strict=True):
        if site.label != site.species_string:
            data["label"] = site.label
    return RelaxationRecord(
        material_id=material_id,
        structure=structure,
        energy=energy,
        converged=converged,
        n_steps=n_steps,
    )


def _append_shard_event(shard_path: str, event: Mapping[str, Any]) -> None:
    """Append and fsync one JSONL event. Non-serializable or non-finite values raise
    TypeError or ValueError before anything is written.
    """
    line = json.dumps(json_ready(event, nan_to_none=False), allow_nan=False)
    with open(shard_path, mode="a", encoding="utf-8") as file:
        file.write(f"{line}\n")
        file.flush()
        os.fsync(file.fileno())


def read_discovery_shard(shard_path: str) -> LoadedShard:
    """Read one discovery JSONL shard."""
    with open(shard_path, encoding="utf-8") as file:
        try:
            # parsed as one array so errors name the file's line
            header_event, *events = json.loads(f"[{','.join(file)}]")
        except ValueError as exc:
            raise ValueError(
                f"Empty, malformed or interrupted shard {shard_path}: {exc}"
            ) from None
    if header_event.pop("type", None) != "header":
        raise ValueError(f"First event in {shard_path} must be a header")
    if (version := header_event["schema_version"]) != DISCOVERY_SHARD_SCHEMA_VERSION:
        raise ValueError(
            f"Unsupported discovery shard schema {version}, "
            f"expected {DISCOVERY_SHARD_SCHEMA_VERSION}"
        )
    header_event["settings"] = RelaxationSettings(**header_event["settings"])
    header_event["assigned_material_ids"] = tuple(header_event["assigned_material_ids"])

    records: list[RelaxationRecord] = []
    segments: list[ShardSegment] = []
    for event in events:
        if (event_type := event.pop("type", None)) == "segment_start":
            segments.append(ShardSegment(runtime=event["runtime"]))
        elif event_type == "record" and segments:
            records.append(RelaxationRecord(**event))
            segments[-1].material_ids.append(records[-1].material_id)
        else:
            raise ValueError(f"Unexpected shard event {event_type!r} in {shard_path}")
    if len(records) != len({record.material_id for record in records}):
        raise ValueError(f"Duplicate material records in {shard_path}")
    return LoadedShard(ShardHeader(**header_event), tuple(records), tuple(segments))


def run_discovery_shard(
    *,
    calculator: Calculator,
    model: CalcModel,
    atoms_by_id: Mapping[str, Atoms],
    assigned_material_ids: Sequence[str],
    shard_path: str,
    shard_index: int,
    n_shards: int,
    settings: RelaxationSettings,
    dataset_material_ids: Sequence[str],
    runtime: Mapping[str, Any],
) -> LoadedShard:
    """Run or resume one shard, appending a durable record after each structure.

    Each execution appends a ``segment_start`` event holding ``runtime``
    (calculators.load_calculator), then records with their run time
    and memory peaks. A resume under other run labels than an earlier segment's
    raises (runs.check_resume_labels).

    A lock file serializes concurrent writers (e.g. duplicate sbatch submissions or
    a Slurm requeue overlapping a lingering process), which would otherwise
    interleave duplicate records and poison the shard for every later read.
    """
    header = ShardHeader(
        model_key=model_key_of(model),
        shard_index=shard_index,
        n_shards=n_shards,
        assigned_material_ids=tuple(assigned_material_ids),
        dataset_size=len(dataset_material_ids),
        dataset_id_hash=material_id_hash(dataset_material_ids),
        settings=settings,
    )
    os.makedirs(os.path.dirname(shard_path), exist_ok=True)
    with FileLock(f"{shard_path}.lock"):
        # every append ends in a newline, so cut off an interrupted one
        with open(shard_path, mode="ab+") as file:
            file.seek(0)
            file.truncate(file.read().rfind(b"\n") + 1)
        if os.path.getsize(shard_path) == 0:
            _append_shard_event(shard_path, {"type": "header", **asdict(header)})
        existing_shard = read_discovery_shard(shard_path)
        if existing_shard.header != header:
            raise ValueError(
                f"Existing shard header in {shard_path} does not match this run"
            )

        completed_ids = {record.material_id for record in existing_shard.records}
        if unexpected_ids := completed_ids - set(assigned_material_ids):
            raise ValueError(
                f"Shard contains unassigned records: {sorted(unexpected_ids)}"
            )

        pending_ids = [
            material_id
            for material_id in assigned_material_ids
            if material_id not in completed_ids
        ]
        if not pending_ids:
            return existing_shard
        # every segment that wrote records must share the run labels (versions too,
        # so a resume after the env re-resolved fails now, not at the final merge)
        for idx, segment in enumerate(existing_shard.segments):
            if segment.material_ids:
                check_resume_labels(segment.runtime, runtime, f"{shard_path} {idx=}")

        if settings.struct_optimizer == CUSTOM_OPTIMIZER and not callable(
            getattr(calculator, "relax", None)
        ):
            raise TypeError(f"{model} needs a calculator with a relax method")
        reset_gpu_peak_memory(runtime)
        _append_shard_event(
            shard_path, {"type": "segment_start", "runtime": dict(runtime)}
        )
        for material_id in tqdm(pending_ids, desc=f"{model} discovery shard"):
            start_time = time.perf_counter()
            try:
                record = relax_atoms(atoms_by_id[material_id], calculator, settings)
            except Exception as exc:  # noqa: BLE001 - every failure needs a record
                record = RelaxationRecord(
                    material_id=material_id, error=f"{type(exc).__name__}: {exc}"
                )
                print(f"Failed to relax {material_id}: {record.error}")
            # a broken relax method must stop the run, not fail every structure
            if not isinstance(record.n_steps, Integral):
                raise TypeError(
                    f"{model} relax returned {record.n_steps!r}, not an int"
                )
            cost = {
                "run_time_sec": round(time.perf_counter() - start_time, 3),
                # failures may legitimately never reach the GPU
                **memory_peaks(runtime, calculator, succeeded=record.error is None),
            }
            record = replace(record, **cost)
            try:
                _append_shard_event(shard_path, {"type": "record", **asdict(record)})
            except (TypeError, ValueError) as exc:
                # a non-JSON-serializable relaxed structure must not become a poison
                # pill that crashes this run and every resume at the same material
                error = f"unserializable relaxation record: {type(exc).__name__}: {exc}"
                record = replace(RelaxationRecord(material_id, error=error), **cost)
                print(f"Failed to serialize {material_id}: {record.error}")
                _append_shard_event(shard_path, {"type": "record", **asdict(record)})
        return read_discovery_shard(shard_path)


def merge_discovery_shards(
    shard_paths: Sequence[str],
    *,
    model: CalcModel,
    expected_material_ids: Sequence[str],
) -> MergedDiscoveryRun:
    """Strictly merge shards, rejecting duplicate, missing, or foreign materials."""
    if not shard_paths:
        raise ValueError("No discovery shard files supplied")
    shards = [read_discovery_shard(path) for path in sorted(shard_paths)]
    expected_ids = tuple(map(str, expected_material_ids))
    # shards of one run differ only in their index and materials
    run_header = replace(
        shards[0].header,
        model_key=model_key_of(model),
        dataset_size=len(expected_ids),
        dataset_id_hash=material_id_hash(expected_ids),
    )
    expected_indices = list(range(run_header.n_shards))
    shard_indices = sorted(shard.header.shard_index for shard in shards)
    if shard_indices != expected_indices:
        raise ValueError(
            f"Expected shard indices {expected_indices}, got {shard_indices}"
        )

    records_by_id: dict[str, RelaxationRecord] = {}
    for shard in shards:
        header = shard.header
        expected = replace(
            run_header,
            shard_index=header.shard_index,
            assigned_material_ids=header.assigned_material_ids,
        )
        if diff := {
            key: (val, vars(header)[key])
            for key, val in vars(expected).items()
            if vars(header)[key] != val
        }:
            raise ValueError(
                f"Inconsistent shard metadata for shard {header.shard_index} "
                f"(expected, got): {diff}"
            )
        assigned_set = set(header.assigned_material_ids)
        record_ids = {record.material_id for record in shard.records}
        if record_ids != assigned_set:
            raise ValueError(
                f"Shard {header.shard_index} records do not match assignment: "
                f"missing={sorted(assigned_set - record_ids)}, "
                f"extra={sorted(record_ids - assigned_set)}"
            )
        for record in shard.records:
            if record.material_id in records_by_id:
                raise ValueError(f"Duplicate material record {record.material_id!r}")
            records_by_id[record.material_id] = record

    if diff := set(expected_ids) ^ set(records_by_id):
        raise ValueError(
            f"Shards don't match expected WBM coverage, differing in {sorted(diff)}"
        )

    # one merge unit per execution segment that wrote records
    cost_units = [
        segment.cost_unit(records_by_id)
        for shard in shards
        for segment in shard.segments
        if segment.material_ids
    ]
    run_metadata = merge_audit_metadata(cost_units, strict=True)
    run_metadata |= {
        "model_key": run_header.model_key,
        "n_shards": run_header.n_shards,
        "n_structures": len(expected_ids),
        "settings": asdict(run_header.settings),
    }
    records = tuple(records_by_id[material_id] for material_id in expected_ids)
    return MergedDiscoveryRun(records, run_metadata)


def _load_wbm_entries(material_ids: Sequence[str]) -> dict[str, ComputedStructureEntry]:
    """Load WBM entries by material ID, subsetting before expensive CSE hydration."""
    path = DataFiles.wbm_computed_structure_entries.path
    # Dry runs and small samples need only a few rows of the 256k-entry archive.
    if len(material_ids) <= 1000:
        remaining = set(material_ids)
        sample = {}
        with gzip.open(path, "rb") as stream:
            for line in stream:
                row = json.loads(line)
                if (mat_id := row[Key.mat_id]) in remaining:
                    sample[mat_id] = ComputedStructureEntry.from_dict(
                        row[Key.computed_structure_entry]
                    )
                    remaining.remove(mat_id)
                if not remaining:
                    break
        if remaining:
            raise KeyError(f"Missing WBM entries: {sorted(remaining)}")
        return sample
    df_wbm_cse = pd.read_json(path, lines=True).set_index(Key.mat_id)
    entries = df_wbm_cse.loc[list(material_ids), Key.computed_structure_entry]
    return {
        material_id: ComputedStructureEntry.from_dict(entry)
        for material_id, entry in tqdm(entries.items(), desc="Hydrating WBM entries")
    }


def write_discovery_artifacts(
    merged_run: MergedDiscoveryRun,
    *,
    pred_file_path: str,
    geo_opt_file_path: str,
    apply_mp2020: bool,
) -> DiscoveryArtifacts:
    """Write canonical prediction CSV and JSONL, MP2020-correcting energies if asked.

    apply_mp2020=False is for models trained on MP2020-corrected targets (YAML
    mp2020_corrected_targets): their predicted energies already include corrections,
    so WBM entries are neither loaded nor corrected and corrected_energy = energy.

    Corrections use the model's relaxed structure, not DFT's: O-O distances decide
    between the oxide, peroxide and superoxide corrections, and a real screening
    campaign has no DFT structure.
    """
    from matbench_discovery.formation_energy import calc_energy_from_e_refs
    from matbench_discovery.metrics.discovery import ENERGY_DECIMALS

    df_summary = load_df_wbm()
    entries = {}  # WBM entries carry the inputs of the MP2020 correction
    if apply_mp2020:
        entries = _load_wbm_entries(
            [
                record.material_id
                for record in merged_run.records
                if record.error is None
            ]
        )
    ref_energies = wbm_elemental_ref_energies()
    compatibility = MaterialsProject2020Compatibility()
    output_rows: dict[str, dict[str, Any]] = {}
    geo_opt_rows: list[dict[str, Any]] = []
    for record in merged_run.records:
        row = output_rows[record.material_id] = {
            "energy": record.energy,
            "corrected_energy": np.nan,
            Key.e_form_pred: np.nan,
            "converged": record.converged,
            "n_steps": record.n_steps,
            "error": record.error,
        }
        if record.structure is None or record.energy is None:
            continue
        corrected_energy = record.energy
        if apply_mp2020:
            entry = entries[record.material_id]
            entry._energy = record.energy  # noqa: SLF001
            entry._structure = Structure.from_dict(record.structure)  # noqa: SLF001
            processed_entry = compatibility.process_entry(entry, clean=True)
            if processed_entry is None:
                row["error"] = "MP2020 compatibility rejected entry"
                continue
            corrected_energy = float(processed_entry.energy)

        formula = str(df_summary.loc[record.material_id, Key.formula])
        row["corrected_energy"] = corrected_energy
        row[Key.e_form_pred] = calc_energy_from_e_refs(
            formula, ref_energies=ref_energies, total_energy=corrected_energy
        )
        geo_opt_rows.append(
            {
                Key.mat_id: record.material_id,
                Key.structure: record.structure,
                "energy": record.energy,
                "converged": record.converged,
                "n_steps": record.n_steps,
                "run_time_sec": record.run_time_sec,
            }
        )

    df_predictions = pd.DataFrame.from_dict(output_rows, orient="index")
    df_predictions.index.name = Key.mat_id
    # Match the WBM summary's reference energies and formation-energy grid.
    df_predictions[Key.e_form_pred] = df_predictions[Key.e_form_pred].round(
        ENERGY_DECIMALS
    )
    run_info_path = (
        f"{pred_file_path.removesuffix('.gz').removesuffix('.csv')}-run-info.json"
    )
    os.makedirs(os.path.dirname(pred_file_path) or ".", exist_ok=True)
    # pandas infers gzip from the .gz suffix; index.name is already Key.mat_id
    df_predictions[[Key.e_form_pred]].to_csv(pred_file_path)
    write_geo_opt_file(geo_opt_file_path, geo_opt_rows)

    # merged cost + audit provenance, so the YAML cost block is artifact-backed
    atomic_write_json(
        run_info_path, {"run_metadata": merged_run.run_metadata}, indent=2
    )

    return DiscoveryArtifacts(
        pred_file_path=pred_file_path,
        geo_opt_file_path=geo_opt_file_path,
        run_info_path=run_info_path,
        predictions=df_predictions,
        n_success=len(geo_opt_rows),
        n_failed=len(merged_run.records) - len(geo_opt_rows),
    )
