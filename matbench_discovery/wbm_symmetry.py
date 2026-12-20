"""Shared starting and DFT-relaxed WBM symmetry reference, keyed by material ID."""

import gzip
import importlib.metadata
import io
import json
import os
from concurrent.futures import ProcessPoolExecutor
from itertools import batched

import moyopy
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from moyopy.interface import MoyoAdapter
from pymatgen.core import Structure

from matbench_discovery import atomic_output_path
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.model_yaml import symprec_key
from matbench_discovery.symmetry_files import SYMPRECS

TOLERANCES = (1e-5, 1e-4, 1e-3, 1e-2, 1e-1)
SOURCES = (DataFiles.wbm_initial_structures, DataFiles.wbm_computed_structure_entries)
MOYO_VERSION = importlib.metadata.version("moyopy")


def symmetry_scan(structure: Structure) -> list[moyopy.MoyoDataset]:
    """Run independent searches at each requested tolerance in the scoring setting."""
    cell = MoyoAdapter.from_structure(structure)
    setting = moyopy.Setting.spglib()
    return [
        moyopy.MoyoDataset(cell, symprec=prec, setting=setting) for prec in TOLERANCES
    ]


def _reference_batch(lines: tuple[bytes, ...]) -> pa.Table:
    """Parse WBM entries with the same JSON reader used for RMSD scoring."""
    records = pd.read_json(io.BytesIO(b"".join(lines)), lines=True, orient="records")
    initial = "initial_structure" in records
    structures = (
        records.initial_structure
        if initial
        else records.computed_structure_entry.str["structure"]
    )
    prefix = "init_" if initial else ""
    rows = []
    for material_id, structure in zip(records.material_id, structures, strict=True):
        row = {"material_id": material_id}
        try:
            datasets = symmetry_scan(Structure.from_dict(structure))
        except Exception as exc:
            exc.add_note(f"{material_id=} {initial=}")
            raise
        for prec, dataset in zip(TOLERANCES, datasets, strict=True):
            suffix = f"@{symprec_key(prec)}"
            row[f"{prefix}spg_num{suffix}"] = dataset.number
            row[f"{prefix}effective_symprec{suffix}"] = dataset.symprec
            if prec in SYMPRECS:
                row[f"{prefix}n_sym_ops{suffix}"] = dataset.operations.num_operations
                row[f"{prefix}n_orbits{suffix}"] = len(set(dataset.orbits))
                row[f"{prefix}hall_num{suffix}"] = dataset.hall_number
                row[f"{prefix}wyckoff_symbols{suffix}"] = dataset.wyckoffs
        rows.append(row)
    return pa.Table.from_pylist(rows)


def _metadata() -> dict[bytes, bytes]:
    return {
        b"moyopy": MOYO_VERSION.encode(),
        b"setting": b"spglib",
        b"symprec_unit": b"angstrom",
        **{
            source.name.encode(): source.yaml[source.name]["md5"].encode()
            for source in SOURCES
        },
    }


def write_reference(path: str, workers: int) -> None:
    """Build a bounded-memory, indexed Parquet without overwriting an existing file."""
    if os.path.isfile(path):
        raise FileExistsError(f"Refusing to overwrite {path}")
    tables = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for source in SOURCES:
            with gzip.open(source.path, "rb") as stream:
                batches = pool.map(
                    _reference_batch,
                    batched(stream, 1024, strict=False),
                    buffersize=2 * workers,
                )
                tables.append(pa.concat_tables(list(batches)))
    initial, dft = tables
    ids = pd.Index(dft["material_id"])
    starts = pd.Index(initial["material_id"])
    if (
        not ids.is_unique
        or not starts.is_unique
        or not ids.sort_values().equals(starts.sort_values())
    ):
        raise ValueError("Expected identical unique initial and DFT material IDs")
    initial = initial.take(starts.get_indexer(ids))
    table = pa.table(
        {
            name: frame[name]
            for frame in (dft, initial.drop(["material_id"]))
            for name in frame.column_names
        },
        metadata=_metadata(),
    )
    with atomic_output_path(path, overwrite=False) as tmp_path:
        pq.write_table(
            table,
            tmp_path,
            compression="zstd",
            compression_level=7,
            write_page_index=True,
            data_page_size=16384,
            write_page_checksum=True,
        )
        # Parquet standardizes nested list child names from item to element.
        restored = pq.read_table(tmp_path, page_checksum_verification=True)
        if (
            not restored.equals(table)
            or restored.schema.metadata != table.schema.metadata
        ):
            raise ValueError("WBM symmetry reference failed Parquet round trip")


def load_reference(
    precisions: tuple[float, ...] = SYMPRECS,
) -> dict[float, pd.DataFrame]:
    """Project just the columns needed for scoring and diagnostics."""
    if unknown := set(precisions) - set(TOLERANCES):
        raise ValueError(f"Unsupported symmetry tolerances {unknown}")
    path = DataFiles.wbm_symmetry.path
    with pq.ParquetFile(path, page_checksum_verification=True) as parquet:
        # Scores must use the registered sources and the installed moyopy.
        metadata = parquet.schema_arrow.metadata or {}
        if {key: metadata.get(key) for key in _metadata()} != _metadata():
            raise ValueError(
                f"{path} was built from other sources or moyopy, register a "
                f"reference built with write_reference() and moyopy {MOYO_VERSION}"
            )
        frames = {}
        for prec in precisions:
            keys = [Key.init_spg_num, Key.spg_num]
            if prec in SYMPRECS:
                keys.append(Key.n_sym_ops)
            columns = [f"{key}@{symprec_key(prec)}" for key in keys]
            table = parquet.read(columns=["material_id", *columns])
            frames[prec] = (
                table.rename_columns(["material_id", *keys])
                .to_pandas()
                .set_index(Key.mat_id)
            )
    return frames


def scan_model(path: str, ids: pd.Index) -> tuple[pd.DataFrame, int]:
    """Scan only the selected WBM IDs, retaining the same rows at every tolerance."""
    wanted = set(ids)
    groups = {}
    overlaps = set()
    with gzip.open(path, "rb") as stream:
        for line in stream:
            record = json.loads(line)
            material_id = record["material_id"]
            if material_id not in wanted:
                continue
            if material_id in groups or material_id in overlaps:
                raise ValueError(f"Duplicate {material_id} in {path}")
            try:
                structure = Structure.from_dict(record["structure"])
                # Overlapping tolerance spheres make site assignment ambiguous and
                # can stall the symmetry search on collapsed cells. Keep a fixed
                # population across all five searches and report these exclusions.
                if len(structure.get_neighbor_list(2 * max(TOLERANCES))[0]):
                    overlaps.add(material_id)
                    continue
                datasets = symmetry_scan(structure)
            except Exception as exc:
                exc.add_note(f"{material_id=} {path=}")
                raise
            groups[material_id] = [dataset.number for dataset in datasets]
    return pd.DataFrame.from_dict(groups, orient="index", columns=TOLERANCES), len(
        overlaps
    )


def tolerance_metrics(
    predicted: pd.DataFrame, references: dict[float, pd.DataFrame]
) -> dict[str, list[int] | int]:
    """Count matches at each tolerance and the first, even if agreement is lost."""
    if predicted.empty or not predicted.index.is_unique:
        raise ValueError("Expected distinct sampled predictions")
    frames = [references[prec].loc[predicted.index] for prec in TOLERANCES]
    initial = np.column_stack([frame[Key.init_spg_num] for frame in frames])
    dft = np.column_stack([frame[Key.spg_num] for frame in frames])
    changed = initial != dft
    matches = predicted[list(TOLERANCES)].to_numpy() == dft
    stable = (np.ptp(initial, axis=1) == 0) & (np.ptp(dft, axis=1) == 0)
    return dict(
        n=len(matches),
        changed=changed.sum(axis=0).tolist(),
        recovered=(changed & matches).sum(axis=0).tolist(),
        preserved=(~changed & matches).sum(axis=0).tolist(),
        n_stable=int(stable.sum()),
        stable_matches=matches[stable].sum(axis=0).tolist(),
        first_match=(matches & (matches.cumsum(axis=1) == 1)).sum(axis=0).tolist(),
    )
