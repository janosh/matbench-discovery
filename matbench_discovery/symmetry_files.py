"""Paired model symmetry tables, one row per material at both precisions.

Read with any Parquet reader. Shared fields keep their names. Other fields carry
an @symprec=1e-2 or @symprec=1e-5 suffix. No external schema or lookup is needed.
"""

import csv
import gzip
from typing import TYPE_CHECKING, Final

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from pyarrow import csv as arrow_csv

from matbench_discovery import atomic_output_path
from matbench_discovery.model_yaml import symprec_key

if TYPE_CHECKING:
    from collections.abc import Mapping

SYMPRECS: Final = (1e-2, 1e-5)
_SHARED: Final = frozenset(
    {"material_id", "angle_tolerance", "structure_rmsd_vs_dft", "max_pair_dist"}
)


def _validate_table(table: pa.Table, symprec: float) -> None:
    """Reject ambiguous IDs and mislabeled precision columns before scoring."""
    ids = table["material_id"]
    if not len(ids) or ids.null_count or len(ids.unique()) != len(ids):
        raise ValueError("Expected unique non-null material_id values")
    values = table["symprec"]
    if values.unique().to_pylist() != [symprec]:
        raise ValueError(f"Expected {symprec_key(symprec)} in every row")


def _read_table(
    path: str,
    symprec: float,
    usecols: list[str] | None = None,
) -> pa.Table:
    """Project one precision, restoring its original column names and order."""
    suffix = f"@{symprec_key(symprec)}"
    with pq.ParquetFile(path) as parquet:
        names = parquet.schema_arrow.names
        columns = [key for key in names if key in _SHARED or key.endswith(suffix)]
        expected = {
            f"{key.removesuffix(suffix)}@{symprec_key(prec)}"
            for key in columns
            if key not in _SHARED
            for prec in SYMPRECS
        }
        if set(names) - _SHARED != expected or f"symprec{suffix}" not in columns:
            raise ValueError(f"Expected paired symmetry columns in {path}")
        if usecols is not None:
            columns = [key for key in columns if key.removesuffix(suffix) in usecols]
        table = parquet.read(columns=columns, use_threads=False)
    return table.rename_columns([key.removesuffix(suffix) for key in columns])


def read_symmetry_file(
    path: str, symprec: float, *, columns: tuple[str, ...] | None = None
) -> pd.DataFrame:
    """Read selected fields of one model analysis, indexed by material ID."""
    if symprec not in SYMPRECS:
        raise ValueError(f"Unknown symmetry precision {symprec}")
    usecols = ["material_id", "symprec", *columns] if columns is not None else None
    if path.endswith(".csv.gz"):
        frame = pd.read_csv(path, index_col="material_id", usecols=usecols)
        if not frame["symprec"].eq(symprec).all():
            raise ValueError(f"Expected {symprec_key(symprec)} in {path}")
    elif path.endswith(".parquet"):
        table = _read_table(path, symprec, usecols)
        _validate_table(table, symprec)
        frame = table.to_pandas(use_threads=False).set_index("material_id")
    else:
        raise ValueError(f"Expected a symmetry Parquet or CSV file, got {path!r}")
    return frame if columns is None else frame[list(columns)]


def _identical(left: pa.ChunkedArray, right: pa.ChunkedArray) -> bool:
    """Arrow checks type, validity and values but considers -0.0 equal to 0.0."""
    return left.equals(right) and (
        not pa.types.is_floating(left.type)
        or np.array_equal(np.signbit(left.to_numpy()), np.signbit(right.to_numpy()))
    )


def _write_tables(tables: Mapping[float, pa.Table], dest: str) -> None:
    """Only replace the destination after both projections round-trip exactly."""
    if not dest.endswith(".parquet"):
        raise ValueError(f"Expected a .parquet destination, got {dest!r}")
    if set(tables) != set(SYMPRECS):
        raise ValueError(f"Expected both symmetry precisions {SYMPRECS}")
    left, right = (tables[prec] for prec in SYMPRECS)
    if left.column_names != right.column_names:
        raise ValueError("Symmetry tables must have the same columns in the same order")
    for symprec, table in tables.items():
        _validate_table(table, symprec)
    columns = {}
    for key in left.column_names:
        if key in _SHARED:
            if not _identical(left[key], right[key]):
                raise ValueError(f"Cannot share differing {key!r} between precisions")
            columns[key] = left[key]
        else:
            for symprec in SYMPRECS:
                columns[f"{key}@{symprec_key(symprec)}"] = tables[symprec][key]
    floats = [key for key, col in columns.items() if pa.types.is_floating(col.type)]
    with atomic_output_path(dest) as tmp_path:
        pq.write_table(
            pa.table(columns),
            tmp_path,
            compression="zstd",
            compression_level=7,
            use_byte_stream_split=floats,
            use_dictionary=[
                key for key in columns if key != "material_id" and key not in floats
            ],
        )
        for symprec, original in tables.items():
            restored = _read_table(tmp_path, symprec)
            if original.column_names != restored.column_names or any(
                not _identical(original[key], restored[key])
                for key in original.column_names
            ):
                raise ValueError(f"Symmetry round-trip failed for {symprec=} in {dest}")


def write_symmetry_file(analyses: Mapping[float, pd.DataFrame], dest: str) -> None:
    """Store fresh symmetry results with native integer, float and list fields."""
    tables = {
        prec: pa.Table.from_pandas(frame.reset_index(), preserve_index=False)
        for prec, frame in analyses.items()
    }
    _write_tables(tables, dest)


def repack_symmetry_files(sources: Mapping[float, str], dest: str) -> None:
    """Convert both published CSVs without parsing floats through pandas."""
    # BOWSR uses decimal differences, most models integer ones. Only infer
    # numbers for known measures. Unknown text may look like an ID or null token.
    numeric = {
        "spg_num",
        "hall_num",
        "n_sym_ops",
        "n_rot_syms",
        "n_trans_syms",
        "symprec",
        "angle_tolerance",
        "spg_num_diff",
        "n_sym_ops_diff",
        "structure_rmsd_vs_dft",
        "max_pair_dist",
    }
    tables = {}
    for prec, path in sources.items():
        with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
            header = next(csv.reader(stream))
        if len(header) != len(set(header)):
            raise ValueError(f"Duplicate symmetry CSV columns in {path}")
        tables[prec] = arrow_csv.read_csv(
            path,
            read_options=arrow_csv.ReadOptions(use_threads=False),
            convert_options=arrow_csv.ConvertOptions(
                column_types=dict.fromkeys(set(header) - numeric, pa.string()),
                null_values=[""],
                strings_can_be_null=False,
            ),
        )
    _write_tables(tables, dest)
