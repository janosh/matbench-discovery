"""One Parquet row per material, with a suffix for precision-dependent fields."""

import csv
import gzip
from collections.abc import Mapping
from typing import Final

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from pyarrow import csv as arrow_csv

from matbench_discovery import atomic_output_path
from matbench_discovery.model_yaml import symprec_key

SYMPRECS: Final = (1e-2, 1e-5)
_SHARED = {"material_id", "angle_tolerance", "structure_rmsd_vs_dft", "max_pair_dist"}
# BOWSR has decimal differences, most models integer ones. Infer numbers only
# for known measures. Unknown text may look like an ID or a null token.
_NUMERIC = {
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


def _read_csv(path: str, columns: list[str] | None = None) -> pa.Table:
    """Parse published CSVs identically for scoring and migration."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        header = next(csv.reader(stream))
    if len(header) != len(set(header)):
        raise ValueError(f"Duplicate symmetry CSV columns in {path}")
    return arrow_csv.read_csv(
        path,
        read_options=arrow_csv.ReadOptions(use_threads=False),
        convert_options=arrow_csv.ConvertOptions(
            include_columns=columns,
            column_types=dict.fromkeys(set(header) - _NUMERIC, pa.string()),
            null_values=[""],
        ),
    )


def _validate_table(table: pa.Table, symprec: float) -> None:
    """Reject ambiguous IDs and mislabeled precision columns before scoring."""
    ids = table["material_id"]
    if (
        not len(ids)
        or ids.null_count
        or len(ids.unique()) != len(ids)
        or ids.index("").as_py() >= 0
    ):
        raise ValueError("Expected unique non-null material_id values")
    if table["symprec"].unique().to_pylist() != [symprec]:
        raise ValueError(f"Expected {symprec_key(symprec)} in every row")


def _label(field: str, symprec: float) -> str:
    return field if field in _SHARED else f"{field}@{symprec_key(symprec)}"


def _project(path: str, symprec: float, columns: list[str] | None = None) -> pa.Table:
    """Restore one precision's column names and order."""
    suffix = f"@{symprec_key(symprec)}"
    with pq.ParquetFile(path) as parquet:
        names = parquet.schema_arrow.names
        labels = {
            key.removesuffix(suffix): key
            for key in names
            if key in _SHARED or key.endswith(suffix)
        }
        expected = dict.fromkeys(
            _label(key, prec) for key in labels for prec in SYMPRECS
        )
        if "symprec" not in labels or list(expected) != names:
            raise ValueError(f"Expected paired symmetry columns in {path}")
        fields = list(labels) if columns is None else columns
        selected = [labels[field] for field in fields]
        return parquet.read(columns=selected, use_threads=False).rename_columns(fields)


def read_symmetry_file(
    path: str, symprec: float, *, columns: tuple[str, ...] | None = None
) -> pd.DataFrame:
    """Read selected fields of one model analysis, indexed by material ID."""
    if symprec not in SYMPRECS:
        raise ValueError(f"Unknown symmetry precision {symprec}")
    fields = None
    if columns is not None:
        fields = list(dict.fromkeys(("material_id", "symprec", *columns)))
    if path.endswith(".csv.gz"):
        table = _read_csv(path, fields)
    elif path.endswith(".parquet"):
        table = _project(path, symprec, fields)
    else:
        raise ValueError(f"Expected a symmetry Parquet or CSV file, got {path!r}")
    _validate_table(table, symprec)
    frame = table.to_pandas(use_threads=False).set_index("material_id")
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
    fields = tables[SYMPRECS[0]].column_names
    for symprec, table in tables.items():
        _validate_table(table, symprec)
        if table.column_names != fields:
            raise ValueError(
                "Symmetry tables must have the same columns in the same order"
            )
    columns: dict[str, pa.ChunkedArray] = {}
    for key in fields:
        for prec in SYMPRECS:
            columns.setdefault(_label(key, prec), tables[prec][key])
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
            restored = _project(tmp_path, symprec)
            if original.column_names != restored.column_names:
                raise ValueError(f"Symmetry columns changed in {dest}")
            for key in original.column_names:
                if not _identical(original[key], restored[key]):
                    raise ValueError(
                        f"Round trip found differing {key!r} for {symprec=}"
                    )


def write_symmetry_file(analyses: Mapping[float, pd.DataFrame], dest: str) -> None:
    """Store fresh symmetry results with native integer, float and list fields."""
    tables = {
        prec: pa.Table.from_pandas(frame.reset_index(), preserve_index=False)
        for prec, frame in analyses.items()
    }
    _write_tables(tables, dest)


def repack_symmetry_files(sources: Mapping[float, str], dest: str) -> None:
    """Convert both published CSVs without parsing floats through pandas."""
    _write_tables({prec: _read_csv(path) for prec, path in sources.items()}, dest)
