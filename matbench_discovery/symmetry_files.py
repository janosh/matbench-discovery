"""One Parquet row per material, with a suffix for precision-dependent fields."""

from collections.abc import Mapping
from typing import Final

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from matbench_discovery import atomic_output_path
from matbench_discovery.model_yaml import symprec_key

SYMPRECS: Final = (1e-2, 1e-5)
_SHARED = {"material_id", "angle_tolerance", "structure_rmsd_vs_dft", "max_pair_dist"}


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
    table = _project(path, symprec, fields)
    _validate_table(table, symprec)
    frame = table.to_pandas(use_threads=False).set_index("material_id")
    return frame if columns is None else frame[list(columns)]


def verify_symmetry_file(path: str) -> list[str]:
    """Check both projections and return the shared row order for range readers."""
    with pq.ParquetFile(path) as parquet:
        for field in ("material_id", "structure_rmsd_vs_dft"):
            idx = parquet.schema.names.index(field)
            for group in range(parquet.num_row_groups):
                if not parquet.metadata.row_group(group).column(idx).has_offset_index:
                    raise ValueError(f"Missing Parquet offset index for {field}")
    tables = {prec: _project(path, prec) for prec in SYMPRECS}
    for prec, table in tables.items():
        _validate_table(table, prec)
    return tables[SYMPRECS[0]]["material_id"].to_pylist()


def _identical(left: pa.ChunkedArray, right: pa.ChunkedArray) -> bool:
    """Arrow checks type, validity and values but considers -0.0 equal to 0.0."""
    return left.equals(right) and (
        not pa.types.is_floating(left.type)
        or np.array_equal(np.signbit(left.to_numpy()), np.signbit(right.to_numpy()))
    )


def write_symmetry_file(analyses: Mapping[float, pd.DataFrame], dest: str) -> None:
    """Keep prediction order so each geometry block maps to the same Parquet rows."""
    tables = {
        prec: pa.Table.from_pandas(frame.reset_index(), preserve_index=False)
        for prec, frame in analyses.items()
    }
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
        first, second = (tables[prec][key] for prec in SYMPRECS)
        if key in _SHARED and not _identical(first, second):
            raise ValueError(f"Precisions have differing {key!r}")
        for prec in SYMPRECS:
            columns.setdefault(_label(key, prec), tables[prec][key])
    table = pa.table(columns)
    # Write small pages with a page index, then reread every column before installing.
    if not dest.endswith(".parquet"):
        raise ValueError(f"Expected a .parquet destination, got {dest!r}")
    floats = [
        name for name in table.column_names if pa.types.is_floating(table[name].type)
    ]
    with atomic_output_path(dest) as tmp_path:
        pq.write_table(
            table,
            tmp_path,
            compression="zstd",
            compression_level=7,
            # Let range readers seek to small pages without splitting the row group.
            write_page_index=True,
            data_page_size=16 * 1024,
            use_byte_stream_split=floats,
            use_dictionary=[
                name
                for name in table.column_names
                if name != "material_id" and name not in floats
            ],
        )
        restored = pq.read_table(tmp_path)
        if restored.schema != table.schema or not all(
            _identical(table[name], restored[name]) for name in table.column_names
        ):
            raise ValueError(f"Parquet round trip changed {dest}")
