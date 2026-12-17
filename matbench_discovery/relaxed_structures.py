"""Indexed gzip JSON Lines of relaxed pymatgen structures.

The prediction stream is ordinary JSONL, with one independent gzip member per
256 rows. Store the lattice matrix and fractional coordinates at full precision.
Validate any submitted derived fields before omitting them.
"""

from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import math
import os
from bisect import bisect_left, bisect_right
from typing import TYPE_CHECKING, Any, Final

import numpy as np
import requests
from pymatgen.core import Structure

from matbench_discovery import atomic_output_path, file_digest

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator, Mapping

GEO_OPT_SCHEMA: Final = 2
MEMBER_ROWS: Final = 256
LATTICE_PARAMS: Final = ("a", "b", "c", "alpha", "beta", "gamma", "volume")
STRUCTURE_REF: Final = {"$ref": "#/structure"}


def geo_index_path(path: str) -> str:
    """Companion index for a gzip JSON Lines prediction file."""
    if not path.endswith(".jsonl.gz"):
        raise ValueError(f"Invalid geo-opt {path=}")
    return f"{path.removesuffix('.jsonl.gz')}-index.json.gz"


def _dump(value: object, *, sort: bool = False) -> bytes:
    return json.dumps(
        value, sort_keys=sort, separators=(",", ":"), allow_nan=False
    ).encode()


def _number(value: object) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(value)
    )


def _vector(vector: object) -> bool:
    return isinstance(vector, list) and len(vector) == 3 and all(map(_number, vector))


def _validate_structure(structure: dict[str, Any]) -> None:
    lattice, sites = structure["lattice"], structure["sites"]
    matrix = lattice["matrix"]
    if len(matrix) != 3 or not all(map(_vector, matrix)) or not sites:
        raise ValueError("invalid lattice matrix or empty sites")
    if "pbc" in lattice and (
        len(lattice["pbc"]) != 3
        or not all(isinstance(flag, bool) for flag in lattice["pbc"])
    ):
        raise ValueError("invalid pbc")
    for site in sites:
        if not _vector(site["abc"]) or ("xyz" in site and not _vector(site["xyz"])):
            raise ValueError("invalid site 'abc' or 'xyz'")
        if not isinstance(site.get("properties", {}), dict) or not site["species"]:
            raise ValueError("invalid site properties or empty species")
        for species in site["species"]:
            if (
                not species.get("element")
                or not _number(species["occu"])
                or not 0 < species["occu"] <= 1
            ):
                raise ValueError("invalid species")


def _compact_structure(structure: dict[str, Any]) -> dict[str, Any]:
    """Discard only checked, derived fields. Preserve all site and entry metadata."""
    _validate_structure(structure)
    lattice = structure["lattice"].copy()
    matrix = np.asarray(lattice["matrix"], dtype=float)
    volume = abs(np.linalg.det(matrix))
    if not volume or not math.isfinite(volume):
        raise ValueError("invalid or singular lattice")
    # Independent ten-decimal serialization can move xyz by 1.047e-8 Å. Cell
    # volume errors scale with volume, so use a relative bound for that field.
    if any(key in lattice for key in LATTICE_PARAMS):
        lengths = np.linalg.norm(matrix, axis=1)
        vec_a, vec_b, vec_c = matrix / lengths[:, None]
        cosines = np.array([vec_b @ vec_c, vec_a @ vec_c, vec_a @ vec_b])
        angles = np.degrees(np.arccos(np.clip(cosines, -1, 1)))
        for key, implied in zip(
            LATTICE_PARAMS, (*lengths, *angles, volume), strict=True
        ):
            if key not in lattice:
                continue
            value = lattice.pop(key)
            if not _number(value) or not math.isclose(
                value, implied, rel_tol=1e-10 if key == "volume" else 0, abs_tol=1.05e-8
            ):
                raise ValueError(f"inconsistent lattice {key!r}")
    sites = structure["sites"]
    if any("xyz" in site for site in sites):
        expected = np.asarray([site["abc"] for site in sites]) @ matrix
        sites = [site.copy() for site in sites]
        for site, row in zip(sites, expected, strict=True):
            if "xyz" in site and not np.all(np.abs(site.pop("xyz") - row) <= 1.05e-8):
                raise ValueError("inconsistent 'xyz'")
    return structure | {"lattice": lattice, "sites": sites}


def compact_record(
    record: Mapping[str, Any], *, historical: bool = False
) -> dict[str, Any]:
    """Return a compact prediction without mutating the submitted record."""
    material_id = record.get("material_id")
    try:
        if not isinstance(material_id, str) or not material_id.strip():
            raise ValueError("missing material_id")
        if (not historical or "energy" in record) and not _number(record.get("energy")):
            raise ValueError("invalid energy")
        if not historical:
            if record["converged"] is not None and not isinstance(
                record["converged"], bool
            ):
                raise ValueError("invalid converged")
            if (steps := record["n_steps"]) is not None and (
                type(steps) is not int or steps < 0
            ):
                raise ValueError("invalid n_steps")
        structure = _compact_structure(record["structure"])
        if not historical:
            # Exercise the scoring decoder for every new row, past the debug subset.
            Structure.from_dict(structure)
        compact = dict(record, structure=structure)
        if (entry := record.get("computed_structure_entry")) is not None:
            nested = entry["structure"]
            if nested == STRUCTURE_REF:
                raise ValueError("already indexed entry requires its index")
            inner = _compact_structure(nested)
            if not historical:
                if entry["energy"] != record["energy"] or (
                    nested["lattice"]["matrix"] != structure["lattice"]["matrix"]
                    or [(site["species"], site["abc"]) for site in nested["sites"]]
                    != [(site["species"], site["abc"]) for site in structure["sites"]]
                ):
                    raise ValueError("another energy or structure in entry")
                if (
                    "correction" in record
                    and entry["correction"] != record["correction"]
                ):
                    raise ValueError("two different energy corrections")
            if inner == structure and _dump(inner, sort=True) == _dump(
                structure, sort=True
            ):
                inner = STRUCTURE_REF
            compact["computed_structure_entry"] = entry | {"structure": inner}
    except (
        AttributeError,
        IndexError,
        KeyError,
        TypeError,
        ValueError,
        OverflowError,
    ) as exc:
        raise ValueError(f"{material_id}: {exc}") from exc
    return compact


def expand_geo_opt_record(record: dict[str, Any]) -> dict[str, Any]:
    """Resolve the reference to an identical top-level structure, if present."""
    if (entry := record.get("computed_structure_entry")) is not None and entry[
        "structure"
    ] == STRUCTURE_REF:
        return record | {
            "computed_structure_entry": entry | {"structure": record["structure"]}
        }
    return record


def _id_parts(material_id: str) -> tuple[str, int]:
    prefix, sep, digits = material_id.rpartition("-")
    if sep and digits.isdecimal() and str(int(digits)) == digits:
        return prefix + sep, int(digits)
    return material_id, -1


def _ranges(ids: list[str]) -> list[list[Any]]:
    ranges: list[list[Any]] = []
    for idx, material_id in enumerate(ids):
        prefix, number = _id_parts(material_id)
        block = idx // MEMBER_ROWS
        if (
            ranges
            and ranges[-1][0] == prefix
            and ranges[-1][2:] == [number - 1, block]
            and ranges[-1][1] >= 0
        ):
            ranges[-1][2] = number
        else:
            ranges.append([prefix, number, number, block])
    return sorted(ranges)


def read_geo_opt_index(path: str) -> dict[str, Any]:
    """Read the sidecar and check its version, member boundaries and ID ranges."""
    with gzip.open(geo_index_path(path)) as stream:
        index = json.load(stream)
    _validate_index(index, os.path.getsize(path))
    return index


def _validate_index(index: dict[str, Any], size: int) -> None:
    offsets, ranges = index["offsets"], index["ranges"]
    if index["version"] != GEO_OPT_SCHEMA or index["member_rows"] != MEMBER_ROWS:
        raise ValueError("Unsupported geo-opt index version or member size")
    if (
        offsets[0] != 0
        or offsets[-1] != size
        or not all(left < right for left, right in itertools.pairwise(offsets))
    ):
        raise ValueError("Invalid geo-opt member offsets")
    if len(index["member_sha256"]) != len(offsets) - 1:
        raise ValueError("Missing gzip member checksums")
    counts = [0] * (len(offsets) - 1)
    last_prefix, last_end = None, None
    for prefix, start, end, block in ranges:
        if (
            start > end
            or not 0 <= block < len(counts)
            or (
                last_prefix is not None
                and (
                    prefix < last_prefix
                    or (last_prefix == prefix and start <= last_end)
                )
            )
        ):
            raise ValueError("Invalid or overlapping geo-opt ID ranges")
        counts[block] += end - start + 1
        last_prefix, last_end = prefix, end
    if (
        not counts
        or any(count != MEMBER_ROWS for count in counts[:-1])
        or not 0 < counts[-1] <= MEMBER_ROWS
        or sum(counts) != index["rows"]
    ):
        raise ValueError("Invalid geo-opt row counts")


def geo_opt_byte_range(index: dict[str, Any], material_id: str) -> tuple[int, int]:
    """Return [start, stop) of a gzip member, for local seeks or HTTP byte ranges."""
    prefix, number = _id_parts(material_id)
    ranges = index["ranges"]
    pos = bisect_right(ranges, [prefix, number, math.inf]) - 1
    group, first, last, block = ranges[pos]
    if pos < 0 or prefix != group or not first <= number <= last:
        raise KeyError(material_id)
    return tuple(index["offsets"][block : block + 2])


def read_geo_opt_record(
    path: str, material_id: str, index: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Read one member locally or by raw HTTP range with a decoded companion index."""
    remote = path.startswith(("https://", "http://"))
    if remote:
        if index is None:
            raise ValueError("An HTTP range read requires the decoded geo-opt index")
        size = index["offsets"][-1]
    else:
        size = os.path.getsize(path)
    if index is None:
        index = read_geo_opt_index(path)
    else:
        _validate_index(index, size)
    start, stop = geo_opt_byte_range(index, material_id)
    if remote:
        headers = {"Range": f"bytes={start}-{stop - 1}", "Accept-Encoding": "identity"}
        # stream=True prevents an accidental whole-file download on a 200 response.
        with requests.get(path, headers=headers, stream=True, timeout=30) as response:
            if (
                response.status_code != 206
                or response.headers.get("Content-Range")
                != f"bytes {start}-{stop - 1}/{size}"
                or response.headers.get("Content-Encoding", "identity") != "identity"
            ):
                raise ValueError("Server did not return the requested raw gzip range")
            member = response.raw.read(stop - start + 1)
    else:
        with open(path, "rb") as stream:
            stream.seek(start)
            member = stream.read(stop - start)
    if len(member) != stop - start:
        raise ValueError("Incorrect geo-opt member length")
    block = bisect_left(index["offsets"], start)
    if hashlib.sha256(member).hexdigest() != index["member_sha256"][block]:
        raise ValueError("Geo-opt member checksum mismatch")
    for line in gzip.decompress(member).splitlines():
        if (record := json.loads(line, object_pairs_hook=_strict_object))[
            "material_id"
        ] == material_id:
            return expand_geo_opt_record(record)
    raise ValueError(f"{material_id}: stale geo-opt index")


def _strict_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate JSON key")
    return obj


def _members(path: str, index: dict[str, Any]) -> Iterator[bytes]:
    """Authenticate each member independently, including its byte boundaries."""
    with open(path, "rb") as stream:
        for (start, stop), digest in zip(
            itertools.pairwise(index["offsets"]), index["member_sha256"], strict=True
        ):
            member = stream.read(stop - start)
            if hashlib.sha256(member).hexdigest() != digest:
                raise ValueError("Geo-opt member checksum mismatch")
            yield gzip.decompress(member)
        if stream.read(1):
            raise ValueError("Unindexed geo-opt bytes")


def read_geo_opt_records(path: str) -> Iterator[dict[str, Any]]:
    """Read the entire indexed stream, checking member and ordered-ID integrity."""
    index = read_geo_opt_index(path)
    if file_digest(path) != index["sha256"]:
        raise ValueError("Geo-opt checksum mismatch")
    ids = []
    digest = hashlib.sha256()
    for data in _members(path, index):
        lines = data.splitlines()
        if len(lines) != min(MEMBER_ROWS, index["rows"] - len(ids)):
            raise ValueError("Invalid geo-opt member length")
        digest.update(data)
        for line in lines:
            record = json.loads(line, object_pairs_hook=_strict_object)
            ids.append(record["material_id"])
            yield expand_geo_opt_record(record)
    if (
        digest.hexdigest() != index["jsonl_sha256"]
        or hashlib.sha256(_dump(ids)).hexdigest() != index["ids_sha256"]
        or _ranges(ids) != index["ranges"]
    ):
        raise ValueError("Geo-opt records or IDs disagree with the index")


def verify_geo_opt_file(path: str, *, historical: bool = False) -> dict[str, Any]:
    """Validate every indexed record including those outside the scoring sample."""
    for row in read_geo_opt_records(path):
        compact = compact_record(row, historical=historical)
        if expand_geo_opt_record(compact) != row:
            raise ValueError(f"{row['material_id']}: expected a compact geometry")
        _dump(row)  # disallow non-finite numbers in arbitrary additional properties
    return read_geo_opt_index(path)


def write_geo_opt_file(
    path: str,
    records: Iterable[Mapping[str, Any]],
    *,
    historical: bool = False,
    source_sha256: str | None = None,
    source_url: str | None = None,
) -> dict[str, Any]:
    """Write deterministic members and check every decompressed byte before use."""
    ids: list[str] = []
    offsets = [0]
    checksums = []
    expected = hashlib.sha256()
    with (
        atomic_output_path(geo_index_path(path)) as index_path,
        atomic_output_path(path) as tmp_path,
    ):
        with open(tmp_path, "wb") as output:
            for batch in itertools.batched(records, MEMBER_ROWS, strict=False):
                lines = []
                for record in batch:
                    compact = compact_record(record, historical=historical)
                    ids.append(compact["material_id"])
                    lines.append(_dump(compact) + b"\n")
                data = b"".join(lines)
                expected.update(data)
                member = gzip.compress(data, compresslevel=9, mtime=0)
                output.write(member)
                checksums.append(hashlib.sha256(member).hexdigest())
                offsets.append(output.tell())
        if not ids or len(ids) != len(set(ids)):
            raise ValueError("Empty file or duplicate material_id")
        index = dict(
            version=GEO_OPT_SCHEMA,
            member_rows=MEMBER_ROWS,
            rows=len(ids),
            offsets=offsets,
            ranges=_ranges(ids),
            sha256=file_digest(tmp_path),
            member_sha256=checksums,
            source_sha256=source_sha256,
            source_url=source_url,
            jsonl_sha256=expected.hexdigest(),
            ids_sha256=hashlib.sha256(_dump(ids)).hexdigest(),
        )
        _validate_index(index, os.path.getsize(tmp_path))
        decoded = hashlib.sha256()
        for data in _members(tmp_path, index):
            decoded.update(data)
        if decoded.digest() != expected.digest():
            raise ValueError("Geo-opt round trip changed the compact JSON Lines")
        with open(index_path, "wb") as stream:
            stream.write(gzip.compress(_dump(index), compresslevel=9, mtime=0))
    return index


def compact_geo_opt_file(
    path: str, out_path: str, *, historical: bool = False, source_url: str | None = None
) -> dict[str, Any]:
    """Convert a submission, retaining its original file and digest."""
    if os.path.realpath(path) in {
        os.path.realpath(out_path),
        os.path.realpath(geo_index_path(out_path)),
    }:
        raise ValueError("Input and output must differ")
    with gzip.open(path) as stream:
        return write_geo_opt_file(
            out_path,
            (json.loads(line, object_pairs_hook=_strict_object) for line in stream),
            historical=historical,
            source_sha256=file_digest(path),
            source_url=source_url,
        )
