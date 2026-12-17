"""Indexed geometry JSON Lines, one gzip member per 256 relaxed structures."""

from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import math
import os
import re
from bisect import bisect_left, bisect_right
from collections.abc import Generator, Iterable, Iterator, Mapping
from contextlib import contextmanager
from functools import partial
from typing import Any, Final

import numpy as np
import requests
from pymatgen.core import Structure

from matbench_discovery import atomic_output_path, file_digest
from matbench_discovery.model_yaml import file_lock, file_ref_url
from matbench_discovery.remote.download import direct_download_url

GEO_OPT_SCHEMA: Final = 2
MEMBER_ROWS: Final = 256
LATTICE_PARAMS: Final = ("a", "b", "c", "alpha", "beta", "gamma", "volume")
# Independent ten-decimal serialization moved xyz by up to 1.047e-8 Å.
DERIVED_ATOL: Final = 1.05e-8
STRUCTURE_REF: Final = {"$ref": "#/structure"}


def geo_index_path(path: str) -> str:
    """Companion index for a gzip JSON Lines prediction file."""
    if not path.endswith(".jsonl.gz"):
        raise ValueError(f"Invalid geo-opt {path=}")
    return f"{path.removesuffix('.jsonl.gz')}-index.json.gz"


def geo_index_ref(geo: Mapping[str, Any]) -> dict[str, Any] | None:
    """A submitted index and version are inseparable and must name the companion."""
    if "format_version" not in geo and "index_file" not in geo:
        return None
    ref = geo.get("index_file")
    if (
        geo.get("format_version") != GEO_OPT_SCHEMA
        or not isinstance(ref, dict)
        or ref.get("name") != geo_index_path(geo["pred_file"]["name"])
    ):
        raise ValueError("Missing or unsupported geo-opt index")
    return ref


def is_historical_geometry(
    geo: Mapping[str, Any], path: str, *, lifecycle: str | None
) -> bool:
    """Only original releases and their indexed migrations may omit optimizer data."""
    if lifecycle not in {"active", "superseded"}:
        return False
    figshare_url = re.compile(r"https://figshare\.com/files/\d+").fullmatch

    def archived(ref: dict[str, object]) -> bool:
        return bool(ref.get("md5") and figshare_url(file_ref_url(ref) or ""))

    if not archived(geo["pred_file"]):
        return False
    if ref := geo.get("index_file"):
        index = read_geo_opt_index(path)
        return bool(
            archived(ref)
            and figshare_url(index.get("source_url") or "")
            and f"/indexed/{index['source_sha256']}/" in ref["name"]
        )
    return all(
        archived(ref := (geo.get(key) or {}).get("analysis_file") or {})
        and ref["name"].endswith(".csv.gz")
        for key in ("symprec=1e-2", "symprec=1e-5")
    )


def _strict_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate JSON key")
    return obj


_loads = partial(json.loads, object_pairs_hook=_strict_object)


def _dump(value: object, *, sort: bool = False) -> bytes:
    return json.dumps(
        value, sort_keys=sort, separators=(",", ":"), allow_nan=False
    ).encode()


def _number(value: object) -> bool:
    numeric = isinstance(value, (int, float)) and not isinstance(value, bool)
    return numeric and math.isfinite(value)


def _vector(vector: object) -> bool:
    return isinstance(vector, list) and len(vector) == 3 and all(map(_number, vector))


def _compact_structure(structure: dict[str, Any]) -> dict[str, Any]:
    """Omit only validated derived fields, without editing the submitted dict."""
    lattice, sites = structure["lattice"].copy(), structure["sites"]
    matrix = lattice["matrix"]
    if len(matrix) != 3 or not all(map(_vector, matrix)) or not sites:
        raise ValueError("invalid lattice matrix or empty sites")
    if "pbc" in lattice:
        flags = lattice["pbc"]
        if len(flags) != 3 or not all(isinstance(flag, bool) for flag in flags):
            raise ValueError("invalid pbc")
    matrix = np.asarray(matrix, dtype=float)
    volume = abs(np.linalg.det(matrix))
    if not volume or not math.isfinite(volume):
        raise ValueError("invalid or singular lattice")
    if not lattice.keys().isdisjoint(LATTICE_PARAMS):
        lengths = np.linalg.norm(matrix, axis=1)
        vec_a, vec_b, vec_c = matrix / lengths[:, None]
        cosines = [vec_b @ vec_c, vec_a @ vec_c, vec_a @ vec_b]
        angles = np.degrees(np.arccos(np.clip(cosines, -1, 1)))
        params = (*lengths, *angles, volume)
        for key, ref in zip(LATTICE_PARAMS, params, strict=True):
            if key not in lattice:
                continue
            value = lattice.pop(key)
            rel = 1e-10 if key == "volume" else 0
            if not _number(value) or not math.isclose(
                value, ref, rel_tol=rel, abs_tol=DERIVED_ATOL
            ):
                raise ValueError(f"inconsistent lattice {key!r}")
    for site in sites:
        if not _vector(site["abc"]) or ("xyz" in site and not _vector(site["xyz"])):
            raise ValueError("invalid site 'abc' or 'xyz'")
        if not isinstance(site.get("properties", {}), dict) or not site["species"]:
            raise ValueError("invalid site properties or empty species")
        for species in site["species"]:
            occ = species["occu"]
            if not species.get("element") or not _number(occ) or not 0 < occ <= 1:
                raise ValueError("invalid species")
    if annotated := [site for site in sites if "xyz" in site]:
        expected = np.asarray([site["abc"] for site in annotated]) @ matrix
        xyz = np.asarray([site["xyz"] for site in annotated])
        if not np.all(np.abs(xyz - expected) <= DERIVED_ATOL):
            raise ValueError("inconsistent 'xyz'")
        sites = [site.copy() for site in sites]
        for site in sites:
            site.pop("xyz", None)
    return structure | {"lattice": lattice, "sites": sites}


def _geometry(structure: dict[str, Any]) -> tuple:
    """Compare the physical inputs independently of optional site metadata."""
    return structure["lattice"]["matrix"], [
        (site["species"], site["abc"]) for site in structure["sites"]
    ]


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
        structure = _compact_structure(record["structure"])
        if not historical:
            converged, steps = record["converged"], record["n_steps"]
            if converged is not None and not isinstance(converged, bool):
                raise ValueError("invalid converged")
            if steps is not None and (type(steps) is not int or steps < 0):
                raise ValueError("invalid n_steps")
            # Exercise the scoring decoder for every new row, past the debug subset.
            Structure.from_dict(structure)
        compact = dict(record, structure=structure)
        entry = record.get("computed_structure_entry")
        if entry is None:
            return compact
        nested = entry["structure"]
        if nested == STRUCTURE_REF:
            raise ValueError("already indexed entry requires its index")
        inner = _compact_structure(nested)
        if not historical:
            energy = entry["energy"]
            same_energy = _number(energy) and energy == record["energy"]
            if not same_energy or _geometry(inner) != _geometry(structure):
                raise ValueError("another energy or structure in entry")
            if "correction" in record and entry["correction"] != record["correction"]:
                raise ValueError("two different energy corrections")
        # Python equality loses signed zeros and treats 1, 1.0 and True alike.
        if _dump(inner, sort=True) == _dump(structure, sort=True):
            inner = STRUCTURE_REF
        compact["computed_structure_entry"] = entry | {"structure": inner}
    except (AttributeError, LookupError, TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{material_id}: {exc}") from exc
    return compact


def expand_geo_opt_record(record: dict[str, Any]) -> dict[str, Any]:
    """Resolve the reference to an identical top-level structure, if present."""
    entry = record.get("computed_structure_entry")
    if entry is not None and entry["structure"] == STRUCTURE_REF:
        expanded = entry | {"structure": record["structure"]}
        return record | {"computed_structure_entry": expanded}
    return record


def _id_parts(material_id: str) -> tuple[str, int]:
    prefix, sep, digits = material_id.rpartition("-")
    if sep and digits.isdecimal() and str(int(digits)) == digits:
        return prefix + sep, int(digits)
    return material_id, -1


def _ranges(ids: list[str]) -> list[list[Any]]:
    ranges: list[list[Any]] = []
    following = None
    for idx, material_id in enumerate(ids):
        prefix, number = _id_parts(material_id)
        block = idx // MEMBER_ROWS
        if (prefix, number, block) == following:
            ranges[-1][2] = number
        else:
            ranges.append([prefix, number, number, block])
        following = (prefix, number + 1, block) if number >= 0 else None
    return sorted(ranges)


def read_geo_opt_index(path: str) -> dict[str, Any]:
    """Read the sidecar and check its version, member boundaries and ID ranges."""
    with gzip.open(geo_index_path(path)) as stream:
        index = _loads(stream.read())
    _validate_index(index, os.path.getsize(path))
    return index


def _validate_index(index: dict[str, Any], size: int) -> None:
    offsets, ranges = index["offsets"], index["ranges"]
    if index["version"] != GEO_OPT_SCHEMA or index["member_rows"] != MEMBER_ROWS:
        raise ValueError("Unsupported geo-opt index version or member size")
    increasing = all(left < right for left, right in itertools.pairwise(offsets))
    if not offsets or offsets[0] != 0 or offsets[-1] != size or not increasing:
        raise ValueError("Invalid geo-opt member offsets")
    if len(index["member_sha256"]) != len(offsets) - 1:
        raise ValueError("Missing gzip member checksums")
    counts = [0] * (len(offsets) - 1)
    previous = None
    for prefix, start, end, block in ranges:
        if (
            start > end
            or not 0 <= block < len(counts)
            or (previous is not None and (prefix, start) <= previous)
        ):
            raise ValueError("Invalid or overlapping geo-opt ID ranges")
        counts[block] += end - start + 1
        previous = prefix, end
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
    if index is None:
        if remote:
            raise ValueError("An HTTP range read requires the decoded geo-opt index")
        index = read_geo_opt_index(path)
    else:
        size = index["offsets"][-1] if remote else os.path.getsize(path)
        _validate_index(index, size)
    start, stop = geo_opt_byte_range(index, material_id)
    if remote:
        size = index["offsets"][-1]
        headers = {"Range": f"bytes={start}-{stop - 1}", "Accept-Encoding": "identity"}
        # stream=True prevents an accidental whole-file download on a 200 response.
        url = direct_download_url(path)
        with requests.get(url, headers=headers, stream=True, timeout=30) as response:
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
    data = _decode_member(member, index["member_sha256"][block])
    for record in map(_loads, data.splitlines()):
        if record["material_id"] == material_id:
            return expand_geo_opt_record(record)
    raise ValueError(f"{material_id}: stale geo-opt index")


def _decode_member(member: bytes, digest: str) -> bytes:
    if hashlib.sha256(member).hexdigest() != digest:
        raise ValueError("Geo-opt member checksum mismatch")
    return gzip.decompress(member)


def read_geo_opt_records(path: str) -> Iterator[dict[str, Any]]:
    """Read the entire indexed stream, checking member and ordered-ID integrity."""
    return _records(path, read_geo_opt_index(path))


def _records(path: str, index: dict[str, Any]) -> Iterator[dict[str, Any]]:
    """Authenticate compressed and decoded bytes in a single sequential pass."""
    ids = []
    compressed, decoded = hashlib.sha256(), hashlib.sha256()
    with open(path, "rb") as stream:
        for (start, stop), digest in zip(
            itertools.pairwise(index["offsets"]), index["member_sha256"], strict=True
        ):
            member = stream.read(stop - start)
            compressed.update(member)
            data = _decode_member(member, digest)
            decoded.update(data)
            lines = data.splitlines()
            if len(lines) != min(MEMBER_ROWS, index["rows"] - len(ids)):
                raise ValueError("Invalid geo-opt member length")
            for record in map(_loads, lines):
                ids.append(record["material_id"])
                yield expand_geo_opt_record(record)
        if stream.read(1) or compressed.hexdigest() != index["sha256"]:
            raise ValueError("Geo-opt checksum mismatch")
    if decoded.hexdigest() != index["jsonl_sha256"]:
        raise ValueError("Geo-opt round trip changed the compact JSON Lines")
    if (
        hashlib.sha256(_dump(ids)).hexdigest() != index["ids_sha256"]
        or _ranges(ids) != index["ranges"]
    ):
        raise ValueError("Geo-opt records or IDs disagree with the index")


def verify_geo_opt_file(path: str, *, historical: bool = False) -> dict[str, Any]:
    """Validate every indexed record including those outside the scoring sample."""
    index = read_geo_opt_index(path)
    for row in _records(path, index):
        compact = compact_record(row, historical=historical)
        if expand_geo_opt_record(compact) != row:
            raise ValueError(f"{row['material_id']}: expected a compact geometry")
        _dump(row)  # disallow non-finite numbers in arbitrary additional properties
    return index


@contextmanager
def _output_pair(path: str) -> Generator[tuple[str, str]]:
    """Keep the previous stream until its matching index has been installed."""
    with file_lock(path):
        backup = None
        installed = False
        try:
            with atomic_output_path(geo_index_path(path)) as index:
                with atomic_output_path(path) as stream:
                    yield stream, index
                    if os.path.isfile(path):
                        os.link(path, f"{stream}.old")
                        backup = f"{stream}.old"
                installed = True
        except BaseException:
            if installed:
                if backup:
                    os.replace(backup, path)
                else:
                    os.remove(path)
            elif backup:
                os.remove(backup)
            raise
        else:
            if backup:
                os.remove(backup)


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
    with _output_pair(path) as (tmp_path, index_path):
        with open(tmp_path, "wb") as output:
            rows = (compact_record(row, historical=historical) for row in records)
            for batch in itertools.batched(rows, MEMBER_ROWS, strict=False):
                ids.extend(row["material_id"] for row in batch)
                data = b"\n".join(map(_dump, batch)) + b"\n"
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
        # Decode serialized keys too. JSON can coerce distinct keys to the same text.
        for _record in _records(tmp_path, index):
            pass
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
            map(_loads, stream),
            historical=historical,
            source_sha256=file_digest(path),
            source_url=source_url,
        )
