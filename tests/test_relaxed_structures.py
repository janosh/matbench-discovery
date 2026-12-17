"""Tests for the compact format of relaxed-structure files."""

import copy
import gzip
import json
from pathlib import Path
from typing import Any

import pytest
from pymatgen.core import Lattice, Structure
from pymatgen.entries.computed_entries import ComputedStructureEntry

from matbench_discovery import file_digest
from matbench_discovery.relaxed_structures import (
    compact_geo_opt_file,
    compact_record,
    expand_geo_opt_record,
    geo_index_path,
    read_geo_opt_index,
    read_geo_opt_record,
    read_geo_opt_records,
    verify_geo_opt_file,
    write_geo_opt_file,
)

STRUCTURE = Structure(
    Lattice.from_parameters(3.1, 4.2, 5.3, 81, 97, 112),
    ["Fe", "O", "O"],
    [[0.1, 0.2, 0.3], [-0.4, 1.25, 0.6], [0.7, 1e-9, 0.9]],
    site_properties={"magmom": [2.5, 0.1, -0.1]},
    labels=["Fe", "O1", "O"],
    properties={"material_id": "wbm-1-1", "stress": [0.1, 0.2]},
)


def verbose_record() -> dict[str, Any]:
    """Record in the most redundant layout found among submissions."""
    entry = ComputedStructureEntry(STRUCTURE, -7.5, correction=-0.5)
    record = {
        "formula": "Fe1 O2",
        "material_id": "wbm-1-1",
        "structure": STRUCTURE.as_dict(),
        "energy": -7.5,
        "converged": True,
        "n_steps": 19,
        "computed_structure_entry": entry.as_dict(),
        "e_form_per_atom_model": -1.2,
    }
    return json.loads(json.dumps(record))


def without_derived(record: dict[str, Any]) -> dict[str, Any]:
    """Independently specify the only fields the compact format omits."""
    expected = copy.deepcopy(record)
    structures = [expected["structure"]]
    if "computed_structure_entry" in expected:
        structures.append(expected["computed_structure_entry"]["structure"])
    for structure in structures:
        for site in structure["sites"]:
            site.pop("xyz", None)
        for key in ("a", "b", "c", "alpha", "beta", "gamma", "volume"):
            structure["lattice"].pop(key, None)
    return expected


@pytest.mark.parametrize("divergent", [True, False])
def test_compact_record_drops_only_copies(*, divergent: bool) -> None:
    """Retain every adjustment, unknown field and nested structure difference."""
    verbose = verbose_record()
    entry = verbose["computed_structure_entry"]
    entry["data"]["oxidation_states"] = {"Fe": 2, "O": -1}
    entry["energy_adjustments"][0].update(
        name="MP2020 iodine", uncertainty_per_atom=0.0055
    )
    entry.update(entry_id="different", unknown={"tiny": 1e-16})
    if divergent:
        entry["structure"]["lattice"]["pbc"] = [True, True, False]
        entry["structure"]["sites"][0]["properties"]["magmom"] = 1.1
    entry["structure"]["sites"][0]["xyz"][0] += 1e-10
    original = copy.deepcopy(verbose)
    compact = compact_record(verbose)
    assert verbose == original
    assert json.dumps(expand_geo_opt_record(compact), sort_keys=True) == json.dumps(
        without_derived(original), sort_keys=True
    )
    nested = compact["computed_structure_entry"]["structure"]
    assert (nested == {"$ref": "#/structure"}) is not divergent
    structure = compact["structure"]
    assert set(structure["lattice"]) == {"matrix", "pbc"}
    assert all("xyz" not in site for site in structure["sites"])
    restored = Structure.from_dict(structure)
    assert (restored.lattice.matrix == STRUCTURE.lattice.matrix).all()
    assert (restored.frac_coords == STRUCTURE.frac_coords).all()
    assert restored.labels == STRUCTURE.labels
    assert restored.site_properties == STRUCTURE.site_properties


@pytest.mark.parametrize("species", ["Fe2+", {"Fe": 0.5}, {"Fe": 0.5, "Mn": 0.5}])
def test_site_labels(species: str | dict[str, float]) -> None:
    """Pymatgen's default label may differ from an explicit element label."""
    structure = Structure(STRUCTURE.lattice, [species], [[0, 0, 0]], labels=["Fe"])
    record = verbose_record()
    del record["computed_structure_entry"]
    record["structure"] = structure.as_dict()
    compact = compact_record(record)
    assert Structure.from_dict(compact["structure"]).labels == ["Fe"]
    assert expand_geo_opt_record(compact) == without_derived(record)


def set_value(
    record: dict[str, Any], path: tuple[str | int, ...], value: object
) -> None:
    """Set a nested value."""
    target: Any = record
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] = value


@pytest.mark.parametrize(
    ("path", "value", "match"),
    [
        (("structure", "sites", 1, "xyz", 2), 0.0, "'xyz'"),
        (("structure", "sites", 1, "xyz", 2), float("nan"), "'xyz'"),
        (("structure", "lattice", "b"), 4.20001, "'b'"),
        (("structure", "lattice", "gamma"), 68, "'gamma'"),
        (("structure", "lattice", "volume"), 60, "'volume'"),
        (("computed_structure_entry", "structure", "sites", 0, "xyz", 0), 100.0, "xyz"),
        (("energy",), -7.6, "another energy or structure"),
        (
            ("computed_structure_entry", "structure", "sites", 0, "abc", 0),
            0.1000000001,
            "another energy or structure",
        ),
        (
            ("computed_structure_entry", "structure", "lattice", "matrix", 0, 0),
            3,
            "inconsistent",
        ),
        (("correction",), 0.0, "two different energy corrections"),
        (("structure", "sites", 1, "abc"), [0, 0], "abc"),
        (("structure", "sites", 1, "properties"), 1, "properties"),
        (("structure", "sites", 1, "species", 0, "occu"), 2, "invalid species"),
        (("structure", "sites", 1, "xyz", 1), STRUCTURE[1].coords[1] + 8e-7, "xyz"),
        (("n_steps",), -1, "n_steps"),
        (("converged",), 1, "converged"),
        (("energy",), float("inf"), "energy"),
    ],
)
def test_compact_record_rejects_contradictions(
    path: tuple[str | int, ...], value: object, match: str
) -> None:
    """A copy that says something else than the kept values is never dropped."""
    record = verbose_record()
    set_value(record, path, value)
    with pytest.raises(ValueError, match=f"wbm-1-1.*{match}"):
        compact_record(record)


def test_compact_geo_opt_file(tmp_path: Path) -> None:
    """Files convert record by record, to the same bytes each time."""
    verbose_path, compact_path, again_path = (
        str(tmp_path / f"{name}.jsonl.gz") for name in ("verbose", "compact", "again")
    )
    records = [verbose_record(), verbose_record() | {"material_id": "wbm-1-2"}]
    with gzip.open(verbose_path, mode="wt", encoding="utf-8") as file:
        file.writelines(f"{json.dumps(record)}\n" for record in records)

    compact_geo_opt_file(verbose_path, compact_path)
    with gzip.open(compact_path, mode="rt", encoding="utf-8") as file:
        assert [json.loads(line) for line in file] == [
            compact_record(record) for record in records
        ]

    assert list(read_geo_opt_records(compact_path)) == [
        without_derived(record) for record in records
    ]
    assert verify_geo_opt_file(compact_path)["source_sha256"] == file_digest(
        verbose_path
    )
    compact_geo_opt_file(verbose_path, again_path)
    assert file_digest(again_path) == file_digest(compact_path)

    with pytest.raises(ValueError, match="JSON compliant"):
        write_geo_opt_file(again_path, [records[0] | {"formula": float("nan")}])
    assert file_digest(again_path) == file_digest(compact_path)  # left untouched


def test_geo_opt_index(tmp_path: Path) -> None:
    """Out-of-order IDs and raw members all resolve in order."""
    path = str(tmp_path / "geometry.jsonl.gz")
    base = verbose_record()
    del base["computed_structure_entry"]
    ids = ["custom", *[f"wbm-2-{idx}" for idx in range(250, 510)], "wbm-2-2"]
    records = [
        base
        | {"material_id": mat_id, "values": [-0.0, 1e-16, 0.25000000005, 2**55 + 1]}
        for mat_id in ids
    ]
    records[0]["structure"] = STRUCTURE.as_dict(verbosity=0)
    index = write_geo_opt_file(path, records)
    assert len(index["offsets"]) == 3
    assert read_geo_opt_index(path) == index
    for mat_id in (ids[0], ids[255], ids[256], ids[-1]):
        assert read_geo_opt_record(path, mat_id, index)["material_id"] == mat_id
    with pytest.raises(KeyError):
        read_geo_opt_record(path, "wbm-2-4", index)
    assert json.dumps(list(read_geo_opt_records(path)), sort_keys=True) == json.dumps(
        [without_derived(record) for record in records], sort_keys=True
    )
    index["ranges"].append(index["ranges"][-1])
    with gzip.open(geo_index_path(path), "wt") as stream:
        json.dump(index, stream)
    with pytest.raises(ValueError, match="overlapping"):
        read_geo_opt_index(path)


@pytest.mark.parametrize(
    "field", ["n_steps", "converged", "energy", "abc", "duplicate", "empty"]
)
def test_validate_entire_file(tmp_path: Path, field: str) -> None:
    """Reject malformed rows beyond the scoring subset without replacing output."""
    path = str(tmp_path / "geo.jsonl.gz")
    base = verbose_record()
    del base["computed_structure_entry"]
    base["structure"] = STRUCTURE.as_dict(verbosity=0)
    write_geo_opt_file(path, [base])
    records: list[dict[str, Any]] = [
        base | {"material_id": f"wbm-1-{idx}"} for idx in range(1001)
    ]
    records[-1] = copy.deepcopy(records[-1])
    if field == "abc":
        del records[-1]["structure"]["sites"][0][field]
    elif field == "duplicate":
        records[-1] = records[0]
    elif field == "empty":
        records.clear()
    else:
        del records[-1][field]
        assert compact_record(records[-1], historical=True) == records[-1]
    with pytest.raises(ValueError, match=r"wbm-1-1000|Empty file or duplicate"):
        write_geo_opt_file(path, records)
    assert list(read_geo_opt_records(path)) == json.loads(json.dumps([base]))


def test_geo_reject_corruption(tmp_path: Path) -> None:
    """Reject same-size substitutions even when the replacement gzip is valid."""
    path = str(tmp_path / "geo.jsonl.gz")
    index = write_geo_opt_file(path, [verbose_record()])
    payload = bytearray(Path(path).read_bytes())
    payload[4] ^= 1  # gzip MTIME, outside the gzip payload CRC
    Path(path).write_bytes(payload)
    assert json.loads(gzip.decompress(payload))["material_id"] == "wbm-1-1"
    with pytest.raises(ValueError, match="member checksum"):
        read_geo_opt_record(path, "wbm-1-1", index)
    with pytest.raises(ValueError, match="checksum"):
        verify_geo_opt_file(path)


@pytest.mark.parametrize(
    "failure", [None, "whole", "encoded", "wrong", "truncated", "stale"]
)
def test_http_member_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str | None
) -> None:
    """Reject servers that ignore, re-encode, shift or truncate a requested range."""
    from io import BytesIO
    from unittest.mock import MagicMock

    path = str(tmp_path / "geometry.jsonl.gz")
    row = verbose_record()
    del row["computed_structure_entry"]
    row["structure"] = STRUCTURE.as_dict(verbosity=0)
    index = write_geo_opt_file(
        path, (row | {"material_id": f"wbm-1-{idx}"} for idx in range(257))
    )
    _, start, stop = index["offsets"]
    response = MagicMock(status_code=200 if failure == "whole" else 206)
    response.headers = {"Content-Range": f"bytes {start}-{stop - 1}/{stop}"}
    if failure == "wrong":
        response.headers["Content-Range"] = "bytes 0-5/6"
    if failure == "encoded":
        response.headers["Content-Encoding"] = "gzip"
    payload = Path(path).read_bytes()[start:stop]
    if failure == "stale":
        payload = payload[:4] + bytes([payload[4] ^ 1]) + payload[5:]
    response.raw = BytesIO(payload[:-1] if failure == "truncated" else payload)
    request = MagicMock()
    request.return_value.__enter__.return_value = response
    monkeypatch.setattr("requests.get", request)
    url = "https://example.com/geometry"
    if failure:
        with pytest.raises(
            ValueError, match=r"raw gzip range|member length|member checksum"
        ):
            read_geo_opt_record(url, "wbm-1-256", index)
    else:
        assert (
            read_geo_opt_record(url, "wbm-1-256", index)["material_id"] == "wbm-1-256"
        )
    assert request.call_args.kwargs["headers"] == {
        "Range": f"bytes={start}-{stop - 1}",
        "Accept-Encoding": "identity",
    }
