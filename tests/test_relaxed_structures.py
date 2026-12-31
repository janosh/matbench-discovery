"""Tests for the compact format of relaxed-structure files."""

import copy
import gzip
import json
from io import BytesIO
from pathlib import Path
from typing import Any
from unittest.mock import MagicMock

import pytest
from pymatgen.core import Lattice, Structure
from pymatgen.entries.computed_entries import ComputedStructureEntry

from matbench_discovery import file_digest
from matbench_discovery import relaxed_structures as geo

STRUCTURE = Structure(
    Lattice.from_parameters(3.1, 4.2, 5.3, 81, 97, 112),
    ["Fe", "O", "O"],
    [[0.1, 0.2, 0.3], [-0.4, 1.25, 0.6], [0.7, 1e-9, 0.9]],
    site_properties={"magmom": [2.5, 0.1, -0.1]},
    labels=["Fe", "O1", "O"],
    properties={"material_id": "wbm-1-1", "stress": [0.1, 0.2]},
)
PREDICTION = dict(
    formula="Fe1 O2",
    material_id="wbm-1-1",
    energy=-7.5,
    converged=True,
    n_steps=19,
    e_form_per_atom_model=-1.2,
)


def verbose_record() -> dict[str, Any]:
    """Record in the most redundant layout found among submissions."""
    entry = ComputedStructureEntry(STRUCTURE, -7.5, correction=-0.5)
    record = dict(PREDICTION, structure=STRUCTURE.as_dict())
    record["computed_structure_entry"] = entry.as_dict()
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


@pytest.mark.parametrize("difference", ["properties", "zero", None])
def test_compact_record_drops_only_copies(difference: str | None) -> None:
    """Retain every adjustment, unknown field and nested structure difference."""
    verbose = verbose_record()
    entry = verbose["computed_structure_entry"]
    entry["data"]["oxidation_states"] = {"Fe": 2, "O": -1}
    adjustment = entry["energy_adjustments"][0]
    adjustment.update(name="MP2020 iodine", uncertainty_per_atom=0.0055)
    entry.update(entry_id="different", unknown={"tiny": 1e-16})
    if difference == "properties":
        entry["structure"]["lattice"]["pbc"] = [True, True, False]
        entry["structure"]["sites"][0]["properties"]["magmom"] = 1.1
    elif difference == "zero":
        verbose["structure"]["charge"] = 0.0
        entry["structure"]["charge"] = -0.0
    entry["structure"]["sites"][0]["xyz"][0] += 1e-10
    original = copy.deepcopy(verbose)
    compact = geo.compact_record(verbose)
    assert verbose == original
    assert json.dumps(geo.expand_geo_opt_record(compact), sort_keys=True) == json.dumps(
        without_derived(original), sort_keys=True
    )
    nested = compact["computed_structure_entry"]["structure"]
    assert (nested == {"$ref": "#/structure"}) == (difference is None)
    restored = Structure.from_dict(compact["structure"])
    assert (restored.lattice.matrix == STRUCTURE.lattice.matrix).all()
    assert (restored.frac_coords == STRUCTURE.frac_coords).all()
    assert restored.labels == STRUCTURE.labels
    assert restored.site_properties == STRUCTURE.site_properties


@pytest.mark.parametrize("species", ["Fe2+", {"Fe": 0.5}, {"Fe": 0.5, "Mn": 0.5}])
def test_site_labels(species: str | dict[str, float]) -> None:
    """Pymatgen's default label may differ from an explicit element label."""
    structure = Structure(STRUCTURE.lattice, [species], [[0, 0, 0]], labels=["Fe"])
    record = dict(PREDICTION, structure=structure.as_dict())
    compact = geo.compact_record(record)
    assert Structure.from_dict(compact["structure"]).labels == ["Fe"]
    assert geo.expand_geo_opt_record(compact) == without_derived(record)


NESTED = ("computed_structure_entry", "structure")
OPTIMIZER_FIELDS = ("energy", "converged", "n_steps")
DROP = object()  # delete the key at path instead of setting it


@pytest.mark.parametrize(
    "dropped", [(), OPTIMIZER_FIELDS[1:]], ids=["all-fields", "no-optimizer-stats"]
)
@pytest.mark.parametrize(
    ("path", "value", "match"),
    [
        (("structure", "sites", 1, "xyz", 2), 0.0, "'xyz'"),
        (("structure", "sites", 1, "xyz", 2), float("nan"), "'xyz'"),
        (("structure", "lattice", "b"), 4.20001, "'b'"),
        (("structure", "lattice", "gamma"), 68, "'gamma'"),
        (("structure", "lattice", "volume"), 60, "'volume'"),
        ((*NESTED, "sites", 0, "xyz", 0), 100.0, "xyz"),
        (("energy",), -7.6, "another energy or structure"),
        (("energy",), DROP, "another energy or structure"),
        ((*NESTED, "sites", 0, "abc", 0), 0.1000000001, "another energy or structure"),
        ((*NESTED, "lattice", "matrix", 0, 0), 3, "inconsistent"),
        (("correction",), 0.0, "two different energy corrections"),
        (("structure", "sites", 1, "abc"), [0, 0], "abc"),
        (("structure", "sites", 1, "properties"), 1, "properties"),
        (("structure", "sites", 1, "species", 0, "occu"), 2, "invalid species"),
        (("structure", "sites", 0, "species", 0, "element"), "Xx", "Element"),
        (("structure", "sites", 1, "xyz", 1), STRUCTURE[1].coords[1] + 8e-7, "xyz"),
        (("n_steps",), -1, "n_steps"),
        (("n_steps",), True, "n_steps"),
        (("run_time_sec",), -1, "run_time_sec"),
        (("run_time_sec",), "1", "run_time_sec"),
        (("converged",), 1, "converged"),
        (("energy",), float("inf"), "invalid energy"),
        (("energy",), None, "invalid energy"),
    ],
)
def test_compact_record_rejects_contradictions(
    dropped: tuple[str, ...], path: tuple[str | int, ...], value: object, match: str
) -> None:
    """Contradicting copies are never dropped, also in rows lacking optimizer stats."""
    record = verbose_record()
    for key in dropped:
        del record[key]
    target: Any = record
    for key in path[:-1]:
        target = target[key]
    if value is DROP:
        del target[path[-1]]
    else:
        target[path[-1]] = value
    with pytest.raises(ValueError, match=f"wbm-1-1.*{match}"):
        geo.compact_record(record)


def test_compact_geo_opt_file(tmp_path: Path) -> None:
    """Conversion sorts rows, is deterministic and detects gzip substitutions."""
    raw, path, again = (f"{tmp_path}/{idx}.jsonl.gz" for idx in range(3))
    records = [verbose_record(), verbose_record() | {"material_id": "wbm-1-2"}]
    for key in OPTIMIZER_FIELDS[1:]:  # an entry's energy still needs the row's
        del records[1][key]
    with gzip.open(raw, "wt") as file:
        file.writelines(f"{json.dumps(record)}\n" for record in reversed(records))
    url = "https://figshare.com/files/1"
    index = geo.compact_geo_opt_file(raw, path, source_url=url)
    assert index == geo.compact_geo_opt_file(raw, again, source_url=url)
    assert index == geo.verify_geo_opt_file(path)
    assert (index["source_sha256"], index["source_url"]) == (file_digest(raw), url)
    with gzip.open(path) as file:
        assert list(map(json.loads, file)) == list(map(geo.compact_record, records))
    assert list(geo.read_geo_opt_records(path)) == list(map(without_derived, records))
    with pytest.raises(ValueError, match="JSON compliant"):
        geo.write_geo_opt_file(again, [records[0] | {"formula": float("nan")}])
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        geo.write_geo_opt_file(again, [records[0] | {"data": {1: "a", "1": "b"}}])
    assert file_digest(again) == file_digest(path) == index["sha256"]

    payload = bytearray(Path(again).read_bytes())
    payload[4] ^= 1  # gzip MTIME, outside the gzip payload CRC
    Path(again).write_bytes(payload)
    assert gzip.decompress(payload) == gzip.decompress(Path(path).read_bytes())
    with pytest.raises(ValueError, match="member checksum"):
        geo.read_geo_opt_record(again, "wbm-1-1", index)
    with pytest.raises(ValueError, match="checksum"):
        geo.verify_geo_opt_file(again)


@pytest.mark.parametrize("existing", [False, True])
def test_index_install_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, existing: bool
) -> None:
    """A failed index replacement must leave both files untouched."""
    path = f"{tmp_path}/geo.jsonl.gz"
    if existing:
        geo.write_geo_opt_file(path, sample_records(1))
    before = {item: item.read_bytes() for item in tmp_path.iterdir()}
    replace = geo.os.replace

    def fail_index(src: str, dest: str) -> None:
        if dest == geo.geo_index_path(path):
            raise OSError("index failure")
        replace(src, dest)

    monkeypatch.setattr(geo.os, "replace", fail_index)
    with pytest.raises(OSError, match="index failure"):
        geo.write_geo_opt_file(path, sample_records(2))
    assert {item: item.read_bytes() for item in tmp_path.iterdir()} == before


def sample_records(count: int) -> list[dict[str, Any]]:
    """One indexed batch or more of distinct material IDs."""
    base = dict(PREDICTION, structure=STRUCTURE.as_dict(verbosity=0))
    return [base | {"material_id": f"wbm-1-{idx}"} for idx in range(count)]


def test_geo_opt_index(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Rows are stored in numeric ID order across members, whatever the input order."""
    path = f"{tmp_path}/geo.jsonl.gz"
    # in stored order: wbm-2-01 is not canonical, so it must not share wbm-2-1's key
    ids = ["custom", "wbm-2-", *(f"wbm-2-{idx}" for idx in range(260))]
    ids += ["wbm-2-300", "wbm-2-01"]
    records = sample_records(len(ids))
    for row, mat_id in zip(records, ids, strict=True):
        row.update(material_id=mat_id, values=[-0.0, 1e-16, 0.25000000005, 2**55 + 1])
    records[0]["structure"] = STRUCTURE.as_dict()
    for key in OPTIMIZER_FIELDS:  # optional: older releases never recorded them
        del records[1][key]
    index = geo.write_geo_opt_file(path, records[::-1])
    assert len(index["offsets"]) == 3
    assert index["ranges"] == [
        ["custom", -1, -1, 0],
        ["wbm-2-", -1, -1, 0],
        ["wbm-2-", 0, 253, 0],
        ["wbm-2-", 254, 259, 1],
        ["wbm-2-", 300, 300, 1],
        ["wbm-2-01", -1, -1, 1],
    ]
    assert geo.verify_geo_opt_file(path) == index
    for mat_id in (*ids[:4], "wbm-2-253", "wbm-2-254", *ids[-2:]):  # 253 ends a member
        assert geo.read_geo_opt_record(path, mat_id, index)["material_id"] == mat_id
    for mat_id in ("wbm-2-291", "a"):  # in a gap, before the first range
        with pytest.raises(KeyError):
            geo.read_geo_opt_record(path, mat_id, index)
    expected = list(map(without_derived, records))
    decoded = list(geo.read_geo_opt_records(path))
    assert json.dumps(decoded, sort_keys=True) == json.dumps(expected, sort_keys=True)
    index["ranges"].append(index["ranges"][-1])
    with pytest.raises(ValueError, match="overlapping"):
        geo.read_geo_opt_record(path, ids[0], index)
    with gzip.open(geo.geo_index_path(path), "wt") as stream:
        stream.write('{"rows":1,"rows":2}')
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        geo.read_geo_opt_index(path)
    # files of past writers, which kept the input order, no longer verify
    monkeypatch.setattr(
        geo,
        "sorted",
        lambda items, key=None: sorted(items) if key is None else list(items),
        raising=False,
    )
    geo.write_geo_opt_file(path, records[::-1])
    with pytest.raises(ValueError, match="not in material ID order"):
        geo.verify_geo_opt_file(path)


@pytest.mark.parametrize(
    "field", ["n_steps", "converged", "energy", "abc", "duplicate", "empty"]
)
def test_validate_entire_file(tmp_path: Path, field: str) -> None:
    """Reject malformed rows beyond the scoring subset without replacing output."""
    path = f"{tmp_path}/geo.jsonl.gz"
    records = sample_records(1001)
    initial = geo.write_geo_opt_file(path, records[:1])
    records[-1] = copy.deepcopy(records[-1])
    invalid = {"n_steps": 1.5, "converged": "yes", "energy": None}
    if field == "abc":
        del records[-1]["structure"]["sites"][0][field]
    elif field == "duplicate":
        records[-1] = records[0]
    elif field == "empty":
        records.clear()
    else:
        records[-1][field] = invalid[field]
    message = {"duplicate": "Duplicate material_id 'wbm-1-0'", "empty": "Empty geo"}
    with pytest.raises(ValueError, match=message.get(field, "wbm-1-1000")):
        geo.write_geo_opt_file(path, records)
    assert geo.verify_geo_opt_file(path) == initial


@pytest.mark.parametrize(
    "failure", [None, "whole", "encoded", "wrong", "truncated", "stale"]
)
def test_http_member_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str | None
) -> None:
    """Reject servers that ignore, re-encode, shift or truncate a requested range."""
    path = f"{tmp_path}/geo.jsonl.gz"
    index = geo.write_geo_opt_file(path, sample_records(257))
    _, start, stop = index["offsets"]
    request = MagicMock()
    monkeypatch.setattr("requests.get", request)
    response = request.return_value.__enter__.return_value
    response.status_code = 200 if failure == "whole" else 206
    span = "0-5/6" if failure == "wrong" else f"{start}-{stop - 1}/{stop}"
    response.headers = {"Content-Range": f"bytes {span}"}
    if failure == "encoded":
        response.headers["Content-Encoding"] = "gzip"
    payload = bytearray(Path(path).read_bytes()[start:stop])
    if failure == "stale":
        payload[4] ^= 1
    response.raw = BytesIO(payload[:-1] if failure == "truncated" else payload)
    url, material_id = "https://figshare.com/files/12345", "wbm-1-256"
    if failure:
        body_errors = {"stale": "member checksum", "truncated": "member length"}
        error = body_errors.get(failure, "raw gzip range")
        with pytest.raises(ValueError, match=error):
            geo.read_geo_opt_record(url, material_id, index)
        if failure not in body_errors:
            assert response.raw.tell() == 0
    else:
        row = geo.read_geo_opt_record(url, material_id, index)
        assert row["material_id"] == material_id
    assert (
        request.call_args.args[0] == "https://api.figshare.com/v3/file/download/12345"
    )
    assert request.call_args.kwargs["headers"] == {
        "Range": f"bytes={start}-{stop - 1}",
        "Accept-Encoding": "identity",
    }
