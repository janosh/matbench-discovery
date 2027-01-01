"""Tests for deterministic data-only figure payload export."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
from typing import TYPE_CHECKING, Any
from unittest.mock import patch

import numpy as np
import pytest

from matbench_discovery import payload_numerics, site_payloads
from matbench_discovery.enums import Model

if TYPE_CHECKING:
    from pathlib import Path


@pytest.mark.parametrize(
    ("values", "expected"),
    [
        ([1, 2, 3], [1, 2, 3]),
        ([1.23456789, 2.0], [1.23457, 2.0]),
        ([1.0, float("nan"), float("inf")], [1.0, None, None]),
        (["Fe", "Co"], ["Fe", "Co"]),
        (None, []),
    ],
)
def test_round_list(values: list[Any] | None, expected: list[Any]) -> None:
    """round_list rounds floats, nulls non-finite values, and keeps other scalars."""
    assert payload_numerics.round_list(values) == expected


@pytest.mark.parametrize(
    ("n_values", "n_out", "expected"),
    [(6, 4, [0, 1, 3, 5]), (3, 5, [0, 1, 2]), (1, 5, [0])],
)
def test_evenly_spaced_indices(n_values: int, n_out: int, expected: list[int]) -> None:
    """Index sampling caps output at the number of distinct available entries."""
    assert payload_numerics.evenly_spaced_indices(n_values, n_out).tolist() == expected


def test_evenly_spaced_indices_rejects_empty_input() -> None:
    """No values to sample is an error, not an empty curve."""
    with pytest.raises(ValueError, match="expected positive sizes"):
        payload_numerics.evenly_spaced_indices(0, 5)


@pytest.mark.parametrize(
    ("n_values", "n_out"), [(6, 5), (10, 5), (100, 20), (1000, 50), (4, 5), (4, 2)]
)
def test_lttb_keeps_endpoints_and_peak(n_values: int, n_out: int) -> None:
    """LTTB keeps the endpoints and a lone peak in n_out points; curves that are short
    enough, or n_out < 3, pass through.
    """
    x_values = np.linspace(0, 10, n_values)
    y_values = np.zeros(n_values)
    y_values[n_values // 2] = 1
    downsampled_x, downsampled_y = payload_numerics.lttb(x_values, y_values, n_out)
    n_expected = n_out if 3 <= n_out < n_values else n_values
    assert len(downsampled_x) == len(downsampled_y) == n_expected
    assert np.all(np.diff(downsampled_x) > 0)
    assert downsampled_x[[0, -1]].tolist() == [0, 10]
    assert downsampled_x[downsampled_y == 1].tolist() == [x_values[n_values // 2]]


def test_lttb_picks_largest_triangles() -> None:
    """Of buckets 1-3, 4-6 and 7-10, the points kept span the largest triangles with
    the previous pick and the next bucket's mean.
    """
    y_values = np.array([0, 3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 7])
    picks = [0, 1, 6, 7, 11]
    x_values = np.arange(12) ** 1.5
    x_picked, y_picked = payload_numerics.lttb(x_values, y_values, 5)
    assert x_picked.tolist() == x_values[picks].tolist()
    assert y_picked.tolist() == [0, 3, 9, 2, 7]


def test_histogram_bins_raw_values() -> None:
    """Histogram returns centers, integer counts and width while dropping NaNs."""
    assert payload_numerics.histogram(
        [0.0, 0.1, 0.1, 0.9, float("nan")], bins=5, value_range=(0, 1)
    ) == {"x": [0.1, 0.3, 0.5, 0.7, 0.9], "y": [3, 0, 0, 0, 1], "bar_width": 0.2}


def test_artifact_manifest(tmp_path: Path) -> None:
    """Manifests hash an artifact's content without recording its path."""
    path = tmp_path / "artifact.csv"
    path.write_text("data")
    assert site_payloads.artifact_manifest("input", str(path)) == {
        "role": "input",
        "sha256": hashlib.sha256(b"data").hexdigest(),
        "size": 4,
    }


def test_recipe_source_code_ignores_docs_and_formatting(tmp_path: Path) -> None:
    """Comment, docstring and formatting edits keep recipe hashes; code edits don't."""
    sources = {
        "base": 'def f(x):\n    """Doc."""\n    return x + 1\n',
        "docs": '"""Mod."""\ndef f(x):\n    """New."""\n    return x+1  # one\n',
        "code": "def f(x):\n    return x + 2\n",
    }
    for name, text in sources.items():
        (tmp_path / f"{name}.py").write_text(text)
    code = {
        name: site_payloads.recipe_source_code(f"{tmp_path}/{name}.py")
        for name in sources
    }
    assert code["base"] == code["docs"] != code["code"]


def test_discovery_provenance_recipe_sources() -> None:
    """Discovery payloads hash the modules that load, score and round predictions."""
    with patch.object(
        site_payloads, "build_payload_provenance", return_value={}
    ) as builder:
        site_payloads.build_discovery_payload_provenance(
            generator=__file__, test_subset="test", parameters={}
        )
    sources = builder.call_args.kwargs["source_files"].values()
    assert {os.path.basename(path) for path in sources} == {
        "payload_numerics.py",
        "element_errors.py",
        "wbm.py",
        "discovery.py",
    }


JSON_GZ_PAYLOAD = {"models": [{"label": "demo", "x": [1, 2], "y": [3.5, 4.5]}]}


@pytest.mark.parametrize(
    ("existing_bytes", "preserve_existing"),
    [
        pytest.param(None, False, id="new-file-in-missing-dir"),
        pytest.param(
            gzip.compress(
                json.dumps(JSON_GZ_PAYLOAD, separators=(",", ":")).encode(),
                compresslevel=1,
            ),
            True,
            id="content-equal-gzip",
        ),
        pytest.param(b"\x1f\x8b\x08\x00", False, id="truncated-gzip"),
        pytest.param(b"this is not a gzip stream", False, id="not-gzip"),
    ],
)
def test_write_json_gz(
    tmp_path: Path, existing_bytes: bytes | None, preserve_existing: bool
) -> None:
    """write_json_gz makes parent dirs, keeps equal gzip bytes, rewrites bad files."""
    out_dir = tmp_path / "sub" / "dir"
    path = f"{out_dir}/demo.json.gz"
    if existing_bytes is not None:
        out_dir.mkdir(parents=True)
        (out_dir / "demo.json.gz").write_bytes(existing_bytes)
    size = site_payloads.write_json_gz(path, JSON_GZ_PAYLOAD)
    written_bytes = (out_dir / "demo.json.gz").read_bytes()
    assert size == len(written_bytes)
    if preserve_existing:
        assert written_bytes == existing_bytes
    else:
        assert json.loads(gzip.decompress(written_bytes)) == JSON_GZ_PAYLOAD


def make_metadata(
    tmp_path: Path,
    *,
    parameters: dict[str, object] | None = None,
) -> dict[str, Any]:
    """Build valid test identity and audit metadata from exact source bytes."""
    benchmark_path = tmp_path / "benchmark.csv"
    benchmark_path.write_text("benchmark")
    return site_payloads.build_payload_provenance(
        generator=__file__,
        benchmark_inputs={"benchmark": str(benchmark_path)},
        source_files={},
        parameters=parameters or {"rounding_decimals": 5},
        packages=(),
    )


def make_model(
    tmp_path: Path,
    model_key: str,
    value: object,
    *,
    input_content: str | None = None,
) -> dict[str, Any]:
    """Build one valid model record with a path-free input manifest."""
    content = input_content or f"input-{model_key}"
    input_path = tmp_path / f"{model_key}.csv"
    input_path.write_text(content)
    return {
        "model_key": model_key,
        "label": model_key.upper(),
        "input_artifacts": [
            site_payloads.artifact_manifest("predictions", str(input_path))
        ],
        "value": value,
    }


def read_test_payload(path: str) -> dict[str, Any]:
    """Read a payload with its base sections and models in one mapping."""
    base, models = site_payloads.read_jsonl_payload(path)
    return base | {"models": models}


def write_test_payload(
    path: str,
    tmp_path: Path,
    models: list[dict[str, Any]],
    *,
    shared: object = 1,
    metadata: dict[str, Any] | None = None,
    target_keys: set[str] | None = None,
) -> dict[str, Any]:
    """Write and read one complete test payload."""
    site_payloads.write_jsonl_payload(
        path,
        {
            **(metadata or make_metadata(tmp_path)),
            "shared": shared,
            "models": models,
        },
        target_keys=target_keys,
    )
    return read_test_payload(path)


def test_write_jsonl_is_canonical_and_byte_deterministic(tmp_path: Path) -> None:
    """Schema-v2 JSONL is base-first, sorted, canonical, terminated and stable."""
    path = f"{tmp_path}/payload.jsonl"
    models = [
        make_model(tmp_path, "model-b", [2]),
        make_model(tmp_path, "model-a", [1]),
    ]
    write_test_payload(path, tmp_path, models)
    assert [model["model_key"] for model in models] == ["model-b", "model-a"]
    with open(path, "rb") as file:
        first_bytes = file.read()
    assert first_bytes.endswith(b"\n")
    assert b"\r" not in first_bytes
    lines = first_bytes.decode().splitlines()
    assert list(json.loads(lines[0])) == ["_base"]
    assert set(json.loads(lines[0])["_base"]) == {
        "schema_version",
        "identity",
        "audit",
        "derived",
    }
    assert [json.loads(line)["model_key"] for line in lines[1:]] == [
        "model-a",
        "model-b",
    ]
    assert all(line == site_payloads.canonical_json(json.loads(line)) for line in lines)
    write_test_payload(path, tmp_path, models)
    with pytest.raises(ValueError, match="payload without models"):
        write_test_payload(path, tmp_path, [])
    with open(path, "rb") as file:
        assert file.read() == first_bytes


@pytest.mark.parametrize(
    ("overrides", "count", "match"),
    [
        ({"input_artifacts": []}, 1, "non-empty"),
        ({}, 2, "unique"),
        ({"color": "red"}, 1, "site styling keys"),
        ({"visible": False}, 1, "site styling keys"),
    ],
)
def test_writer_rejects_invalid_model_identity(
    tmp_path: Path, overrides: dict[str, object], count: int, match: str
) -> None:
    """Every model line needs one unique canonical key and non-empty artifacts."""
    model = make_model(tmp_path, "model-a", [1]) | overrides
    with pytest.raises(ValueError, match=match):
        write_test_payload(f"{tmp_path}/bad.jsonl", tmp_path, [model] * count)


BENCHMARK_INPUT = "0._base.identity.benchmark_inputs.0"
RECIPE_SOURCE = "0._base.identity.recipe.sources.0"
MANIFEST_ENTRY = {"role": "benchmark", "sha256": "0" * 64, "size": 1}


@pytest.mark.parametrize(
    ("json_path", "value", "match"),
    [
        ("0", {}, "_base must be the first"),
        ("0._base", [], "must be objects"),
        ("0._base", {}, "must contain schema_version, identity, audit, and derived"),
        ("0._base.schema_version", 1, "Expected payload schema_version=2"),
        ("0._base.identity", [], "identity must be an object"),
        ("0._base.identity.extra", 1, "identity must contain"),
        (f"{BENCHMARK_INPUT}.sha256", "ab", "Invalid manifest SHA-256 for role 'ben"),
        (f"{BENCHMARK_INPUT}.size", True, "Invalid manifest byte size"),
        (f"{BENCHMARK_INPUT}.role", "a/b", "Invalid manifest role: 'a/b'"),
        (f"{BENCHMARK_INPUT}.role", "", "Invalid manifest role: ''"),
        (
            "0._base.identity.benchmark_inputs",
            [MANIFEST_ENTRY] * 2,
            "roles must be unique and sorted",
        ),
        *(
            (f"{RECIPE_SOURCE}.path", path, "must be repo-relative POSIX")
            for path in ("/a/gen.py", "C:/gen.py", "a/../gen.py", "./gen.py", r"a\b.py")
        ),
        (f"{RECIPE_SOURCE}.size", 1, "recipe SHA-256 does not match"),
        ("0._base.identity.parameters", [], "parameters must be an object"),
        ("0._base.audit.host", "x", "audit must contain runtime"),
        ("0._base.audit.runtime.python", "", "version must be a non-empty string"),
        ("0._base.audit.runtime.packages.ase", 3, "names and versions must be strings"),
        ("0._base.derived", [], "derived must be an object"),
        ("1.model_key", "Model_A", "Invalid canonical model_key: 'Model_A'"),
        ("1.model_key", "model-c", "not sorted by model_key"),
        ("2.model_key", "model-a", "model_key values must be unique"),
        ("1.label", "", "no display label"),
        ("1.input_artifacts", None, "must be non-empty lists"),
    ],
    ids=str,
)
def test_read_jsonl_payload_rejects_schema_violations(
    tmp_path: Path, json_path: str, value: object, match: str
) -> None:
    """Each corruption of a valid payload fails with its specific schema error."""
    path = tmp_path / "payload.jsonl"
    models = [make_model(tmp_path, key, [1]) for key in ("model-a", "model-b")]
    write_test_payload(str(path), tmp_path, models)
    records = [json.loads(line) for line in path.read_text().splitlines()]
    # control: the valid payload also reads when it isn't serialized canonically
    path.write_text("".join(f"{json.dumps(record)}\n" for record in records))
    assert read_test_payload(str(path))["models"] == models

    target: Any = records
    *parents, last = [
        int(key) if key.isdigit() else key for key in json_path.split(".")
    ]
    for key in parents:
        target = target[key]
    target[last] = value
    path.write_text("".join(f"{json.dumps(record)}\n" for record in records))
    with pytest.raises((TypeError, ValueError), match=match):
        site_payloads.read_jsonl_payload(str(path))


def test_writer_replaces_targeted_records_or_full_payload(tmp_path: Path) -> None:
    """Targeted writes preserve peers while full writes replace the payload."""
    path = f"{tmp_path}/payload.jsonl"
    model_a = make_model(tmp_path, "model-a", [1])
    model_b = make_model(tmp_path, "model-b", [2])
    before = write_test_payload(path, tmp_path, [model_a, model_b])
    with pytest.raises(ValueError, match="unselected model keys"):
        write_test_payload(path, tmp_path, [model_a, model_b], target_keys={"model-a"})
    changed_a = make_model(
        tmp_path, "model-a", [9], input_content="changed-model-a-input"
    )
    metadata = make_metadata(tmp_path)
    metadata["audit"]["runtime"]["python"] = "0.0.0"
    after = write_test_payload(
        path,
        tmp_path,
        [changed_a],
        metadata=metadata,
        target_keys={"model-a"},
    )
    assert after["models"] == [changed_a, model_b]
    assert before | {"audit": metadata["audit"], "models": after["models"]} == after
    with pytest.raises(ValueError, match="identity changed"):
        write_test_payload(
            path,
            tmp_path,
            [changed_a],
            metadata=make_metadata(tmp_path, parameters={"changed": True}),
            target_keys={"model-a"},
        )
    with pytest.raises(ValueError, match="shared data changed"):
        write_test_payload(
            path, tmp_path, [changed_a], shared=999, target_keys={"model-a"}
        )
    removed = write_test_payload(path, tmp_path, [], target_keys={"model-a"})
    assert removed["models"] == [model_b]
    model_c = make_model(tmp_path, "model-c", [3])
    metadata = make_metadata(tmp_path, parameters={"version": 2})
    with pytest.raises(ValueError, match="identity and roster changed together"):
        write_test_payload(
            path, tmp_path, [model_b, model_c], shared=2, metadata=metadata
        )
    roster_updated = write_test_payload(path, tmp_path, [model_b, model_c])
    assert roster_updated["models"] == [model_b, model_c]
    replaced = write_test_payload(
        path, tmp_path, [model_b, model_c], shared=2, metadata=metadata
    )
    assert replaced == roster_updated | dict(
        identity=metadata["identity"], derived={"shared": 2}
    )
    metadata["audit"].pop("runtime")
    with pytest.raises(ValueError, match="audit must contain runtime"):
        write_test_payload(
            path, tmp_path, [model_b, model_c], shared=2, metadata=metadata
        )


@pytest.mark.parametrize("target_keys", [None, {"model-a"}], ids=["full", "targeted"])
def test_writer_allows_labels_but_rejects_data_changes_with_unchanged_inputs(
    tmp_path: Path, target_keys: set[str] | None
) -> None:
    """Stable computation inputs permit labels but not derived-data changes."""
    path = f"{tmp_path}/payload.jsonl"
    model = make_model(tmp_path, "model-a", [1])
    write_test_payload(path, tmp_path, [model])
    relabeled = write_test_payload(
        path, tmp_path, [model | {"label": "Renamed"}], target_keys=target_keys
    )
    assert relabeled["models"][0]["label"] == "Renamed"
    with pytest.raises(ValueError, match="changed data with unchanged inputs"):
        write_test_payload(
            path,
            tmp_path,
            [model | {"value": [2]}],
            target_keys=target_keys,
        )


def test_payload_writers_reject_nan(tmp_path: Path) -> None:
    """Both payload writers reject non-standard NaN JSON tokens."""
    with pytest.raises(ValueError, match="Out of range float"):
        site_payloads.write_json_gz(f"{tmp_path}/bad.json.gz", {"y": [float("nan")]})
    model = make_model(tmp_path, "model-a", [float("nan")])
    with pytest.raises(ValueError, match="Out of range float"):
        write_test_payload(f"{tmp_path}/bad.jsonl", tmp_path, [model])


@pytest.mark.parametrize("model_names", [None, ["chgnet_0_3_0", "mace_mp_0"]])
def test_write_site_payload_targets(
    monkeypatch: pytest.MonkeyPatch, model_names: list[str] | None
) -> None:
    """None rewrites the full roster; a model list updates only those model keys."""
    monkeypatch.setattr("matbench_discovery.SITE_FIG_DATA", "/figs")
    models = None if model_names is None else [Model[name] for name in model_names]
    with patch.object(site_payloads, "write_jsonl_payload") as write:
        site_payloads.write_site_payload("roc", {}, target_models=models)
    expected_keys = None if models is None else {model.key for model in models}
    write.assert_called_once_with("/figs/roc.jsonl", {}, target_keys=expected_keys)
