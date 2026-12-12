"""Tests for deterministic data-only figure payload export."""

from __future__ import annotations

import gzip
import hashlib
import json
from typing import TYPE_CHECKING, Any
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest

from matbench_discovery import payload_numerics, site_payloads
from matbench_discovery.enums import Model

if TYPE_CHECKING:
    from collections.abc import Callable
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
def test_evenly_spaced_indices_are_distinct_and_bounded(
    n_values: int, n_out: int, expected: list[int]
) -> None:
    """Index sampling caps output at the number of distinct available entries."""
    assert payload_numerics.evenly_spaced_indices(n_values, n_out).tolist() == expected


@pytest.mark.parametrize(
    ("n_values", "n_out"), [(6, 5), (10, 5), (100, 20), (1000, 50)]
)
def test_lttb_keeps_endpoints_and_exact_count(n_values: int, n_out: int) -> None:
    """LTTB keeps both endpoints and returns exactly the requested sample count."""
    x_values = np.linspace(0, 10, n_values)
    y_values = np.sin(x_values)
    downsampled_x, downsampled_y = payload_numerics.lttb(x_values, y_values, n_out)
    assert len(downsampled_x) == len(downsampled_y) == n_out
    assert np.all(np.diff(downsampled_x) > 0)
    assert downsampled_x[0] == x_values[0]
    assert downsampled_x[-1] == x_values[-1]
    assert downsampled_y[0] == y_values[0]
    assert downsampled_y[-1] == y_values[-1]


def test_histogram_bins_raw_values() -> None:
    """Histogram returns centers, integer counts and width while dropping NaNs."""
    result = payload_numerics.histogram(
        [0.0, 0.1, 0.1, 0.9, float("nan")], bins=10, value_range=(0, 1)
    )
    assert set(result) == {"x", "y", "bar_width"}
    assert len(result["x"]) == len(result["y"]) == 10
    assert sum(result["y"]) == 4
    assert result["bar_width"] == pytest.approx(0.1)
    assert result["x"][0] == pytest.approx(0.05)


def test_sankey_payload() -> None:
    """NaN rows drop, nodes per side carry linked-row counts, no linked rows raises."""
    df_spg = pd.DataFrame(
        {"dft": [1, 1, 2, 2, 2, None], "ml": [1, 3, 2, 2, 1, 5]}
    ).convert_dtypes()
    assert payload_numerics.sankey_payload(df_spg, "dft", "ml") == {
        "labels": ["2: 3", "1: 2", "2: 2", "1: 2", "3: 1"],
        "source": [0, 0, 1, 1],
        "target": [2, 3, 3, 4],
        "value": [2, 1, 1, 1],
    }
    with pytest.raises(ValueError, match="no rows with both"):
        payload_numerics.sankey_payload(df_spg.iloc[5:], "dft", "ml")


@pytest.mark.parametrize(
    ("role", "file_name", "error_cls", "error_match"),
    [
        ("input", "artifact.csv", None, None),
        ("", "artifact.csv", ValueError, "non-empty logical name"),
        ("nested/role", "artifact.csv", ValueError, "non-empty logical name"),
        ("input", "missing.csv", FileNotFoundError, "Payload input file not found"),
    ],
)
def test_artifact_manifest(
    tmp_path: Path,
    role: str,
    file_name: str,
    error_cls: type[Exception] | None,
    error_match: str | None,
) -> None:
    """Manifests hash content without paths; bad roles and missing files raise."""
    (tmp_path / "artifact.csv").write_text("data")
    path = str(tmp_path / file_name)
    if error_cls is None:
        assert site_payloads.artifact_manifest(role, path) == {
            "role": role,
            "sha256": hashlib.sha256(b"data").hexdigest(),
            "size": 4,
        }
        return
    with pytest.raises(error_cls, match=error_match):
        site_payloads.artifact_manifest(role, path)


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


@pytest.mark.parametrize("hull_dist", [True, False])
def test_discovery_provenance_recipe_sources(hull_dist: bool) -> None:
    """Hull-dist payloads add payload_numerics + stability_metrics sources."""
    with patch.object(
        site_payloads, "build_payload_provenance", return_value={}
    ) as builder:
        site_payloads.build_discovery_payload_provenance(
            generator=__file__,
            test_subset="test",
            parameters={},
            source_files={"extra": __file__},
            hull_dist=hull_dist,
        )
    sources = builder.call_args.kwargs["source_files"]
    hull_roles = {"payload_numerics", "stability_metrics"} if hull_dist else set()
    assert set(sources) == {"extra"} | hull_roles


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
    return site_payloads.read_jsonl_payload(path)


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


def _base(records: list[dict[str, Any]]) -> dict[str, Any]:
    """Base record of a JSONL payload's parsed lines."""
    return records[0]["_base"]


def _identity(records: list[dict[str, Any]]) -> dict[str, Any]:
    """Identity block of a JSONL payload's parsed lines."""
    return _base(records)["identity"]


def _recipe_source(records: list[dict[str, Any]]) -> dict[str, Any]:
    """First recipe source manifest entry of a JSONL payload's parsed lines."""
    return _identity(records)["recipe"]["sources"][0]


@pytest.mark.parametrize(
    ("corrupt", "error_cls", "match"),
    [
        (lambda recs: recs.reverse(), ValueError, "_base must be the first"),
        # control: the uncorrupted, non-canonically re-serialized payload reads fine
        (lambda _recs: None, None, None),
        (
            lambda recs: recs.insert(1, recs.pop()),
            ValueError,
            "not sorted by model_key",
        ),
        (lambda recs: _base(recs).pop("derived"), ValueError, "must contain schema"),
        (
            lambda recs: _base(recs).update(schema_version=1),
            ValueError,
            "Expected payload schema_version=2",
        ),
        (
            lambda recs: _base(recs).update(identity=[]),
            TypeError,
            "identity must be an object",
        ),
        (
            lambda recs: _identity(recs).update(extra=1),
            ValueError,
            "identity must contain",
        ),
        (
            lambda recs: _identity(recs)["benchmark_inputs"][0].update(sha256="ab"),
            ValueError,
            "Invalid manifest SHA-256 for role 'benchmark'",
        ),
        (
            lambda recs: _identity(recs)["benchmark_inputs"][0].update(size=True),
            ValueError,
            "Invalid manifest byte size",
        ),
        (
            lambda recs: _identity(recs)["benchmark_inputs"].append(
                _identity(recs)["benchmark_inputs"][0]
            ),
            ValueError,
            "roles must be unique and sorted",
        ),
        (
            lambda recs: _identity(recs)["benchmark_inputs"][0].update(role="a/b"),
            ValueError,
            "Invalid manifest role",
        ),
        (
            lambda recs: _recipe_source(recs).update(path="/abs/gen.py"),
            ValueError,
            "repo-relative POSIX",
        ),
        (
            lambda recs: _recipe_source(recs).update(path="C:/abs/gen.py"),
            ValueError,
            "repo-relative POSIX",
        ),
        (
            lambda recs: _recipe_source(recs).update(path="tests/../gen.py"),
            ValueError,
            "repo-relative POSIX",
        ),
        (
            lambda recs: _recipe_source(recs).update(size=1),
            ValueError,
            "recipe SHA-256 does not match",
        ),
        (
            lambda recs: _identity(recs).update(parameters=[]),
            TypeError,
            "parameters must be an object",
        ),
        (
            lambda recs: _base(recs)["audit"].update(host="x"),
            ValueError,
            "audit must contain runtime",
        ),
        (
            lambda recs: _base(recs)["audit"]["runtime"].update(python=""),
            ValueError,
            "Python version must be a non-empty string",
        ),
        (
            lambda recs: _base(recs)["audit"]["runtime"].update(packages={"ase": 3}),
            TypeError,
            "package names and versions must be strings",
        ),
        (
            lambda recs: _base(recs).update(derived=[]),
            TypeError,
            "derived must be an object",
        ),
        (
            lambda recs: recs[1].update(model_key="Model_A"),
            ValueError,
            "Invalid canonical model_key: 'Model_A'",
        ),
        (lambda recs: recs[1].update(label=""), ValueError, "no display label"),
        (
            lambda recs: recs[1].pop("input_artifacts"),
            TypeError,
            "Artifact manifests must be lists",
        ),
        (
            lambda recs: recs[2].update(model_key="model-a"),
            ValueError,
            "model_key values must be unique",
        ),
    ],
)
def test_read_jsonl_payload_rejects_schema_violations(
    tmp_path: Path,
    corrupt: Callable[[list[dict[str, Any]]], object],
    error_cls: type[Exception] | None,
    match: str | None,
) -> None:
    """Each corruption of a valid payload fails with its specific schema error."""
    path = f"{tmp_path}/payload.jsonl"
    models = [make_model(tmp_path, key, [1]) for key in ("model-a", "model-b")]
    write_test_payload(path, tmp_path, models)
    with open(path, encoding="utf-8") as file:
        records = [json.loads(line) for line in file]
    corrupt(records)
    with open(path, "w", encoding="utf-8") as file:
        file.writelines(f"{json.dumps(record)}\n" for record in records)
    if error_cls is None:
        models = site_payloads.read_jsonl_payload(path)["models"]
        assert [model["model_key"] for model in models] == ["model-a", "model-b"]
        return
    with pytest.raises(error_cls, match=match):
        site_payloads.read_jsonl_payload(path)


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
    assert replaced == roster_updated | dict(identity=metadata["identity"], shared=2)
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
    with patch.object(site_payloads, "write_jsonl_payload", return_value=3) as write:
        assert site_payloads.write_site_payload("roc", {}, target_models=models) == 3
    expected_keys = None if models is None else {model.key for model in models}
    write.assert_called_once_with("/figs/roc.jsonl", {}, target_keys=expected_keys)
