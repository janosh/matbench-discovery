"""Export deterministic analysis payloads for the Svelte site.

Payloads are *data-only*: series arrays plus data-derived stats (MAE, AUC, F1, ...).
All presentation (axes, ref lines, legends, per-model colors, render order, default
visibility) lives inline in the Svelte pages that import these files.
site/src/figs/payloads.d.ts documents the expected payload shapes.

Static payloads use deterministic gzip. Multi-model payloads use canonical JSONL with
one shared ``_base`` record followed by one line per immutable ``model_key``.
"""

from __future__ import annotations

import ast
import contextlib
import gzip
import hashlib
import importlib.metadata
import json
import operator
import os
import re
import sys
import zlib
from itertools import starmap
from typing import TYPE_CHECKING, Any, Final

from matbench_discovery import PKG_DIR, ROOT, payload_numerics, repo_relative_path
from matbench_discovery.enums import MODEL_KEY_PATTERN, DataFiles, Model

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping, Sequence

PAYLOAD_SCHEMA_VERSION: Final = 2
# repo-relative POSIX path of a Python file, without empty, "." or ".." segments
RECIPE_SOURCE_PATH: Final = r"([A-Za-z0-9_-][A-Za-z0-9_.-]*/)*[A-Za-z0-9_-]+\.py"


def canonical_json(data: object) -> str:
    """Serialize JSON data canonically for hashing and exact comparisons."""
    return json.dumps(data, allow_nan=False, separators=(",", ":"), sort_keys=True)


def canonical_sha256(data: object) -> str:
    """Return SHA-256 of the UTF-8 canonical JSON representation of ``data``."""
    return hashlib.sha256(canonical_json(data).encode()).hexdigest()


def artifact_manifest(role: str, path: str) -> dict[str, str | int]:
    """Build a path-free content manifest for one benchmark or model artifact."""
    # hash and stat the same open descriptor so size and digest describe one file state
    with open(path, "rb") as file:
        sha256 = hashlib.file_digest(file, "sha256").hexdigest()
        size = os.fstat(file.fileno()).st_size
    return {"role": role, "sha256": sha256, "size": size}


def model_payload_identity(
    model: Model, artifact_role: str, artifact_path: str
) -> dict[str, Any]:
    """Return mandatory stable identity and input provenance for one model record."""
    return {
        "model_key": model.key,
        "label": model.label,
        "input_artifacts": [artifact_manifest(artifact_role, artifact_path)],
    }


def discovery_model_identity(model: Model) -> dict[str, Any]:
    """Return payload identity for a model's discovery predictions."""
    return model_payload_identity(model, "discovery_predictions", model.discovery_path)


def recipe_source_code(path: str) -> bytes:
    """Return a Python file's code without comments, docstrings or formatting, so
    edits that cannot change a computation leave payload recipe hashes unchanged.
    """
    with open(path, encoding="utf-8") as file:
        tree = ast.parse(file.read())  # parsing drops comments and formatting
    for node in ast.walk(tree):
        is_scope = isinstance(
            node, ast.Module | ast.ClassDef | ast.FunctionDef | ast.AsyncFunctionDef
        )
        if is_scope and ast.get_docstring(node, clean=False) is not None:
            node.body = node.body[1:] or [ast.Pass()]
    return ast.unparse(tree).encode()


def recipe_digests(*paths: str) -> dict[str, str]:
    """SHA-256 of the code in each Python file, keyed by its path in the repo."""
    return {
        path: hashlib.sha256(recipe_source_code(f"{ROOT}/{path}")).hexdigest()
        for path in paths
    }


def _source_manifest(role: str, path: str) -> dict[str, str | int]:
    """Build a content manifest for one repo-owned Python recipe source file."""
    relative_path = repo_relative_path(path)
    code = recipe_source_code(f"{ROOT}/{relative_path}")
    sha256 = hashlib.sha256(code).hexdigest()
    return {"role": role, "sha256": sha256, "size": len(code), "path": relative_path}


def build_payload_provenance(
    *,
    generator: str,
    benchmark_inputs: Mapping[str, str],
    source_files: Mapping[str, str],
    parameters: Mapping[str, Any],
    packages: Sequence[str],
) -> dict[str, Any]:
    """Build separate computation identity and informational runtime audit data."""
    benchmark_manifest = sorted(
        starmap(artifact_manifest, benchmark_inputs.items()),
        key=lambda entry: str(entry["role"]),
    )
    source_manifest = sorted(
        starmap(_source_manifest, {"generator": generator, **source_files}.items()),
        key=lambda entry: str(entry["role"]),
    )
    return {
        "identity": {
            "benchmark_inputs": benchmark_manifest,
            "recipe": {
                "sources": source_manifest,
                "sha256": canonical_sha256(source_manifest),
            },
            "parameters": dict(parameters),
        },
        "audit": {
            "runtime": {
                "python": sys.version.split()[0],
                "packages": {
                    package: importlib.metadata.version(package)
                    for package in sorted(set(packages))
                },
            },
        },
    }


def build_discovery_payload_provenance(
    *,
    generator: str,
    test_subset: str,
    parameters: Mapping[str, Any],
    benchmark_inputs: Mapping[str, str] | None = None,
    packages: Sequence[str] = (),
) -> dict[str, Any]:
    """Build discovery identity from the benchmark, the generator and the modules that
    load, score and round predictions.
    """
    from matbench_discovery.metrics.discovery import ENERGY_DECIMALS, MAX_E_FORM_ERROR

    return build_payload_provenance(
        generator=generator,
        benchmark_inputs={"wbm_summary": DataFiles.wbm_summary.path}
        | dict(benchmark_inputs or {}),
        source_files={
            "payload_numerics": payload_numerics.__file__,
            "prediction_errors": f"{PKG_DIR}/metrics/element_errors.py",
            "prediction_loader": f"{PKG_DIR}/wbm.py",
            "stability_metrics": f"{PKG_DIR}/metrics/discovery.py",
        },
        parameters={
            "max_formation_energy_error": MAX_E_FORM_ERROR,
            "energy_decimals": ENERGY_DECIMALS,
            "test_subset": test_subset,
            **parameters,
        },
        packages=("numpy", "pandas", *packages),
    )


# === IO ===
def write_json_gz(path: str, data: dict[str, Any]) -> int:
    """Write deterministic gzipped JSON; return compressed byte size.

    Skips the write when the existing file already decompresses to the same JSON:
    different zlib builds encode identical input to different (valid) gzip streams,
    so unconditional rewrites would churn committed payloads across CI runners.
    """
    text = json.dumps(data, allow_nan=False, ensure_ascii=False, separators=(",", ":"))
    payload = text.encode()
    # a missing/corrupt existing file falls through to the (re)write below. Per the
    # gzip docs, invalid files raise OSError (BadGzipFile), EOFError (truncation)
    # or zlib.error (corrupt deflate stream)
    with contextlib.suppress(OSError, EOFError, zlib.error), gzip.open(path) as file:
        if file.read() == payload:
            return os.path.getsize(path)
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)  # "." for bare filenames
    compressed = gzip.compress(payload, compresslevel=9, mtime=0)
    with open(path, "wb") as file:
        return file.write(compressed)


def _validate_artifact_manifest(entries: object, *, source_files: bool = False) -> None:
    """Validate a canonical artifact or recipe-source manifest."""
    if not isinstance(entries, list) or not entries:
        raise ValueError(f"Artifact manifests must be non-empty lists, got {entries}")
    expected_keys = {"role", "sha256", "size"} | ({"path"} if source_files else set())
    roles: list[str] = []
    for entry in entries:
        if not isinstance(entry, dict):
            raise TypeError("Manifest entries must be objects")
        if set(entry) != expected_keys:
            raise ValueError(f"Manifest entries must contain {sorted(expected_keys)}")
        role = entry["role"]
        if not isinstance(role, str) or re.fullmatch(r"[A-Za-z0-9_.-]+", role) is None:
            raise ValueError(f"Invalid manifest role: {role!r}")
        sha256 = entry["sha256"]
        if not isinstance(sha256, str) or re.fullmatch(r"[0-9a-f]{64}", sha256) is None:
            raise ValueError(f"Invalid manifest SHA-256 for role {role!r}")
        if type(entry["size"]) is not int or entry["size"] < 0:
            raise ValueError(f"Invalid manifest byte size for role {role!r}")
        path = entry.get("path", "")
        if source_files and not re.fullmatch(RECIPE_SOURCE_PATH, str(path)):
            raise ValueError(
                f"Recipe source path must be repo-relative POSIX: {path!r}"
            )
        roles.append(role)
    if roles != sorted(set(roles)):
        raise ValueError("Manifest roles must be unique and sorted")


def _validate_payload(base: dict[str, Any], models: list[dict[str, Any]]) -> None:
    """Validate the strict schema-v2 payload contract."""
    if set(base) != {"schema_version", "identity", "audit", "derived"}:
        raise ValueError(
            "Payload _base must contain schema_version, identity, audit, and derived"
        )
    if base.get("schema_version") != PAYLOAD_SCHEMA_VERSION:
        raise ValueError(f"Expected payload schema_version={PAYLOAD_SCHEMA_VERSION}")
    identity = base["identity"]
    if not isinstance(identity, dict):
        raise TypeError("Payload _base.identity must be an object")
    expected_identity = {"benchmark_inputs", "recipe", "parameters"}
    if set(identity) != expected_identity:
        raise ValueError(f"Payload identity must contain {sorted(expected_identity)}")
    _validate_artifact_manifest(identity["benchmark_inputs"])
    recipe = identity["recipe"]
    if not isinstance(recipe, dict) or set(recipe) != {"sources", "sha256"}:
        raise ValueError("Payload recipe must contain sources and sha256")
    _validate_artifact_manifest(recipe["sources"], source_files=True)
    if recipe["sha256"] != canonical_sha256(recipe["sources"]):
        raise ValueError("Payload recipe SHA-256 does not match its source manifest")
    if not isinstance(identity["parameters"], dict):
        raise TypeError("Payload identity parameters must be an object")
    audit = base["audit"]
    if not isinstance(audit, dict) or set(audit) != {"runtime"}:
        raise ValueError("Payload audit must contain runtime")
    runtime = audit["runtime"]
    if not isinstance(runtime, dict) or set(runtime) != {"python", "packages"}:
        raise ValueError("Payload runtime must contain Python and package versions")
    if not isinstance(runtime["python"], str) or not runtime["python"]:
        raise ValueError("Payload runtime Python version must be a non-empty string")
    packages = runtime["packages"]
    if not isinstance(packages, dict):
        raise TypeError("Payload runtime packages must be an object")
    if not all(
        isinstance(package, str) and isinstance(version, str)
        for package, version in packages.items()
    ):
        raise TypeError("Payload runtime package names and versions must be strings")
    if not isinstance(base["derived"], dict):
        raise TypeError("Payload _base.derived must be an object")
    for model in models:
        model_key = model.get("model_key")
        if not isinstance(model_key, str):
            raise TypeError(f"Invalid canonical model_key: {model_key!r}")
        if not MODEL_KEY_PATTERN.fullmatch(model_key):
            raise ValueError(f"Invalid canonical model_key: {model_key!r}")
        label = model.get("label")
        if not isinstance(label, str) or not label:
            raise ValueError(f"Payload record {model_key!r} has no display label")
        _validate_artifact_manifest(model.get("input_artifacts"))
    if len(models) != len({model["model_key"] for model in models}):
        raise ValueError("Payload model_key values must be unique")


def read_jsonl_payload(path: str) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Read and validate a schema-v2 payload's base record and its model records."""
    with open(path, encoding="utf-8") as file:
        records = [json.loads(line) for line in file]
    if not records or not isinstance(records[0], dict) or set(records[0]) != {"_base"}:
        raise ValueError(f"{path}: _base must be the first JSONL record")
    base, models = records[0]["_base"], records[1:]
    if not all(isinstance(record, dict) for record in (base, *models)):
        raise TypeError(f"{path}: JSONL records must be objects")
    _validate_payload(base, models)
    model_keys = [model["model_key"] for model in models]
    if model_keys != sorted(model_keys):
        raise ValueError(f"{path}: model records are not sorted by model_key")
    return base, models


def write_jsonl_payload(
    path: str, payload: dict[str, Any], *, target_keys: set[str] | None
) -> None:
    """Replace a full payload or splice records selected by immutable model key."""
    fresh_models: list[dict[str, Any]] = payload["models"]
    if target_keys is None and not fresh_models:
        raise ValueError(f"{path}: refusing to write a payload without models")
    if styled := [mod for mod in fresh_models if {"color", "visible"} & set(mod)]:
        raise ValueError(f"site styling keys color/visible in {styled}")
    fresh_base = {
        "schema_version": PAYLOAD_SCHEMA_VERSION,
        "identity": payload["identity"],
        "audit": payload["audit"],
        "derived": {
            key: value
            for key, value in payload.items()
            if key not in {"identity", "audit", "models"}
        },
    }
    _validate_payload(fresh_base, fresh_models)
    fresh_by_key = {model["model_key"]: model for model in fresh_models}
    if target_keys is not None and (unexpected := fresh_by_key.keys() - target_keys):
        raise ValueError(
            f"{path}: targeted payload contains unselected model keys "
            f"{sorted(unexpected)}"
        )

    peers: list[dict[str, Any]] = []
    if os.path.isfile(path):
        committed_base, committed_models = read_jsonl_payload(path)
        committed_by_key = {model["model_key"]: model for model in committed_models}
        if canonical_json(committed_base["identity"]) != canonical_json(
            fresh_base["identity"]
        ):
            if target_keys is not None:
                raise ValueError(
                    f"{path}: targeted payload identity changed; use --full-roster"
                )
            if committed_by_key.keys() != fresh_by_key.keys():
                raise ValueError(
                    f"{path}: payload identity and roster changed together; "
                    "commit them separately"
                )
        else:
            if canonical_json(committed_base["derived"]) != canonical_json(
                fresh_base["derived"]
            ):
                raise ValueError(f"{path}: shared data changed with unchanged identity")
            for model_key in committed_by_key.keys() & fresh_by_key.keys():
                old_model = committed_by_key[model_key]
                new_model = fresh_by_key[model_key]
                expected = old_model | {"label": new_model["label"]}
                if old_model["input_artifacts"] == new_model[
                    "input_artifacts"
                ] and canonical_json(expected) != canonical_json(new_model):
                    raise ValueError(
                        f"{path}: {model_key!r} changed data with unchanged inputs"
                    )
        if target_keys is not None:
            peers = [
                mod for mod in committed_models if mod["model_key"] not in target_keys
            ]
    elif target_keys is not None:
        raise FileNotFoundError(
            f"{path} not found: targeted runs require an existing payload"
        )

    models = sorted([*peers, *fresh_models], key=operator.itemgetter("model_key"))
    body = "".join(
        canonical_json(record) + "\n" for record in ({"_base": fresh_base}, *models)
    ).encode()
    with open(path, "wb") as file:
        file.write(body)
    print(f"Wrote {os.path.basename(path)} ({len(body):,} bytes, {len(models)} models)")


def write_site_payload(
    name: str, payload: dict[str, Any], *, target_models: Iterable[Model] | None
) -> None:
    """Write one strict multi-model payload to ``site/src/figs/<name>.jsonl``,
    updating only target_models' records, or the full roster when None.
    """
    from matbench_discovery import SITE_FIG_DATA

    write_jsonl_payload(
        f"{SITE_FIG_DATA}/{name}.jsonl",
        payload,
        target_keys=None
        if target_models is None
        else {mod.key for mod in target_models},
    )
