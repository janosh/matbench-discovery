"""Shared helpers for generating compact gzipped site assets and manifests.

Used by the energy-parity and kappa-parity asset generators. These scripts live
in the same directory, so they import this module directly by name.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from glob import glob
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from matbench_discovery import atomic_output_path, file_digest
from matbench_discovery.enums import Model
from matbench_discovery.site_payloads import write_json_gz

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

# v3: per-model assets nest by kind (parity/modes)
PARITY_MANIFEST_SCHEMA_VERSION = 3
# one manifest entry: {"asset": <content-addressed name>, "sha256": <digest>}
AssetMeta = dict[str, str]
# per-model assets keyed by model, then by kind: every model has a "parity" asset, only
# kappa models whose run stored the harmonic sidecar also have "modes"
ModelAssets = dict[str, dict[str, AssetMeta]]


def parse_models(
    description: str | None, argv: Sequence[str] | None
) -> tuple[tuple[Model, ...], bool]:
    """Parse the models to generate assets for, by default the active ones, and whether
    this is a targeted refresh keeping the assets of all other models.
    """
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        "--models",
        nargs="+",
        type=Model.from_ref,
        help="Model enum names or canonical keys. Defaults to active models.",
    )
    models = parser.parse_args(argv).models
    return tuple(dict.fromkeys(models or Model.active())), models is not None


def read_manifest(path: str) -> dict[str, Any]:
    """Read a committed parity manifest."""
    with open(path, encoding="utf-8") as file:
        return json.load(file)


def content_addressed_name(stem: str, data: Mapping[str, object]) -> str:
    """Return an immutable asset name keyed by its uncompressed JSON content."""
    content = json.dumps(data, allow_nan=False, separators=(",", ":")).encode()
    return f"{stem}-{hashlib.sha256(content).hexdigest()[:16]}.json.gz"


def retained_parity_assets(
    manifest: dict[str, Any],
    targets: Sequence[Model],
    base: Mapping[str, object],
    asset_prefix: str,
) -> tuple[AssetMeta, ModelAssets]:
    """Retain the immutable base and peer models from a compatible manifest.

    Targeted and inactive models are dropped so the caller regenerates or prunes them.
    """
    if manifest["schema_version"] != PARITY_MANIFEST_SCHEMA_VERSION:
        raise ValueError(
            f"Expected parity manifest schema {PARITY_MANIFEST_SCHEMA_VERSION}, got "
            f"{manifest['schema_version']}; run a full refresh"
        )
    if manifest["base"]["asset"] != content_addressed_name(
        f"{asset_prefix}-base", base
    ):
        raise ValueError("Parity base content changed; run a full refresh")
    peer_keys = {model.key for model in Model.active()} - {mod.key for mod in targets}
    return manifest["base"], {
        model_key: kinds
        for model_key, kinds in manifest["model_assets"].items()
        if model_key in peer_keys
    }


def prune_unreferenced_assets(asset_dir: str, manifest: Mapping[str, Any]) -> None:
    """Delete generated assets the freshly built manifest no longer references.

    Pruning after the new manifest is committed keeps every referenced asset available
    if a refresh fails. It also collects assets a targeted refresh cannot name, such as
    a model deactivated since the last run.
    """
    keep = {
        asset["asset"]
        for kinds in manifest["model_assets"].values()
        for asset in kinds.values()
    } | {
        asset["asset"]
        for asset in (manifest["base"], *manifest.get("structure_bundles", ()))
    }
    for path in sorted(
        glob(f"{manifest['asset_prefix']}-*.json.gz", root_dir=asset_dir)
    ):
        if path not in keep:
            os.remove(f"{asset_dir}/{path}")
            print(f"Pruned unreferenced asset {path}")


def clean_float(value: float | np.floating, decimals: int) -> float | None:
    """Round to ``decimals``, mapping NaN/inf to None (json-safe)."""
    number = round(float(value), decimals)
    return number if math.isfinite(number) else None


def clean_floats(series: pd.Series, decimals: int) -> list[float | None]:
    """Vectorized ``clean_float``; maps NaN/inf/missing to None (json-safe)."""
    nums = pd.to_numeric(series, errors="coerce").round(decimals)
    return nums.astype(object).where(np.isfinite(nums), None).tolist()


def write_asset(asset_dir: str, stem: str, data: dict[str, Any]) -> AssetMeta:
    """Write content-addressed gzipped JSON and return release metadata."""
    asset_name = content_addressed_name(stem, data)
    asset_path = f"{asset_dir}/{asset_name}"
    n_bytes = write_json_gz(asset_path, data)
    print(f"Wrote {asset_path} ({n_bytes / 1024:.1f} KiB)")
    return {"asset": asset_name, "sha256": file_digest(asset_path)}


def write_manifest(path: str, manifest: Mapping[str, object]) -> None:
    """Atomically replace the manifest consumed by Python and TypeScript."""
    with (
        atomic_output_path(path) as temporary_path,
        open(temporary_path, "w", encoding="utf-8") as file,
    ):
        file.write(f"{json.dumps(manifest, indent=2, sort_keys=True)}\n")
    print(f"Wrote {path}")


def compact_extxyz(text: str) -> str:
    """Round atomic positions to 0.001 Å and drop column padding.

    Only the per-atom ``pos`` columns are rewritten; the header (Lattice, Properties,
    material_id, pbc, ...) and any other per-atom columns are preserved verbatim.
    """
    lines = text.splitlines()
    n_atoms = int(lines[0])
    header = lines[1]
    props = next((tok for tok in header.split() if tok.startswith("Properties=")), None)
    if props is None:
        raise ValueError(f"EXTXYZ header missing Properties= token: {header!r}")
    fields = props.split("=", 1)[1].split(":")
    col = pos_start = pos_n = 0
    for idx in range(0, len(fields), 3):
        name, n_cols = fields[idx], int(fields[idx + 2])
        if name == "pos":
            pos_start, pos_n = col, n_cols
        col += n_cols
    rows = [lines[0], header]
    for atom_line in lines[2 : 2 + n_atoms]:
        tokens = atom_line.split()
        for col_idx in range(pos_start, pos_start + pos_n):
            # + 0.0 maps -0.0 (from ulp-level negative zeros) to 0.0
            tokens[col_idx] = str(round(float(tokens[col_idx]), 3) + 0.0)
        rows.append(" ".join(tokens))
    return "\n".join(rows) + "\n"
