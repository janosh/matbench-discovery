"""Generate compact assets for interactive model-page energy parity plots."""

from __future__ import annotations

import hashlib
from contextlib import closing
from typing import TYPE_CHECKING, Final

from asset_helpers import (
    PARITY_MANIFEST_SCHEMA_VERSION,
    AssetMeta,
    ModelAssets,
    clean_floats,
    compact_extxyz,
    parse_models,
    prune_unreferenced_assets,
    read_manifest,
    retained_parity_assets,
    write_asset,
    write_manifest,
)

from matbench_discovery import ROOT
from matbench_discovery.datasets import iter_wbm_extxyz
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.wbm import load_wbm_preds

if TYPE_CHECKING:
    from collections.abc import Sequence

ASSET_DIR: Final = f"{ROOT}/site/static/energy-parity/assets"
MANIFEST_PATH: Final = f"{ROOT}/site/src/lib/parity/energy-parity-manifest.json"
ASSET_PREFIX: Final = "energy-parity-wbm-v1"
STRUCTURE_SHARD_SIZE: Final = 512
STRUCTURE_BUNDLE_SIZE: Final = 50
# round energies to shrink JSON payloads and speed up client-side parsing.
# 6 decimals = 1 ueV/atom, far finer than anything the parity plots display.
ENERGY_DECIMALS: Final = 6


def write_structure_shards(material_ids: list[str]) -> list[AssetMeta]:
    """Write compressed structure bundles grouped by shard ranges."""
    structure_bundles: list[AssetMeta] = []
    with closing(iter_wbm_extxyz(DataFiles.wbm_initial_atoms.path)) as frames:
        # WBM summary and ZIP normally have the same order. Buffer only frames
        # encountered ahead of their requested row.
        pending: dict[str, bytes] = {}

        def frame_for(material_id: str) -> bytes:
            if material_id not in pending:
                for frame_id, frame in frames:
                    if frame_id == material_id:
                        return frame
                    pending[frame_id] = frame
            return pending.pop(material_id)

        shard_starts = range(0, len(material_ids), STRUCTURE_SHARD_SIZE)
        for bundle_idx, first_shard in enumerate(
            range(0, len(shard_starts), STRUCTURE_BUNDLE_SIZE)
        ):
            shards = {
                str(start // STRUCTURE_SHARD_SIZE): {
                    material_id: compact_extxyz(frame_for(material_id).decode())
                    for material_id in material_ids[
                        start : start + STRUCTURE_SHARD_SIZE
                    ]
                }
                for start in shard_starts[
                    first_shard : first_shard + STRUCTURE_BUNDLE_SIZE
                ]
            }
            stem = f"{ASSET_PREFIX}-structures-{bundle_idx:03d}"
            structure_bundles.append(write_asset(ASSET_DIR, stem, {"shards": shards}))
    return structure_bundles


def main(argv: Sequence[str] | None = None) -> None:
    """Generate base data, model prediction assets, structures, and manifests."""
    models, targeted = parse_models(__doc__, argv)
    df_preds = load_wbm_preds(models=models)
    material_ids = df_preds[Key.mat_id].tolist()
    previous_manifest = read_manifest(MANIFEST_PATH)
    structure_identity = {
        "schema_version": PARITY_MANIFEST_SCHEMA_VERSION,
        "asset_prefix": ASSET_PREFIX,
        "row_count": len(material_ids),
        # hash material IDs in row order to detect stale asset manifests
        "material_ids_sha256": hashlib.sha256(
            "\n".join(material_ids).encode()
        ).hexdigest(),
        "structure_shard_size": STRUCTURE_SHARD_SIZE,
        "structure_bundle_size": STRUCTURE_BUNDLE_SIZE,
    }
    if structure_identity.items() <= previous_manifest.items():
        structure_bundles = previous_manifest["structure_bundles"]
    elif targeted:
        raise ValueError("Parity structures changed; run a full refresh")
    else:
        structure_bundles = write_structure_shards(material_ids)
    base = {
        "material_ids": material_ids,
        "formulas": df_preds[Key.formula].tolist(),
        "n_sites": df_preds[Key.n_sites].astype(int).tolist(),
        "e_form_true": clean_floats(df_preds[Key.e_form_dft], ENERGY_DECIMALS),
        "each_true": clean_floats(df_preds[Key.each_true], ENERGY_DECIMALS),
        "structure_shard_size": STRUCTURE_SHARD_SIZE,
    }
    model_assets: ModelAssets = {}
    if targeted:
        base_meta, model_assets = retained_parity_assets(
            previous_manifest, models, base, ASSET_PREFIX
        )
    else:
        base_meta = write_asset(ASSET_DIR, f"{ASSET_PREFIX}-base", base)

    for model in models:
        model_payload = {
            "model_key": model.key,
            "e_form_pred": clean_floats(df_preds[model.key], ENERGY_DECIMALS),
        }
        stem = f"{ASSET_PREFIX}-model-{model.key}"
        # energy models have no harmonic sidecar, so only the "parity" kind
        model_assets[model.key] = {
            "parity": write_asset(ASSET_DIR, stem, {"model": model_payload})
        }

    manifest = {
        **structure_identity,
        "local_asset_base_url": "/energy-parity/assets",
        "base": base_meta,
        "model_assets": model_assets,
        "structure_bundles": structure_bundles,
    }
    write_manifest(MANIFEST_PATH, manifest)
    # Commit the manifest before deleting assets referenced by its previous version.
    prune_unreferenced_assets(ASSET_DIR, manifest)


if __name__ == "__main__":
    main()
