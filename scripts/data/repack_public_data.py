"""Repack the registered public files locally and pin a reviewable manifest.

    uv run scripts/data/repack_public_data.py tmp/format-upgrade
    uv run scripts/data/repack_public_data.py tmp/format-upgrade --verify

No download, credential, upload or registry write. Building requires a new
directory. Verification rechecks the source registry and every output digest.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
from argparse import ArgumentParser
from typing import Any, Final

import h5py
import pyarrow as pa
import pyarrow.parquet as pq

from matbench_discovery import DEFAULT_CACHE_DIR, atomic_write_json, file_digest
from matbench_discovery.datasets import iter_wbm_extxyz, repack_wbm_atoms
from matbench_discovery.enums import DataFiles, Model
from matbench_discovery.md import repack_reference_h5
from matbench_discovery.model_yaml import (
    paired_symmetry_name,
    symprec_key,
    validate_artifact_path,
)
from matbench_discovery.relaxed_structures import (
    GEO_OPT_SCHEMA,
    compact_geo_opt_file,
    geo_index_path,
    read_geo_opt_index,
)
from matbench_discovery.symmetry_files import SYMPRECS, repack_symmetry_files
from matbench_discovery.trajectory import position_dataset

FORMAT_REFERENCES: Final = (
    DataFiles.wbm_initial_atoms,
    DataFiles.wbm_relaxed_atoms,
    DataFiles.dynamat_v1_0_md_trajectories,
)


def _describe(root: str, name: str) -> dict[str, Any]:
    path = f"{root}/{name}"
    return dict(
        name=name,
        size=os.path.getsize(path),
        md5=file_digest(path, "md5"),
        sha256=file_digest(path),
    )


def _source(ref: dict[str, Any]) -> dict[str, Any]:
    info = _describe(DEFAULT_CACHE_DIR, ref["name"])
    if info["md5"] != ref["md5"] or info["size"] != ref.get("size", info["size"]):
        raise ValueError(f"{ref['name']}: local file differs from the registry")
    return info | {"url": ref["url"]}


def _ids_digest(ids: list[str]) -> str:
    return hashlib.sha256(json.dumps(ids, separators=(",", ":")).encode()).hexdigest()


def geometry_record(folder: str, ref: dict[str, Any], *, build: bool) -> dict[str, Any]:
    """Convert or inventory a geometry and bind its companions to the source."""
    source = _source(ref)
    name = ref["name"]
    dest = f"{folder}/{name}"
    if build:
        compact_geo_opt_file(
            f"{DEFAULT_CACHE_DIR}/{name}",
            dest,
            historical=True,
            source_url=source["url"],
        )
    index = read_geo_opt_index(dest)
    outputs = {
        "pred_file": _describe(folder, name),
        "index_file": _describe(folder, geo_index_path(name)),
    }
    if (
        source["sha256"] != index["source_sha256"]
        or source["url"] != index["source_url"]
        or outputs["pred_file"]["sha256"] != index["sha256"]
    ):
        raise ValueError(f"{name}: index checksum mismatch")
    return {
        "source": source,
        "outputs": outputs,
        **{key: index[key] for key in ("rows", "ids_sha256", "jsonl_sha256")},
    }


def symmetry_record(
    folder: str, model_dir: str, section: dict[str, Any], *, build: bool
) -> dict[str, Any]:
    """Check both registered inputs and record the paired output identity."""
    refs = {prec: section[symprec_key(prec)]["analysis_file"] for prec in SYMPRECS}
    names = {prec: ref["name"] for prec, ref in refs.items()}
    for name in names.values():
        validate_artifact_path(name, model_dir)
    sources = {symprec_key(prec): _source(ref) for prec, ref in refs.items()}
    paired = paired_symmetry_name(names)
    dest = f"{folder}/{paired}"
    if build:
        paths = {prec: f"{DEFAULT_CACHE_DIR}/{name}" for prec, name in names.items()}
        repack_symmetry_files(paths, dest)
    ids = pq.read_table(dest, columns=["material_id"])["material_id"].to_pylist()
    return dict(
        sources=sources,
        output=_describe(folder, paired),
        rows=len(ids),
        ids_sha256=_ids_digest(ids),
    )


def reference_record(
    folder: str, data_file: DataFiles, *, build: bool
) -> dict[str, Any]:
    """Bind the public reference conversion to its checked source and decoded shape."""
    name = data_file.rel_path
    source = _source({**data_file.yaml[data_file.name], "name": name})
    original, dest = f"{DEFAULT_CACHE_DIR}/{name}", f"{folder}/{name}"
    if data_file == DataFiles.dynamat_v1_0_md_trajectories:
        if build:
            repack_reference_h5(original, dest)
        with h5py.File(dest) as file:
            details = {
                "frames": {
                    system: len(position_dataset(group))
                    for system, group in file.items()
                }
            }
    else:
        if build:
            repack_wbm_atoms(original, dest)
        ids = [mat_id for mat_id, _ in iter_wbm_extxyz(dest)]
        details = dict(rows=len(ids), ids_sha256=_ids_digest(ids))
    return dict(source=source, output=_describe(folder, name), **details)


def inventory(folder: str, *, build: bool) -> dict[str, Any]:
    """Collect file identities and counts for exactly the public inputs in scope."""
    references = {
        data_file.name: reference_record(folder, data_file, build=build)
        for data_file in FORMAT_REFERENCES
    }
    geometry, symmetry = {}, {}
    for model in Model:
        section = model.metrics.get("geo_opt") or {}
        if not (ref := section.get("pred_file")):
            continue
        model_dir = model.artifact_dir
        validate_artifact_path(ref["name"], model_dir)
        if "index_file" in section:
            raise ValueError(f"{model_dir}: already indexed")
        geometry[model_dir] = geometry_record(folder, ref, build=build)
        symmetry[model_dir] = symmetry_record(folder, model_dir, section, build=build)
        if geometry[model_dir]["ids_sha256"] != symmetry[model_dir]["ids_sha256"]:
            raise ValueError(f"{model_dir}: symmetry IDs differ from geometry")
        print(f"Checked {model_dir}", flush=True)
    return dict(geometry=geometry, symmetry=symmetry, references=references)


def write_manifest(folder: str, files: dict[str, Any]) -> None:
    """Bind the physical encoding to the hashes of both sides of each conversion."""
    formats = {
        "geometry": (
            f"gzip JSON Lines v{GEO_OPT_SCHEMA}, fractional abc and angstrom matrix, "
            "energy in eV per cell. Derive xyz and cell parameters from abc and matrix."
        ),
        "symmetry": "Parquet Zstd, shared fields and @symprec columns at 1e-2 and 1e-5",
        "aimd": "HDF5 schema 2, float64(positions_scaled) / divisor in angstrom",
        "wbm": "ZIP, groups of 512 original extXYZ frames in source order",
    }
    atomic_write_json(
        f"{folder}/manifest.json",
        dict(
            **files,
            formats=formats,
            python=platform.python_version(),
            pyarrow=pa.__version__,
            h5py=h5py.__version__,
        ),
        indent=2,
    )


def main() -> None:
    """Build new artifacts, or check an existing review directory read-only."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    folder = os.path.abspath(args.folder)
    if args.verify:
        with open(f"{folder}/manifest.json", encoding="utf-8") as file:
            manifest = json.load(file)
        for group, files in inventory(folder, build=False).items():
            if manifest[group] != files:
                raise ValueError(f"Migration manifest mismatch in {group}")
        print("All source and output digests match")
    else:
        os.makedirs(folder)
        write_manifest(folder, inventory(folder, build=True))


if __name__ == "__main__":
    main()
