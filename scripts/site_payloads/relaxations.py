"""WBM range indexes, space-group transitions and every model's votes for the site."""

import hashlib
import json
import os
import struct
from typing import Any
from zipfile import ZIP_DEFLATED, ZipFile

import moyopy
import numpy as np
import pandas as pd

from matbench_discovery import ROOT, SITE_FIG_DATA, atomic_output_path, file_digest
from matbench_discovery.cli import parse_cli_args, payload_target_models
from matbench_discovery.enums import DataFiles, Key, Model
from matbench_discovery.site_payloads import (
    canonical_sha256,
    recipe_digests,
    write_json_gz,
)
from matbench_discovery.symmetry_files import SYMPRECS, read_symmetry_file
from matbench_discovery.wbm_symmetry import load_reference

WBM_FILES = (
    DataFiles.wbm_initial_atoms,
    DataFiles.wbm_relaxed_atoms,
    DataFiles.wbm_summary,
    DataFiles.wbm_symmetry,
)
# Every model's space group for each material, too large to commit: published on the
# GitHub release like the other parity assets, which their manifests name.
ASSET_PREFIX = "symmetry-parity-wbm-v1"
ASSET_DIR = f"{ROOT}/site/static/symmetry-parity/assets"
MANIFEST_PATH = f"{ROOT}/site/src/lib/parity/symmetry-parity-manifest.json"
# code behind the assets: CI fails if it changed since the manifest was written
RECIPE = recipe_digests(
    "scripts/site_payloads/relaxations.py",
    "matbench_discovery/symmetry_files.py",
    "matbench_discovery/wbm_symmetry.py",
)


def zip_blocks(path: str) -> list[tuple[str, int, int, str]]:
    """Index each ZIP member by the first material ID in its name, with the byte range
    of its raw DEFLATE stream, which excludes the local header, and its SHA-256.
    """
    blocks = []
    with open(path, "rb") as stream, ZipFile(stream) as archive:
        for member in archive.infolist():
            if member.compress_type != ZIP_DEFLATED:
                raise ValueError(f"Expected a deflated member {member.filename}")
            stream.seek(member.header_offset + 26)
            name_len, extra_len = struct.unpack("<HH", stream.read(4))
            start = stream.seek(name_len + extra_len, os.SEEK_CUR)
            digest = hashlib.sha256(stream.read(member.compress_size)).hexdigest()
            first = member.filename.removesuffix(".extxyz").partition("--")[0]
            blocks.append((first, start, start + member.compress_size, digest))
    return blocks


def write_votes(votes: dict[str, object], **metadata: object) -> None:
    """Write the content-named votes and the manifest naming them. Votes the manifest
    already names keep their entry: another zlib build compresses the same content to
    different bytes than those published. Earlier votes stay on disk, since a failed
    ingest restores the manifest naming them.
    """
    base = {}
    if os.path.isfile(MANIFEST_PATH):
        with open(MANIFEST_PATH, encoding="utf-8") as file:
            base = json.load(file)["base"]
    name = f"{ASSET_PREFIX}-base-{canonical_sha256(votes)[:16]}.json.gz"
    if base.get("asset") != name:
        write_json_gz(path := f"{ASSET_DIR}/{name}", votes)
        base = dict(asset=name, sha256=file_digest(path))
    manifest = dict(asset_prefix=ASSET_PREFIX, base=base, model_assets={}, **metadata)
    with (
        atomic_output_path(MANIFEST_PATH) as tmp_path,
        open(tmp_path, "w", encoding="utf-8") as file,
    ):
        file.write(f"{json.dumps(manifest, indent=2)}\n")


def transitions(
    ids: pd.Index,
    initial: np.ndarray,
    dft: np.ndarray,
    predictions: np.ndarray,
    stable: np.ndarray,
) -> list[dict[str, Any]]:
    """Partition DFT changes by outcome, with a real example per nonempty bucket."""
    changed = initial != dft
    n_ops = [
        moyopy.operations_from_number(num, primitive=True).num_operations
        for num in range(1, 231)
    ]
    orders = np.array([0, *n_ops])  # indexed by space group number
    delta = orders[dft] - orders[initial]
    masks = {
        "all": changed,
        "stable": changed & stable,
        "sensitive": changed & ~stable,
        "more": delta > 0,
        "fewer": delta < 0,
        "equal": changed & (delta == 0),
    }
    pairs = pd.DataFrame(dict(start=initial[changed], end=dft[changed])).value_counts()
    # equal counts rank by space-group pair, so the top 15 never depend on sort order
    ranked = pairs.sort_index().sort_values(ascending=False, kind="stable")
    for start, end in ranked.index[:15]:
        masks[f"{start}-{end}"] = (initial == start) & (dft == end)

    subsets: list[dict[str, Any]] = []
    for key, mask in masks.items():
        if not mask.any():
            continue
        selected = ids[mask]
        recovered = predictions[mask] == dft[mask, None]
        retained = predictions[mask] == initial[mask, None]
        outcomes = []
        for hits in (recovered, retained, ~(recovered | retained)):
            counts = hits.sum(axis=0)
            examples = [
                selected[first_hit] if n_hits else None
                for n_hits, first_hit in zip(counts, hits.argmax(axis=0), strict=True)
            ]
            outcomes.append(dict(counts=counts.tolist(), examples=examples))
        subsets.append(dict(key=key, total=len(selected), outcomes=outcomes))
    return subsets


def build_explorer() -> None:
    """Compare the active roster using the same materials at both tolerances."""
    formula = pd.read_csv(
        DataFiles.wbm_summary.path,
        index_col="material_id",
        usecols=["material_id", "formula"],
    ).formula.str.replace(" ", "")
    # Some models include IDs in gaps of the WBM test set. Those rows are unscored.
    id_ranges: list[list[int]] = []
    for material_id in formula.index:
        batch, number = map(int, material_id.split("-")[1:])
        if id_ranges and id_ranges[-1][0] == batch and id_ranges[-1][2] + 1 == number:
            id_ranges[-1][2] = number
        else:
            id_ranges.append([batch, number, number])
    models = [model for model in Model.active() if model.has_geo_opt_analysis]
    groups = np.empty((len(formula), 2, len(models)), dtype=np.uint8)
    for idx, model in enumerate(models):
        if (path := model.geo_opt_analysis_path) is None:
            raise ValueError(f"Missing symmetry analysis for {model.key}")
        # same precision order as load_reference, which the site indexes by position
        for prec_idx, prec in enumerate(SYMPRECS):
            spg = read_symmetry_file(path, prec, columns=(Key.spg_num,))[Key.spg_num]
            aligned = spg.reindex(formula.index)
            if not (aligned.isna() | aligned.between(1, 230)).all():
                raise ValueError(f"Invalid space group for {model.key}")
            groups[:, prec_idx, idx] = aligned.fillna(0).to_numpy()
    refs_by_prec = [frame.loc[formula.index] for frame in load_reference().values()]
    initial = np.column_stack([frame[Key.init_spg_num] for frame in refs_by_prec])
    dft = np.column_stack([frame[Key.spg_num] for frame in refs_by_prec])
    stable = (initial[:, 0] == initial[:, 1]) & (dft[:, 0] == dft[:, 1])
    complete = groups.all(axis=(1, 2))
    changes = [
        transitions(
            formula.index[complete],
            initial[complete, idx],
            dft[complete, idx],
            groups[complete, idx],
            stable[complete],
        )
        for idx in range(2)
    ]
    # Scoring precedes archival, which adds download URLs.
    versions = {
        model.key: model.metrics["geo_opt"]["symprec=1e-5"]["analysis_file"]["md5"]
        for model in models
    }
    covered = int(complete.sum())
    # One string per WBM material: the starting and DFT groups, then every model's, at
    # both tolerances, each as the character that many places after "0". "0" itself
    # marks a model without a result.
    votes = np.hstack([initial, dft, groups[:, 0], groups[:, 1]]).astype("<u2")
    text = (votes + ord("0")).tobytes().decode("utf-16-le")
    width = votes.shape[1]
    write_votes(
        dict(
            id_ranges=id_ranges,
            formulas=formula.tolist(),
            groups=[text[idx : idx + width] for idx in range(0, len(text), width)],
        ),
        models=versions,
        covered=covered,
        recipe=RECIPE,
        sources={source.name: source.yaml[source.name]["md5"] for source in WBM_FILES},
    )
    write_json_gz(
        f"{SITE_FIG_DATA}/relaxation-transitions.json.gz",
        dict(models=versions, covered=covered, transitions=changes),
    )
    write_json_gz(
        f"{SITE_FIG_DATA}/relaxation-blocks.json.gz",
        dict(
            initial=zip_blocks(DataFiles.wbm_initial_atoms.path),
            relaxed=zip_blocks(DataFiles.wbm_relaxed_atoms.path),
        ),
    )


if __name__ == "__main__":
    models = payload_target_models(parse_cli_args())
    if models is None or any(model.metrics.get("geo_opt") for model in models):
        build_explorer()
