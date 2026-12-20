"""Small WBM range indexes and examples of space-group disagreement for the site."""

import hashlib
import math
import os
import struct
from zipfile import ZIP_DEFLATED, ZipFile

import moyopy
import numpy as np
import pandas as pd

from matbench_discovery import SITE_FIG_DATA
from matbench_discovery.cli import parse_cli_args, payload_target_models
from matbench_discovery.enums import DataFiles, Key, Model
from matbench_discovery.site_payloads import write_json_gz
from matbench_discovery.symmetry_files import SYMPRECS, read_symmetry_file
from matbench_discovery.wbm_symmetry import load_reference

WBM_FILES = (
    DataFiles.wbm_initial_atoms,
    DataFiles.wbm_relaxed_atoms,
    DataFiles.wbm_summary,
    DataFiles.wbm_symmetry,
)
# Each site route loads only what it renders. Both vote tables carry the model
# order of their columns.
PAYLOADS = {
    "relaxation-transitions": ("models", "covered", "transitions"),
    "relaxation-examples": ("id_ranges", "models", "covered", "examples"),
    "relaxation-blocks": ("wbm", "initial", "relaxed"),
}


def wbm_blocks(path: str) -> list[tuple[str, int, int, str]]:
    """Index the raw DEFLATE streams, excluding each ZIP local header."""
    blocks = []
    with ZipFile(path) as archive, open(path, "rb") as stream:
        for member in archive.infolist():
            if member.compress_type != ZIP_DEFLATED:
                raise ValueError(f"Expected deflated WBM frames in {member.filename}")
            stream.seek(member.header_offset + 26)
            name_len, extra_len = struct.unpack("<HH", stream.read(4))
            start = stream.seek(name_len + extra_len, os.SEEK_CUR)
            digest = hashlib.sha256(stream.read(member.compress_size)).hexdigest()
            first = member.filename.removesuffix(".extxyz").partition("--")[0]
            blocks.append((first, start, stream.tell(), digest))
    return blocks


def group_votes(groups: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return each material's modal group and vote count."""
    counts = np.zeros((len(groups), 231), dtype=np.uint16)
    rows = np.arange(len(groups))
    for column in groups.T:
        counts[rows, column] += 1
    return counts.argmax(axis=1), counts.max(axis=1)


def transitions(
    ids: pd.Index,
    initial: np.ndarray,
    dft: np.ndarray,
    predictions: np.ndarray,
    stable: np.ndarray,
) -> list[dict]:
    """Partition DFT changes by outcome, with a real example per nonempty bucket."""
    changed = initial != dft
    orders = np.array(
        [0]
        + [
            moyopy.operations_from_number(num, primitive=True).num_operations
            for num in range(1, 231)
        ]
    )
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
    top_pairs = sorted(
        zip(pairs.tolist(), pairs.index.tolist(), strict=True),
        key=lambda item: (-item[0], item[1]),
    )[:15]
    for _, (start, end) in top_pairs:
        masks[f"{start}-{end}"] = (initial == start) & (dft == end)

    subsets = []
    for key, mask in masks.items():
        if not mask.any():
            continue
        selected = ids[mask]
        recovered = predictions[mask] == dft[mask, None]
        retained = predictions[mask] == initial[mask, None]
        outcomes = []
        for hits in (recovered, retained, ~(recovered | retained)):
            counts = hits.sum(axis=0)
            examples = selected.take(hits.argmax(axis=0))
            outcomes.append(
                dict(
                    counts=counts.tolist(),
                    examples=np.where(counts, examples, None).tolist(),
                )
            )
        subsets.append(dict(key=key, total=len(selected), outcomes=outcomes))
    return subsets


def build_explorer() -> None:
    """Compare the active roster using the same materials at both tolerances."""
    formula = pd.read_csv(
        DataFiles.wbm_summary.path,
        index_col="material_id",
        usecols=["material_id", "formula"],
    ).formula
    # Some models include IDs in gaps of the WBM test set. Those rows are unscored.
    id_ranges: list[list[int]] = []
    for material_id in formula.index:
        batch, number = map(int, material_id.split("-")[1:])
        if id_ranges and id_ranges[-1][0] == batch and id_ranges[-1][2] + 1 == number:
            id_ranges[-1][2] = number
        else:
            id_ranges.append([batch, number, number])
    # Scoring precedes archival, which adds download URLs.
    models = [model for model in Model.active() if model.has_geo_opt_analysis]
    refs = {
        model.key: model.metrics["geo_opt"]["symprec=1e-5"]["analysis_file"]
        for model in models
    }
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
    eligible = np.flatnonzero(complete)
    consensus = complete.copy()
    examples = set()
    for precision in range(2):
        winner, votes = group_votes(groups[:, precision])
        consensus &= (winner != dft[:, precision]) & (
            votes >= math.ceil(0.9 * len(refs))
        )
        # Retain the 50 most divided votes per tolerance, with WBM order breaking ties.
        examples.update(eligible[np.argsort(votes[eligible], kind="stable")[:50]])
    examples.update(np.flatnonzero(consensus))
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
    linked_ids = {
        material_id
        for subsets in changes
        for subset in subsets
        for outcome in subset["outcomes"]
        for material_id in outcome["examples"]
        if material_id
    }
    linked = set(np.flatnonzero(formula.index.isin(linked_ids)))
    payload = dict(
        wbm={source.name: source.yaml[source.name]["md5"] for source in WBM_FILES},
        id_ranges=id_ranges,
        models={key: ref["md5"] for key, ref in refs.items()},
        covered=int(complete.sum()),
        transitions=changes,
        examples=[
            dict(
                material_id=formula.index[idx],
                formula=formula.iloc[idx],
                consensus=bool(consensus[idx]) if idx in examples else None,
                initial=initial[idx].tolist(),
                dft=dft[idx].tolist(),
                groups=groups[idx].tolist(),
            )
            for idx in sorted(examples | linked)
        ],
        initial=wbm_blocks(DataFiles.wbm_initial_atoms.path),
        relaxed=wbm_blocks(DataFiles.wbm_relaxed_atoms.path),
    )
    # written in place: only an existing payload lets write_json_gz skip a rewrite
    # that another zlib build would encode to different bytes
    for name, keys in PAYLOADS.items():
        write_json_gz(
            f"{SITE_FIG_DATA}/{name}.json.gz", {key: payload[key] for key in keys}
        )


if __name__ == "__main__":
    models = payload_target_models(parse_cli_args())
    if models is None or any(model.metrics.get("geo_opt") for model in models):
        build_explorer()
