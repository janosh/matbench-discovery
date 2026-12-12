"""Generate compact assets for interactive kappa (phonon) parity plots.

Produces a DFT-vs-ML scatter of scalar lattice thermal conductivity for the 103
phononDB-PBE materials, plus per-material structures and phonon DOS (DFT and ML)
for the click-to-inspect popups. These are compact derivatives (~57 KiB/model) of
the full kappa prediction files (12-18 MB/model), which are too large to ship to
the browser. Models whose kappa run recorded the harmonic phonon sidecar
(``phonon_file``) additionally get a lazily loaded "modes" asset holding the
high-symmetry band path per material with eigenvectors at the labeled q-points, which
the site animates with matterviz's PhononModeExplorer. Like the energy-parity assets,
the generated .json.gz are uploaded to the GitHub release and downloaded in CI (see
.github/workflows/gh-pages.yml); only the JSON manifest is committed.
"""

from __future__ import annotations

import argparse
import gzip
import io
import json
from pathlib import Path
from typing import TYPE_CHECKING, Any, Final

import ase.io
import moyopy
import numpy as np
from ase import Atoms
from asset_helpers import (
    PARITY_MANIFEST_SCHEMA_VERSION,
    clean_float,
    compact_extxyz,
    prune_unreferenced_assets,
    read_manifest,
    resolve_models,
    retained_parity_assets,
    write_json_gz,
    write_manifest,
)
from moyopy.interface import MoyoAdapter
from pymatgen.core import Structure

from matbench_discovery import ROOT, file_digest
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.metrics.phonons import (
    calc_kappa_avg,
    mode_weights_for_freqs,
    phonon_spectrum_data,
)
from matbench_discovery.phonons import read_kappa_json

if TYPE_CHECKING:
    from collections.abc import Sequence

    import numpy.typing as npt
    import pandas as pd

OUT_DIR: Final = f"{ROOT}/site/static/kappa-parity"
MANIFEST_PATH: Final = f"{ROOT}/site/src/lib/parity/kappa-parity-manifest.json"
ASSET_PREFIX: Final = "kappa-parity-phonondb-v1"
LOCAL_ASSET_BASE_URL: Final = "/kappa-parity/assets"
# round conductivities to 0.0001 W/mK and structure positions to 0.001 A
KAPPA_DECIMALS: Final = 4
STRUCTURE_DECIMALS: Final = 3
# phonon DOS ships as a histogram of the mesh frequencies (THz) instead of the full
# per-q-point mesh; matterviz's Dos applies Gaussian smearing, so coarse bins suffice
DOS_BINS: Final = 128
DOS_FREQ_DECIMALS: Final = 3
DOS_DENSITY_DECIMALS: Final = 4
MODES_DECIMALS: Final = 4
Q_POINT_DECIMALS: Final = 10

KAPPA_TOT_AVG: Final = str(Key.kappa_tot_avg)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse command-line options for generating kappa parity assets."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--models",
        nargs="+",
        default=[],
        help=(
            "Model enum names or canonical keys. "
            "Defaults to active models. Models without kappa_103 predictions are "
            "skipped."
        ),
    )
    parser.add_argument("--out-dir", default=OUT_DIR)
    parser.add_argument("--manifest", default=MANIFEST_PATH)
    parser.add_argument("--asset-prefix", default=ASSET_PREFIX)
    parser.add_argument("--local-asset-base-url", default=LOCAL_ASSET_BASE_URL)
    return parser.parse_args(argv)


def scalar_from_avg(value: npt.ArrayLike) -> float | None:
    """Return a precomputed directionally averaged conductivity at the first temp."""
    array = np.ravel(np.asarray(value, dtype=float))
    return clean_float(array[0], KAPPA_DECIMALS) if array.size else None


def scalar_from_rta(value: npt.ArrayLike) -> float | None:
    """Directionally average an RTA conductivity at the first temperature.

    calc_kappa_avg handles Voigt 6-vectors, 3x3 tensors and 3-vectors, each
    optionally prefixed by a leading temperature axis (it warns and returns NaN, here
    mapped to None, for malformed input).
    """
    kappa_avg = np.ravel(calc_kappa_avg(np.asarray(value, dtype=float)))
    return clean_float(kappa_avg[0], KAPPA_DECIMALS) if kappa_avg.size else None


def row_scalar_kappa(row: pd.Series) -> float | None:
    """Scalar conductivity from a kappa row, preferring the precomputed average."""
    avg = row.get(KAPPA_TOT_AVG)
    if avg is not None and (scalar := scalar_from_avg(avg)) is not None:
        return scalar
    rta = row.get(str(Key.kappa_tot_rta))
    return scalar_from_rta(rta) if rta is not None else None


def phonon_dos(row: pd.Series) -> dict[str, list[float]] | None:
    """Histogram a kappa row's mesh phonon frequencies (THz) into a small DOS.

    Frequencies carry their q-point weights on an irreducible mesh (see
    ``phonon_spectrum_data``). Densities are normalized to a peak of 1 so DFT and ML
    curves overlay sensibly.
    """
    if (spectrum := phonon_spectrum_data(row)) is None:
        return None
    freqs, q_weights = spectrum
    low, high = float(freqs.min()), float(freqs.max())
    if high <= low:
        return None
    hist, edges = np.histogram(
        freqs.ravel(),
        bins=DOS_BINS,
        range=(low, high),
        weights=mode_weights_for_freqs(freqs, q_weights),
    )
    centers = (edges[:-1] + edges[1:]) / 2
    peak = hist.max()
    densities = hist / peak if peak > 0 else hist
    return {
        "frequencies": [round(float(freq), DOS_FREQ_DECIMALS) for freq in centers],
        "densities": [round(float(den), DOS_DENSITY_DECIMALS) for den in densities],
    }


def round_nested(values: npt.ArrayLike) -> list:
    """Round a numeric array to ``MODES_DECIMALS`` and convert to nested JSON lists."""
    return np.round(np.asarray(values, dtype=float), MODES_DECIMALS).tolist()


def compact_phonon_modes(record: dict[str, Any]) -> dict[str, object]:
    """Reduce one harmonic sidecar record to what the mode explorer needs.

    The sidecar stores eigenvectors as ``(n_endpoints, n_bands, n_atoms, 3, [re, im])``
    at the segment endpoints listed in ``endpoint_indices``, which the asset keys by
    q-point index.
    """
    mat_id = record[str(Key.mat_id)]
    primitive, band_path = record["primitive"], record["band_path"]
    segments: list[dict[str, int | str]] = band_path["segments"]
    if not segments:
        raise ValueError(f"{mat_id}: harmonic record has no band-path segments")
    frequencies = np.asarray(band_path["frequencies"], dtype=float)
    endpoint_indices = band_path["endpoint_indices"]
    endpoint_eigenvectors = band_path["endpoint_eigenvectors"]
    n_atoms = len(primitive["symbols"])
    if frequencies.ndim != 2:
        raise ValueError(f"{mat_id}: frequencies must be 2D, got {frequencies.shape}")
    n_q, n_bands = frequencies.shape
    # the client zips these three per-q-point arrays by index and reads masses and
    # frac_coords per atom, so a length mismatch there silently truncates the band
    # path or yields undefined displacements rather than failing
    lengths = {
        "q_points": len(band_path["q_points"]),
        "distances": len(band_path["distances"]),
    }
    if set(lengths.values()) != {n_q}:
        raise ValueError(
            f"{mat_id}: band-path arrays disagree with {n_q} frequency q-points: "
            f"{lengths}"
        )
    if n_bands != 3 * n_atoms:
        raise ValueError(
            f"{mat_id}: expected {3 * n_atoms} bands for {n_atoms} atoms, got {n_bands}"
        )
    per_atom = {key: len(primitive[key]) for key in ("masses", "frac_coords")}
    if set(per_atom.values()) != {n_atoms}:
        raise ValueError(
            f"{mat_id}: primitive arrays disagree with {n_atoms} symbols: {per_atom}"
        )
    labeled = {
        int(seg[key]) for seg in segments for key in ("start_index", "end_index")
    }
    if out_of_range := sorted(q_idx for q_idx in labeled if not 0 <= q_idx < n_q):
        raise ValueError(
            f"{mat_id}: segment endpoints {out_of_range} outside 0..{n_q - 1}"
        )
    if list(endpoint_indices) != sorted(labeled):
        raise ValueError(
            f"{mat_id}: endpoint_indices {list(endpoint_indices)} differ from segment "
            f"endpoints {sorted(labeled)}"
        )
    if len(endpoint_eigenvectors) != len(endpoint_indices):
        raise ValueError(
            f"{mat_id}: {len(endpoint_eigenvectors)} endpoint eigenvector sets for "
            f"{len(endpoint_indices)} endpoints"
        )
    expected_shape = (n_bands, n_atoms, 3, 2)
    labeled_eigenvectors: dict[str, list] = {}
    # zip the int endpoints, not endpoint_indices, which may hold equal floats
    for q_idx, stored in zip(sorted(labeled), endpoint_eigenvectors, strict=True):
        q_eigenvectors = np.asarray(stored, dtype=float)
        if q_eigenvectors.shape != expected_shape:
            raise ValueError(
                f"{mat_id}: eigenvectors at q-point {q_idx} have shape "
                f"{q_eigenvectors.shape}, expected {expected_shape}"
            )
        # JSON object keys must be strings; the client indexes qpoints by number
        labeled_eigenvectors[str(q_idx)] = round_nested(q_eigenvectors)
    return {
        "primitive": {
            "lattice": round_nested(primitive["lattice"]),
            "symbols": list(primitive["symbols"]),
            "masses": round_nested(primitive["masses"]),
            "frac_coords": round_nested(primitive["frac_coords"]),
        },
        "segments": segments,
        # 10 decimals, not MODES_DECIMALS: the explorer's supercell commensurability
        # test allows |q.s - round(q.s)| <= 1e-8 and the site uses supercells up to 4,
        # so the per-coordinate budget is 2.5e-9. The q-points already carry ~1e-15 of
        # matmul error and rounding adds 5e-11, leaving ~50x margin. These are the
        # costliest numbers in the asset (up to 18 chars each at repr precision)
        "q_points": np.round(
            np.asarray(band_path["q_points"], dtype=float), Q_POINT_DECIMALS
        ).tolist(),
        "distances": round_nested(band_path["distances"]),
        "frequencies": round_nested(frequencies),
        "eigenvectors": labeled_eigenvectors,
    }


def load_phonon_modes(path: str) -> dict[str, dict[str, object]]:
    """Read a merged ``*-phonons.json.gz`` sidecar into compact per-material modes.

    Parsed as ordinary JSON so any valid array works, not just the pipeline's
    one-record-per-line layout: contributors submit this artifact themselves
    (see contributing.md). Records are popped as they are compacted, so the large
    array is released while the much smaller compacted output accumulates. The merge
    writes exactly one record per material; a repeat ID means a bad merge, so fail
    rather than let the later record silently win.

    Returned sorted by material ID: the asset writer does not sort keys, so record
    order in the sidecar would otherwise reach the content hash and give identical
    content two different asset names.
    """
    with gzip.open(path, mode="rt", encoding="utf-8") as file:
        records = json.load(file)
    if not isinstance(records, list):
        raise TypeError(f"harmonic sidecar {path} must hold a JSON array of records")
    if not records:
        raise ValueError(f"harmonic sidecar {path} has no records")
    materials: dict[str, dict[str, object]] = {}
    seen_ids: set[str] = set()
    while records:
        record = records.pop()
        if not isinstance(record, dict):
            raise TypeError(f"harmonic sidecar {path} holds a non-object record")
        mat_id = str(record[str(Key.mat_id)])
        if mat_id in seen_ids:
            raise ValueError(f"duplicate material {mat_id} in harmonic sidecar {path}")
        seen_ids.add(mat_id)
        # A failed band analysis still carries reusable FC2, DOS and thermal data.
        if "band_path" not in record and "band_path" in record["errors"]:
            continue
        materials[mat_id] = compact_phonon_modes(record)
    return dict(sorted(materials.items()))


def load_reference() -> tuple[
    pd.DataFrame, dict[str, str], dict[str, dict[str, str | int]]
]:
    """Load DFT kappa rows plus per-material compact structures and metadata.

    ``meta[mat_id]`` carries the chemical formula, atom count, and space group
    number (the client derives crystal system + color from the space group).
    """
    df_dft = read_kappa_json(DataFiles.phonondb_pbe_103_kappa_no_nac.path)

    structures: dict[str, str] = {}
    meta: dict[str, dict[str, str | int]] = {}
    for atoms in ase.io.read(DataFiles.phonondb_pbe_103_structures.path, index=":"):
        mat_id = atoms.info["material_id"]
        # keep only geometry + id; drop bulky phonon-calc metadata (fc2/q-mesh/...)
        clean = Atoms(
            symbols=atoms.get_chemical_symbols(),
            positions=atoms.positions,
            cell=atoms.cell,
            pbc=atoms.pbc,
        )
        clean.info["material_id"] = mat_id
        buffer = io.StringIO()
        ase.io.write(buffer, clean, format="extxyz")
        structures[mat_id] = compact_extxyz(buffer.getvalue(), STRUCTURE_DECIMALS)
        struct = Structure.from_ase_atoms(atoms)
        meta[mat_id] = {
            "formula": struct.formula,
            "n_sites": len(struct),
            # symprec of the geo-opt diagnostics (same space groups as 1e-2 on all 103)
            "spacegroup": moyopy.MoyoDataset(
                MoyoAdapter.from_py_obj(struct), symprec=1e-5
            ).number,
        }
    return df_dft, structures, meta


def main(argv: Sequence[str] | None = None) -> None:
    """Generate base (DFT) and per-model kappa parity assets plus manifests."""
    args = parse_args(argv)
    manifest_path = Path(args.manifest)
    asset_dir = Path(args.out_dir) / "assets"
    models = resolve_models(args.models)
    target_keys = {model.key for model in models} if args.models else set()

    df_dft, structures, meta = load_reference()
    material_ids = [str(mat_id) for mat_id in df_dft.index]

    base = {
        "material_ids": material_ids,
        "formulas": [meta[mid]["formula"] for mid in material_ids],
        "n_sites": [meta[mid]["n_sites"] for mid in material_ids],
        "spacegroups": [meta[mid]["spacegroup"] for mid in material_ids],
        "kappa_dft": [row_scalar_kappa(df_dft.loc[mid]) for mid in material_ids],
        "structures": {mid: structures[mid] for mid in material_ids},
        "dft_dos": {
            mid: dos
            for mid in material_ids
            if (dos := phonon_dos(df_dft.loc[mid])) is not None
        },
    }

    # a full run (no --models) regenerates everything; a partial run keeps existing
    # model assets so submitting a single model doesn't wipe the others
    if args.models:
        base_meta, model_assets = retained_parity_assets(
            read_manifest(manifest_path), target_keys, base, args.asset_prefix
        )
    else:
        model_assets = {}
        base_meta = write_json_gz(asset_dir / f"{args.asset_prefix}-base.json.gz", base)

    for model in models:
        kappa_path = model.kappa_103_path
        if kappa_path is None:
            print(f"Skipping {model.label}: no kappa_103 predictions")
            continue
        df_ml = read_kappa_json(kappa_path)

        kappa_ml = [
            row_scalar_kappa(df_ml.loc[mid]) if mid in df_ml.index else None
            for mid in material_ids
        ]
        if not any(value is not None for value in kappa_ml):
            print(f"Skipping {model.label}: no usable kappa predictions")
            continue
        model_payload = {
            "model_key": model.key,
            "kappa_ml": kappa_ml,
            "ml_dos": {
                mid: dos
                for mid in material_ids
                if mid in df_ml.index
                and (dos := phonon_dos(df_ml.loc[mid])) is not None
            },
        }
        asset_name = f"{args.asset_prefix}-model-{model.key}.json.gz"
        model_assets[model.key] = {
            "parity": write_json_gz(asset_dir / asset_name, {"model": model_payload})
        }

        phonon_path = model.kappa_103_phonon_path
        if phonon_path is None:
            print(f"No harmonic phonon sidecar for {model.label}; skipping modes")
            continue
        materials = load_phonon_modes(phonon_path)
        if unknown := set(materials) - set(material_ids):
            raise ValueError(
                f"{model.label} harmonic sidecar has unknown materials: "
                f"{sorted(unknown)}"
            )
        model_assets[model.key]["modes"] = write_json_gz(
            asset_dir / f"{args.asset_prefix}-modes-{model.key}.json.gz",
            {"model": {"model_key": model.key, "materials": materials}},
        ) | {"source_md5": file_digest(phonon_path, "md5")}

    manifest = {
        "schema_version": PARITY_MANIFEST_SCHEMA_VERSION,
        "asset_prefix": args.asset_prefix,
        "local_asset_base_url": args.local_asset_base_url.rstrip("/"),
        "row_count": len(material_ids),
        "base": base_meta,
        "model_assets": model_assets,
    }
    write_manifest(manifest_path, manifest)
    # Commit the manifest before deleting assets referenced by its previous version.
    for removed in prune_unreferenced_assets(asset_dir, args.asset_prefix, manifest):
        print(f"Pruned unreferenced asset {removed}")


if __name__ == "__main__":
    main()
