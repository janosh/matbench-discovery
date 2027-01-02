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

import gzip
import io
import json
from typing import TYPE_CHECKING, Any, Final

import ase.io
import moyopy
import numpy as np
import pandas as pd
from ase import Atoms
from asset_helpers import (
    ModelAssets,
    clean_float,
    compact_extxyz,
    parse_models,
    prune_unreferenced_assets,
    read_manifest,
    retained_parity_assets,
    write_asset,
    write_manifest,
)
from moyopy.interface import MoyoAdapter
from pymatgen.core import Structure

from matbench_discovery import ROOT, file_digest
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.metrics.phonons import (
    calc_kappa_avg,
    drop_repeated_q_points,
    mode_weights_for_freqs,
    phonon_spectrum_data,
)
from matbench_discovery.phonons import read_kappa_json
from matbench_discovery.phonons.harmonic import validate_band_path
from matbench_discovery.site_payloads import recipe_digests

if TYPE_CHECKING:
    from collections.abc import Sequence

    import numpy.typing as npt

ASSET_DIR: Final = f"{ROOT}/site/static/kappa-parity/assets"
MANIFEST_PATH: Final = f"{ROOT}/site/src/lib/parity/kappa-parity-manifest.json"
ASSET_PREFIX: Final = "kappa-parity-phonondb-v1"
# code behind the assets: CI fails if it changed since the manifest was written
RECIPE: Final = recipe_digests(
    "site/scripts/generate-kappa-parity-assets.py",
    "site/scripts/asset_helpers.py",
    "matbench_discovery/metrics/phonons.py",
    "matbench_discovery/phonons/__init__.py",
)
KAPPA_DECIMALS: Final = 4  # W/mK
# phonon DOS ships as a histogram of the mesh frequencies (THz) instead of the full
# per-q-point mesh; matterviz's Dos applies Gaussian smearing, so coarse bins suffice
DOS_BINS: Final = 128
DOS_FREQ_DECIMALS: Final = 3
DOS_DENSITY_DECIMALS: Final = 4
MODES_DECIMALS: Final = 4
Q_POINT_DECIMALS: Final = 10


def scalar_kappa(row: pd.Series) -> float | None:
    """Directionally averaged conductivity at the first temperature, computed from the
    RTA tensor for predictions that store no average. None for failed calculations.
    """
    kappa = row.get(Key.kappa_tot_avg)
    if np.ndim(kappa) == 0 and pd.isna(kappa):  # DataFrames turn absent into NaN
        kappa = calc_kappa_avg(row[Key.kappa_tot_rta])
    return clean_float(np.ravel(np.asarray(kappa, dtype=float))[0], KAPPA_DECIMALS)


def phonon_dos_by_material(
    df_kappa: pd.DataFrame, df_dft: pd.DataFrame
) -> dict[str, dict[str, list[float]]]:
    """Histogram each kappa row's mesh phonon frequencies (THz) into a small DOS,
    leaving out materials without a usable spectrum.

    Frequencies carry their q-point weights on an irreducible mesh (see
    ``phonon_spectrum_data``). Mesh points that older files repeat count once, as in the
    metrics. Densities are normalized to a peak of 1 so DFT and ML curves overlay
    sensibly.
    """
    dos_by_material = {}
    for mat_id, row in df_kappa.iterrows():
        if (spectrum := phonon_spectrum_data(row)) is None:
            continue
        ph_freqs = np.asarray(drop_repeated_q_points(row, df_dft.loc[mat_id]))
        hist, edges = np.histogram(
            ph_freqs.ravel(),
            bins=DOS_BINS,
            weights=mode_weights_for_freqs(ph_freqs, spectrum[1]),
        )
        centers = ((edges[:-1] + edges[1:]) / 2).tolist()
        densities = (hist / hist.max()).tolist()
        dos_by_material[str(mat_id)] = {
            "frequencies": [round(freq, DOS_FREQ_DECIMALS) for freq in centers],
            "densities": [round(den, DOS_DENSITY_DECIMALS) for den in densities],
        }
    return dos_by_material


def round_nested(values: npt.ArrayLike) -> list[Any]:
    """Round a numeric array to ``MODES_DECIMALS`` and convert to nested JSON lists."""
    return np.round(np.asarray(values, dtype=float), MODES_DECIMALS).tolist()


def compact_phonon_modes(record: dict[str, Any]) -> dict[str, object]:
    """Reduce one harmonic sidecar record to what the mode explorer needs.

    The sidecar stores eigenvectors as ``(n_endpoints, n_bands, n_atoms, 3, [re, im])``
    at the segment endpoints listed in ``endpoint_indices``, which the asset keys by
    q-point index.
    """
    validate_band_path(record)
    primitive, band_path = record["primitive"], record["band_path"]
    labeled_eigenvectors = {
        str(q_idx): round_nested(vectors)
        for q_idx, vectors in zip(
            band_path["endpoint_indices"],
            band_path["endpoint_eigenvectors"],
            strict=True,
        )
    }
    return {
        "primitive": {
            "lattice": round_nested(primitive["lattice"]),
            "symbols": list(primitive["symbols"]),
            "masses": round_nested(primitive["masses"]),
            "frac_coords": round_nested(primitive["frac_coords"]),
        },
        "segments": band_path["segments"],
        # 10 decimals, not MODES_DECIMALS: the explorer's supercell commensurability
        # test allows |q.s - round(q.s)| <= 1e-8 and the site uses supercells up to 4,
        # so the per-coordinate budget is 2.5e-9. The q-points already carry ~1e-15 of
        # matmul error and rounding adds 5e-11, leaving ~50x margin. These are the
        # costliest numbers in the asset (up to 18 chars each at repr precision)
        "q_points": np.round(
            np.asarray(band_path["q_points"], dtype=float), Q_POINT_DECIMALS
        ).tolist(),
        "distances": round_nested(band_path["distances"]),
        "frequencies": round_nested(band_path["frequencies"]),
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
        structures[mat_id] = compact_extxyz(buffer.getvalue())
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
    models, targeted = parse_models(__doc__, argv)
    df_dft, structures, meta = load_reference()
    material_ids = df_dft.index.tolist()

    base = {
        "material_ids": material_ids,
        "formulas": [meta[mid]["formula"] for mid in material_ids],
        "n_sites": [meta[mid]["n_sites"] for mid in material_ids],
        "spacegroups": [meta[mid]["spacegroup"] for mid in material_ids],
        "kappa_dft": [scalar_kappa(row) for _, row in df_dft.iterrows()],
        "structures": {mid: structures[mid] for mid in material_ids},
        "dft_dos": phonon_dos_by_material(df_dft, df_dft),
    }

    # a full run (no --models) regenerates everything; a partial run keeps existing
    # model assets so submitting a single model doesn't wipe the others
    model_assets: ModelAssets = {}
    if targeted:
        base_meta, model_assets = retained_parity_assets(
            read_manifest(MANIFEST_PATH), models, base, ASSET_PREFIX, RECIPE
        )
    else:
        base_meta = write_asset(ASSET_DIR, f"{ASSET_PREFIX}-base", base)

    for model in models:
        kappa_path = model.kappa_103_path
        if kappa_path is None:
            print(f"Skipping {model.label}: no kappa_103 predictions")
            continue
        df_ml = read_kappa_json(kappa_path).loc[material_ids]
        model_payload = {
            "model_key": model.key,
            "kappa_ml": [scalar_kappa(row) for _, row in df_ml.iterrows()],
            "ml_dos": phonon_dos_by_material(df_ml, df_dft),
        }
        stem = f"{ASSET_PREFIX}-model-{model.key}"
        model_assets[model.key] = {
            "parity": write_asset(ASSET_DIR, stem, {"model": model_payload})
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
        model_assets[model.key]["modes"] = write_asset(
            ASSET_DIR,
            f"{ASSET_PREFIX}-modes-{model.key}",
            {"model": {"model_key": model.key, "materials": materials}},
        ) | {"source_md5": file_digest(phonon_path, "md5")}

    manifest = {
        "recipe": RECIPE,
        "asset_prefix": ASSET_PREFIX,
        "local_asset_base_url": "/kappa-parity/assets",
        "row_count": len(material_ids),
        "base": base_meta,
        "model_assets": model_assets,
    }
    write_manifest(MANIFEST_PATH, manifest)
    # Commit the manifest before deleting assets referenced by its previous version.
    prune_unreferenced_assets(ASSET_DIR, manifest)


if __name__ == "__main__":
    main()
