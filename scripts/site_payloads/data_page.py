"""Regenerate model-independent data-page figure payloads and element counts.

Rerun after changing this script or matbench_discovery/data_page_payloads.py.
Needs the MPtrj summary cache mp/2022-09-16-mp-trj-summary.json.bz2 in the data
cache dir (~/.cache/matbench-discovery or $MBD_CACHE_DIR); rebuild it from the
extXYZ source with scripts/data/build_mp_trj_summary.py.

Regenerate the external dataset-occurrences.json snapshot separately with
scripts/data/count_dataset_elements.py.
"""

import gzip
import hashlib
import json
import math
import os
from collections import Counter

import ase.io
import h5py
import pandas as pd
from ase.data import chemical_symbols
from pymatgen.core import Composition

from matbench_discovery import DEFAULT_CACHE_DIR, MP_TRJ_SUMMARY_PATH, SITE_FIG_DATA
from matbench_discovery.data_page_payloads import (
    build_arity_hist,
    build_dataset_element_counts,
    build_mp_elemental_ref_energies,
    build_mp_trj_hist,
    build_mp_vs_wbm_element_counts,
    build_spacegroup_sunbursts,
    build_wbm_e_form_hist,
    build_wbm_hull_dist_hist,
)
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.md import list_reference_systems
from matbench_discovery.metrics.md import benchmark_window
from matbench_discovery.site_payloads import write_json_gz
from matbench_discovery.trajectory import position_dataset, read_positions
from matbench_discovery.wbm import load_df_wbm

ELEMENT_COUNTS_DIR = f"{SITE_FIG_DATA}/element-counts"
# Reference clips for the MD test-set trajectory viewer: every 20 fs after the
# equilibration crop, including any tail beyond 20 ps, positions rounded to 0.001 Å. The
# extXYZ files go to the Data Files Figshare article (too large to commit; the site
# fetches them on click) and the committed manifest records their checksums and URLs.
MD_CLIP_STRIDE_FS = 20
MD_CLIPS_DIR = "md/dynamat-v1.0-clips"  # relative to the data cache dir
MD_CLIPS_MANIFEST = f"{SITE_FIG_DATA}/md-reference-clips.json"


def export_benchmark_element_counts() -> None:
    """Count each element once per structure, MD system, or unique diatomic pair."""
    counts = {
        "phonondb": Counter(
            symbol
            for atoms in ase.io.iread(DataFiles.phonondb_pbe_103_structures.path)
            for symbol in set(atoms.get_chemical_symbols())
        )
    }
    md_ref_path = DataFiles.dynamat_v1_0_md_trajectories.path
    with h5py.File(md_ref_path) as reference:
        counts["dynamat"] = Counter(
            chemical_symbols[int(number)]
            for name in list_reference_systems(md_ref_path)
            for number in set(reference[name]["atomic_numbers"][:])
        )
    with gzip.open(DataFiles.diatomics_dft_reference.path, "rt") as file:
        # Functionals and bond-length samples share a pair; count it only once.
        pairs = {pair for curves in json.load(file).values() for pair in curves}
        counts["diatomics"] = Counter(
            symbol for pair in pairs for symbol in set(pair.split("-"))
        )
    with open(
        f"{ELEMENT_COUNTS_DIR}/benchmark-element-counts.json", "w", encoding="utf-8"
    ) as file:
        json.dump(counts, file, indent=2, sort_keys=True)
        file.write("\n")


def export_benchmark_summary() -> None:
    """Export public reference coverage without model predictions or withheld labels."""
    sizes = pd.read_csv(DataFiles.wbm_summary.path, usecols=["n_sites"])
    size_counts = sizes["n_sites"].value_counts().sort_index()
    with gzip.open(DataFiles.phonondb_pbe_103_kappa_no_nac.path, "rt") as file:
        phonons = json.load(file)
    kappas = [row["kappa_tot_avg"][row["temperatures"].index(300)] for row in phonons]
    if not all(math.isfinite(value) and value > 0 for value in kappas):
        raise ValueError(
            f"Expected positive finite 300 K reference conductivities: {kappas}"
        )
    systems = []
    md_ref_path = DataFiles.dynamat_v1_0_md_trajectories.path
    with h5py.File(md_ref_path) as reference:
        for name in list_reference_systems(md_ref_path):
            system = reference[name]
            numbers = system["atomic_numbers"][:]
            n_frames = position_dataset(system).shape[0]
            formula = Composition(
                Counter(chemical_symbols[int(number)] for number in numbers)
            )
            systems.append(
                {
                    "name": name,
                    "formula": formula.reduced_formula,
                    "n_atoms": len(numbers),
                    "temperature": float(system.attrs["temperature_kelvin"]),
                    "duration_ps": (n_frames - 1) * float(system.attrs["dt_fs"]) / 1000,
                }
            )
    summary = {
        "wbm_n_sites": {"x": size_counts.index.tolist(), "y": size_counts.tolist()},
        "phonondb_kappa": kappas,
        "md_systems": systems,
    }
    with open(
        f"{SITE_FIG_DATA}/benchmark-reference-summary.json", "w", encoding="utf-8"
    ) as file:
        json.dump(summary, file, indent=2, allow_nan=False)
        file.write("\n")


def export_md_reference_clips() -> None:
    """Write each post-equilibration DynaMat reference as a subsampled extXYZ clip
    and record it in the manifest, keeping a clip's Figshare URL while its md5 holds.
    """
    md_ref_path = DataFiles.dynamat_v1_0_md_trajectories.path
    old_manifest: dict[str, dict[str, object]] = {}
    if os.path.isfile(MD_CLIPS_MANIFEST):
        with open(MD_CLIPS_MANIFEST, encoding="utf-8") as file:
            old_manifest = json.load(file)
    manifest: dict[str, dict[str, object]] = {}
    with h5py.File(md_ref_path) as reference:
        for name in list_reference_systems(md_ref_path):
            system = reference[name]
            dt_fs = float(system.attrs["dt_fs"])
            n_frames = position_dataset(system).shape[0]
            stride = round(MD_CLIP_STRIDE_FS / dt_fs)
            window, crop, span = benchmark_window(n_frames, dt_fs)
            start = window.start
            positions = read_positions(system, frames=slice(start, None, stride))
            cells = system["cell"]
            cell = cells[start] if cells.ndim == 3 else cells[()]
            symbols = [chemical_symbols[int(num)] for num in system["atomic_numbers"]]
            lattice = " ".join(f"{round(val, 4) + 0.0:.4f}" for val in cell.ravel())
            lines: list[str] = []
            for frame_idx, frame in enumerate(positions):
                time_fs = (start + frame_idx * stride) * dt_fs
                lines += [
                    str(len(symbols)),
                    (
                        f'Lattice="{lattice}" Properties=species:S:1:pos:R:3 '
                        f'time_fs={time_fs:g} pbc="T T T"'
                    ),
                ]
                lines += [
                    f"{sym} {x:.3f} {y:.3f} {z:.3f}"
                    for sym, (x, y, z) in zip(symbols, frame, strict=True)
                ]
            content = gzip.compress(
                ("\n".join(lines) + "\n").encode(), compresslevel=9, mtime=0
            )
            rel_path = f"{MD_CLIPS_DIR}/{name}.extxyz.gz"
            os.makedirs(f"{DEFAULT_CACHE_DIR}/{MD_CLIPS_DIR}", exist_ok=True)
            with open(f"{DEFAULT_CACHE_DIR}/{rel_path}", mode="wb") as file:
                file.write(content)
            entry: dict[str, object] = {
                "path": rel_path,
                "md5": hashlib.md5(content).hexdigest(),  # noqa: S324 (Figshare's)
                "size": len(content),
                "n_frames": len(positions),
                "frame_interval_fs": stride * dt_fs,
                "start_fs": crop,
                "scoring_end_fs": crop + span,
            }
            old = old_manifest.get(name, {})
            if old.get("md5") == entry["md5"] and "url" in old:
                entry["url"] = old["url"]
            manifest[name] = entry
    with open(MD_CLIPS_MANIFEST, mode="w", encoding="utf-8") as file:
        json.dump(manifest, file, indent=2)
        file.write("\n")


def main() -> None:
    """Write all model-independent figure payloads and element counts."""
    if not os.path.isfile(MP_TRJ_SUMMARY_PATH):
        raise FileNotFoundError(
            f"MPtrj summary cache not found at {MP_TRJ_SUMMARY_PATH}. Regenerate it "
            "from the extXYZ source with uv run --with-editable . "
            "scripts/data/build_mp_trj_summary.py, then rerun this."
        )

    from matbench_discovery.formation_energy import mp_elemental_ref_entries

    df_mp_trj = pd.read_json(MP_TRJ_SUMMARY_PATH)
    df_wbm = load_df_wbm()

    df_mp = pd.read_csv(DataFiles.mp_energies.path, na_filter=False).set_index(
        Key.mat_id
    )
    wbm_spacegroups = (
        df_wbm[Key.init_protostructure_spglib].str.split("_").str[2].astype(int)
    )
    mp_spacegroups = df_mp[Key.protostructure_spglib].str.split("_").str[2].astype(int)
    payloads = {
        "hist-wbm-e-form-per-atom": build_wbm_e_form_hist(df_wbm[Key.e_form_wbm]),
        "hist-wbm-hull-dist": build_wbm_hull_dist_hist(df_wbm[Key.each_true]),
        "mp-elemental-ref-energies": build_mp_elemental_ref_energies(
            mp_elemental_ref_entries
        ),
        "spacegroup-sunbursts": build_spacegroup_sunbursts(
            mp_spacegroups, wbm_spacegroups
        ),
        "mp-vs-mp-trj-vs-wbm-arity-hist": build_arity_hist(
            df_mp[Key.formula], df_mp_trj[Key.formula], df_wbm[Key.formula]
        ),
        "mp-trj-hists": build_mp_trj_hist(df_mp_trj),
    }
    for name, payload in payloads.items():
        write_json_gz(f"{SITE_FIG_DATA}/{name}.json.gz", payload)

    dataset_counts = build_dataset_element_counts(df_mp, df_wbm, df_mp_trj)
    for name, counts in dataset_counts.items():
        counts.to_json(f"{ELEMENT_COUNTS_DIR}/{name}.json")

    export_benchmark_element_counts()
    export_benchmark_summary()
    export_md_reference_clips()

    write_json_gz(
        f"{SITE_FIG_DATA}/element-counts-mp-vs-wbm.json.gz",
        build_mp_vs_wbm_element_counts(
            dataset_counts["mp-element-counts-by-occurrence"],
            df_wbm.query(Key.uniq_proto)[Key.formula],
            n_mp_structures=len(df_mp),
        ),
    )


if __name__ == "__main__":
    main()
