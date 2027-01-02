"""Tests for model-independent data-page payload builders."""

import gzip
import json
from collections.abc import Iterable
from pathlib import Path

import ase.io
import h5py
import matterviz as mv
import numpy as np
import pandas as pd
import pytest
from matterviz.typing import ElemCountMode
from pymatgen.core import Composition

from matbench_discovery import SITE_FIG_DATA
from matbench_discovery.data_page_payloads import (
    SERIES_COLORS,
    build_arity_hist,
    build_dataset_element_counts,
    build_mp_elemental_ref_energies,
    build_mp_trj_hist,
    build_mp_vs_wbm_element_counts,
    build_spacegroup_sunburst,
    build_wbm_e_form_hist,
    build_wbm_hull_dist_hist,
)
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.formation_energy import mp_elemental_ref_entries
from matbench_discovery.trajectory import Trajectory
from matbench_discovery.wbm import load_df_wbm


def test_export_benchmark_element_counts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Occurrence counts ignore atom multiplicity, frames, and duplicate functionals;
    MD reference clips start after the equilibration crop at the requested stride.
    """
    from scripts.site_payloads import data_page as exporter

    monkeypatch.setattr(
        DataFiles, "path", property(lambda file: str(tmp_path / file.name))
    )
    monkeypatch.setattr(exporter, "ELEMENT_COUNTS_DIR", str(tmp_path))
    monkeypatch.setattr(exporter, "SITE_FIG_DATA", str(tmp_path))
    ase.io.write(
        DataFiles.phonondb_pbe_103_structures.path,
        [ase.Atoms("H2O"), ase.Atoms("H2")],
        format="extxyz",
    )
    with h5py.File(DataFiles.dynamat_v1_0_md_trajectories.path, "w") as file:
        for name, numbers in {"water": [1, 1, 8], "hydrogen": [1, 1]}.items():
            group = file.create_group(name)
            positions = np.arange(30 * len(numbers)).reshape(10, -1, 3) / 7
            trajectory = Trajectory(
                atomic_numbers=np.array(numbers),
                positions=positions.round(5),
                cell=np.broadcast_to(5 * np.eye(3), (10, 3, 3)),
                pbc=np.ones(3, dtype=bool),
            )
            trajectory.to_h5_group(group, pack_positions=name == "water")
            group.attrs["temperature_kelvin"] = 300
            group.attrs["dt_fs"] = 2
    with gzip.open(DataFiles.diatomics_dft_reference.path, "wt") as file:
        json.dump({"PBE": {"H-H": {}}, "r2SCAN": {"H-H": {}, "He-He": {}}}, file)

    exporter.export_benchmark_element_counts()
    assert json.loads((tmp_path / "benchmark-element-counts.json").read_text()) == {
        "phonondb": {"H": 2, "O": 1},
        "dynamat": {"H": 2, "O": 1},
        "diatomics": {"H": 1, "He": 1},
    }
    pd.DataFrame({"n_sites": [2, 2, 3]}).to_csv(DataFiles.wbm_summary.path, index=False)
    with gzip.open(DataFiles.phonondb_pbe_103_kappa_no_nac.path, "wt") as file:
        json.dump(
            [
                {"temperatures": [600, 300], "kappa_tot_avg": [100, 2]},
                {"temperatures": [300], "kappa_tot_avg": [8]},
            ],
            file,
        )
    exporter.export_benchmark_summary()
    summary = json.loads((tmp_path / "benchmark-reference-summary.json").read_text())
    assert summary["wbm_n_sites"] == {"x": [2, 3], "y": [2, 1]}
    assert summary["phonondb_kappa"] == [2, 8]
    assert summary["md_systems"] == [
        {
            "name": "hydrogen",
            "formula": "H2",
            "n_atoms": 2,
            "temperature": 300,
            "duration_ps": 0.018,
        },
        {
            "name": "water",
            "formula": "H2O",
            "n_atoms": 3,
            "temperature": 300,
            "duration_ps": 0.018,
        },
    ]
    # 10 frames at 2 fs: crop = a quarter of the run (frame 2), then every 4 fs; an
    # unchanged clip keeps its uploaded URL, a changed one drops it
    monkeypatch.setattr(exporter, "MD_CLIP_STRIDE_FS", 4)
    monkeypatch.setattr(exporter, "DEFAULT_CACHE_DIR", str(tmp_path))
    manifest_path = tmp_path / "md-reference-clips.json"
    monkeypatch.setattr(exporter, "MD_CLIPS_MANIFEST", str(manifest_path))
    exporter.export_md_reference_clips()
    manifest = json.loads(manifest_path.read_text())
    water = manifest["water"]
    frames = list(ase.io.iread(tmp_path / water["path"], format="extxyz"))
    positions = (np.arange(10 * 3 * 3).reshape(10, 3, 3) / 7).round(5)
    assert water["n_frames"] == len(frames) == 4
    assert water["frame_interval_fs"] == 4
    assert (water["start_fs"], water["scoring_end_fs"]) == (4, 18)
    assert [frame.info["time_fs"] for frame in frames] == [4, 8, 12, 16]
    assert frames[0].get_chemical_symbols() == ["H", "H", "O"]
    np.testing.assert_allclose(frames[0].cell[:], 5 * np.eye(3), rtol=0, atol=0)
    np.testing.assert_allclose(  # positions written to 1 mA
        [frame.positions for frame in frames], positions[2::2], rtol=0, atol=5e-4
    )
    manifest["water"]["url"] = manifest["hydrogen"]["url"] = "https://figshare/1"
    manifest["hydrogen"]["md5"] = "stale"
    manifest_path.write_text(json.dumps(manifest))
    exporter.export_md_reference_clips()
    manifest = json.loads(manifest_path.read_text())
    assert manifest["water"]["url"] == "https://figshare/1"
    assert "url" not in manifest["hydrogen"]


def test_build_wbm_hull_dist_hist() -> None:
    """Hull distances count as stable or unstable by their bin's center."""
    payload = build_wbm_hull_dist_hist(pd.Series([-1.0, -0.2, 0.1, 0.8]))
    assert (payload["mean"], payload["std"]) == (-0.075, 0.745542)
    assert payload["bar_width"] == 0.019881  # 150 bins over mean +/- 2 std
    for key, hull_dists in {"stable": [-1.0, -0.2], "unstable": [0.1, 0.8]}.items():
        x_vals, counts = payload[key]["x"], payload[key]["y"]
        filled = [x_val for x_val, count in zip(x_vals, counts, strict=True) if count]
        assert filled == pytest.approx(hull_dists, abs=payload["bar_width"] / 2)
        assert sum(counts) == 2
        assert all((x_val < 0) == (key == "stable") for x_val in x_vals)
    assert len(payload["stable"]["x"]) + len(payload["unstable"]["x"]) == 150


def test_build_wbm_e_form_hist() -> None:
    """Formation-energy payload uses fixed bins and excludes out-of-range values."""
    payload = build_wbm_e_form_hist(pd.Series([-6.0, -1.0, 0.0, 1.0, 6.0]))
    assert len(payload["x"]) == len(payload["y"]) == 300
    assert (payload["x"][0], payload["x"][-1]) == (-5.48167, 5.48167)  # bin centers
    assert sum(payload["y"]) == 3
    assert payload["bar_width"] == 0.036667


def test_build_spacegroup_sunburst() -> None:
    """Sunbursts are flat child and crystal-system arrays."""
    labels = [f"A_cF4_{spg_num}_a:Fe" for spg_num in (1, 1, 2, 225)]
    assert build_spacegroup_sunburst(pd.Series(labels)) == {
        "labels": ["cubic", "225", "triclinic", "1", "2"],
        "parents": ["", "cubic", "", "triclinic", "triclinic"],
        "values": [1, 1, 3, 2, 1],
        "ids": ["cubic", "cubic/225", "triclinic", "triclinic/1", "triclinic/2"],
    }


def test_build_arity_hist() -> None:
    """Arity shares are normalized per dataset. An arity a dataset lacks is a zero
    share, never null.
    """
    formulas = (["H2", "H2O"], ["LiFeO2", "NaCl"], ["SiO2", "Al2O3"])
    shares = ([0.5, 0.5, 0], [0, 0.5, 0.5], [0, 1, 0])
    assert build_arity_hist(*map(pd.Series, formulas)) == {
        "datasets": [
            {"label": label, "color": color, "x": [1, 2, 3], "y": y_vals}
            for label, color, y_vals in zip(
                ("MP", "MPtrj", "WBM"), SERIES_COLORS, shares, strict=True
            )
        ]
    }


def test_build_mp_trj_hist() -> None:
    """MPtrj payload combines scalar, nested, and structure-size histograms."""
    df_mp_trj = pd.DataFrame(
        {
            Key.e_form_dft: [-1.0, -0.5],
            Key.forces: [
                [[1.0, -2.0, 0.0], [0.5, 0.0, 0.0]],
                [[3.0, 0.0, -1.0]],
            ],
            Key.stress_trace: [-0.1, 0.2],
            Key.magmoms: [[0.0, 1.0], [0.5]],
            Key.atom_nums: [[1, 8], [6, 1, 1]],
        }
    )
    payload = build_mp_trj_hist(df_mp_trj)
    n_values = {key: sum(hist["y"]) for key, hist in payload.items()}
    assert n_values == {  # forces and magmoms count components and sites
        "e-form": 2,
        "forces": 9,
        "stresses": 2,
        "magmoms": 3,
        "n-sites": 2,
    }
    assert payload["forces"]["x"][0] > 0  # absolute values
    assert payload["n-sites"] == {
        "x": [1, 2, 3],
        "y": [0, 1, 1],
        "bar_width": 1,
        "cumulative": [0, 0.5, 1],
    }


@pytest.mark.parametrize(
    "wbm_formulas",
    [
        ["LiF", "NaCl", "MgO", "AlN", "SiC"],
        ["Li2O", "Li2O", "Ca3(PO4)2", "H2", "NaN"],
        ["Fe0"],
        [],
    ],
)
def test_build_dataset_element_counts(wbm_formulas: list[str]) -> None:
    """Per-dataset, per-batch and per-arity counts match matterviz.count_elements."""
    df_mp = pd.DataFrame({Key.formula: ["Li2O", "NaCl", "NaN"]})
    df_wbm = pd.DataFrame(
        {Key.formula: wbm_formulas},
        index=[f"wbm-{step}-1" for step in range(1, len(wbm_formulas) + 1)],
    )
    df_mp_trj = pd.DataFrame({Key.formula: ["Fe0.1Ni0.9O", "Fe0.1Ni0.9O", "LiF"]})
    counts = build_dataset_element_counts(df_mp, df_wbm, df_mp_trj)

    def count_elements(formulas: Iterable[str], count_mode: ElemCountMode) -> pd.Series:
        """Reference counts, without Fe0: matterviz rejects formulas of no elements."""
        formulas = [formula for formula in formulas if formula != "Fe0"]
        return mv.count_elements(formulas, count_mode).reindex(mv.formula.ELEMENTS)

    for dataset, formulas in (
        ("mp", df_mp[Key.formula]),
        ("wbm", df_wbm[Key.formula]),
        ("mp-trj", df_mp_trj[Key.formula]),
    ):
        for count_mode in ("occurrence", "composition"):
            expected = count_elements(formulas, count_mode)
            if dataset != "mp-trj":
                expected = expected.astype("Int64")
            pd.testing.assert_series_equal(
                counts[f"{dataset}-element-counts-by-{count_mode}"],
                expected,
                check_exact=True,
                check_names=False,
            )
    for batch, formula in enumerate(wbm_formulas, start=1):
        pd.testing.assert_series_equal(
            counts[f"wbm-element-counts-batch={batch}"],
            count_elements([formula], "composition"),
            check_exact=True,
            check_names=False,
        )
    for arity, formulas in df_wbm[Key.formula].groupby(
        df_wbm[Key.formula].map(Composition).map(len)
    ):
        pd.testing.assert_series_equal(
            counts[f"wbm-element-counts-arity={arity}"],
            count_elements(formulas, "composition"),
            check_exact=True,
            check_names=False,
        )


def test_build_dataset_element_counts_rejects_unknown_elements() -> None:
    """Placeholder symbols like Xa raise instead of being dropped from the counts."""
    frames = [
        pd.DataFrame({Key.formula: [formula]}, index=["wbm-1-1"])
        for formula in ("LiF", "Xa2O", "LiF")
    ]
    with pytest.raises(ValueError, match=r"wbm formulas contain unknown=\{'Xa0\+'\}"):
        build_dataset_element_counts(*frames)


def test_mp_vs_wbm_element_counts_normalize_by_own_size() -> None:
    """Normalized counts divide by each dataset's own size and skip absent elements."""
    # 20 MP structures: Li in 15, O in 12, Kr in 11; Kr never appears in WBM
    mp_counts = pd.Series({"Li": 15, "O": 12, "Kr": 11}, dtype="Int64")
    wbm_formulas = pd.Series(["LiO"] * 30 + ["Li"] * 10)  # 40 WBM structures
    wbm_x, mp_x = ["O", "Li"], ["Kr", "O", "Li"]
    payload = build_mp_vs_wbm_element_counts(
        mp_counts, wbm_formulas, n_mp_structures=20
    )
    assert payload == {
        "raw": [
            {"label": "WBM", "x": wbm_x, "y": [30.0, 40.0]},
            {"label": "MP", "x": mp_x, "y": [11.0, 12.0, 15.0]},
        ],
        "normalized": [
            {"label": "WBM", "x": wbm_x, "y": [75.0, 100.0]},
            {"label": "MP", "x": mp_x, "y": [55.0, 60.0, 75.0]},
        ],
    }


def test_available_static_builders_match_committed_payloads() -> None:
    """Builders reproducibly match committed payloads without the MPtrj cache."""
    df_wbm = load_df_wbm()
    df_mp = pd.read_csv(DataFiles.mp_energies.path, na_filter=False).set_index(
        Key.mat_id
    )
    mp_occurrence_counts = pd.read_json(
        f"{SITE_FIG_DATA}/element-counts/mp-element-counts-by-occurrence.json",
        typ="series",
    )
    expected_payloads = {
        "hist-wbm-e-form-per-atom": build_wbm_e_form_hist(df_wbm[Key.e_form_wbm]),
        "hist-wbm-hull-dist": build_wbm_hull_dist_hist(df_wbm[Key.each_true]),
        "mp-elemental-ref-energies": build_mp_elemental_ref_energies(
            mp_elemental_ref_entries
        ),
        "spacegroup-sunbursts": {
            "mp": build_spacegroup_sunburst(df_mp[Key.protostructure_spglib]),
            "wbm": build_spacegroup_sunburst(df_wbm[Key.init_protostructure_spglib]),
        },
        "element-counts-mp-vs-wbm": build_mp_vs_wbm_element_counts(
            mp_occurrence_counts,
            df_wbm.query(Key.uniq_proto)[Key.formula],
            n_mp_structures=len(df_mp),
        ),
    }
    for name, expected in expected_payloads.items():
        with gzip.open(f"{SITE_FIG_DATA}/{name}.json.gz", "rt") as file:
            assert json.load(file) == expected

    # matterviz bar series take numeric y only: null bins crash its bar labels
    with gzip.open(f"{SITE_FIG_DATA}/mp-trj-hists.json.gz", "rt") as file:
        bar_series = list(json.load(file).values())
    with gzip.open(
        f"{SITE_FIG_DATA}/mp-vs-mp-trj-vs-wbm-arity-hist.json.gz", "rt"
    ) as file:
        bar_series += json.load(file)["datasets"]
    for series in bar_series:
        assert len(series["x"]) == len(series["y"])
        assert all(isinstance(value, int | float) for value in series["y"])

    dataset_counts = build_dataset_element_counts(
        df_mp,
        df_wbm,
        pd.DataFrame({Key.formula: ["Li2O"]}),
    )
    for name, expected in dataset_counts.items():
        committed = pd.read_json(
            f"{SITE_FIG_DATA}/element-counts/{name}.json", typ="series"
        )
        if name.startswith("mp-trj"):  # needs the cache
            assert committed.count() == 89
            assert pd.api.types.is_numeric_dtype(committed)
            continue
        pd.testing.assert_series_equal(
            committed, expected, check_dtype=False, check_names=False
        )
