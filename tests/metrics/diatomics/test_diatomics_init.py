"""Test diatomic curve metrics calculation functions."""

import gzip
import json
import re
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import pytest
import yaml
from ase.data import atomic_numbers, covalent_radii, vdw_alvarez

from matbench_discovery import artifact_path
from matbench_discovery.enums import Key, Model
from matbench_discovery.metrics import diatomics
from matbench_discovery.metrics.diatomics import (
    DiatomicCurve,
    DiatomicCurves,
    eval_window,
)
from matbench_discovery.model_yaml import file_ref_url, make_file_ref, update_yaml_file
from tests.utils import patch_model_metadata


def write_diatomics_yaml(
    model: Model, yaml_path: Path, metrics: Mapping[str, object]
) -> None:
    """Write temp model YAML and clear cached metadata (fixture restores it)."""
    yaml_path.write_text(
        yaml.safe_dump(
            {"model_name": "test_model", "metrics": {"diatomics": dict(metrics)}}
        ),
        encoding="utf-8",
    )
    model.__dict__.pop("metadata", None)


@pytest.fixture
def diatomics_model(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> tuple[Model, Path]:
    """Model["mace_mp_0"] with a fresh temp YAML patched in as its yaml_path."""
    model = Model["mace_mp_0"]
    yaml_path = tmp_path / "model.yml"
    patch_model_metadata(monkeypatch, model, yaml_path=str(yaml_path))
    write_diatomics_yaml(model, yaml_path, {})
    return model, yaml_path


def test_diatomic_classes() -> None:
    """Test DiatomicCurve and DiatomicCurves initialization and validation."""
    distances = [1.0, 2.0]
    energies = [0.1, 0.2]
    forces = [[[0.1, 0, 0], [-0.1, 0, 0]], [[0.0, 0, 0], [0.0, 0, 0]]]

    curve = DiatomicCurve(distances=distances, energies=energies, forces=forces)
    assert {*map(type, (curve.distances, curve.energies, curve.forces))} == {np.ndarray}
    for actual, expected in [
        (curve.distances, distances),
        (curve.energies, energies),
        (curve.forces, forces),
    ]:
        np.testing.assert_array_equal(actual, np.asarray(expected))

    data = {
        "distances": distances,
        "homo-nuclear": {"H": {"energies": energies, "forces": forces}},
        "hetero-nuclear": {"H-He": {"energies": energies, "forces": forces}},
    }
    curves = DiatomicCurves.from_dict(data)
    assert isinstance(curves.homo_nuclear["H"], DiatomicCurve)
    h_he_curve = curves.hetero_nuclear.get("H-He")
    assert isinstance(h_he_curve, DiatomicCurve)
    np.testing.assert_array_equal(curves.distances, distances)
    np.testing.assert_array_equal(curves.homo_nuclear["H"].distances, distances)
    np.testing.assert_array_equal(h_he_curve.distances, distances)
    np.testing.assert_array_equal(curves.homo_nuclear["H"].energies, energies)
    np.testing.assert_array_equal(h_he_curve.energies, energies)

    bad_curve_args = {"distances": distances, "energies": energies, "forces": forces}
    for override, message in [
        ({"energies": [0]}, "distance and energy counts differ"),
        ({"forces": forces[:1]}, "distance and force counts differ"),
        ({"forces": []}, "distance and force counts differ"),  # missing forces
    ]:
        with pytest.raises(ValueError, match=message):
            DiatomicCurve(**(bad_curve_args | override))
    # a JSON curve without forces fails on load, not later inside the metrics
    with pytest.raises(ValueError, match=r"force counts differ: 2 != 0"):
        DiatomicCurves.from_dict(
            {"distances": distances, "homo-nuclear": {"H": {"energies": energies}}}
        )
    # Only an unscored prefix may be dropped, never a gap or the far endpoint.
    grid = [0.1, *distances]
    data = {"distances": grid, "homo-nuclear": {"H": bad_curve_args}}
    trimmed = DiatomicCurves.from_dict(data)
    np.testing.assert_array_equal(trimmed.homo_nuclear["H"].distances, distances)
    for samples in ([0.5, 1.5], [1.0, 1.0], [2.0, 1.0], [0.1, 2.0], [0.1, 1.0]):
        bad_curve_args["distances"] = samples
        with pytest.raises(ValueError, match="must cover the distance grid"):
            DiatomicCurves.from_dict(data)
    grid[0] = 0.3  # inside the scored window
    bad_curve_args["distances"] = distances
    with pytest.raises(ValueError, match="must cover the distance grid"):
        DiatomicCurves.from_dict(data)


@pytest.mark.parametrize("grid", [[1, 1], [1, np.nan], [2, 1, 3], []])
def test_prediction_grid(grid: list[float]) -> None:
    """Reject malformed grids even if every curve inherits them."""
    with pytest.raises(ValueError, match="distance grid"):
        DiatomicCurves.from_dict({"distances": grid})


@pytest.mark.parametrize(("far_energy", "eligible"), [(0.08, True), (0.03, False)])
def test_binding_eligibility(far_energy: float, *, eligible: bool) -> None:
    """Binding eligibility is independent of the last prediction."""
    distances = np.array([0.3, 0.6, 1.0, 1.4, 2.0, 3.0, 5.0, 6.0])
    energies = np.array([1.0, 0.2, 0, 0.01, 0.02, 0.03, 0.11 - far_energy, far_energy])
    reference = h_curves(distances, energies)
    for count in (7, 8):
        pred = h_curves(distances[:count], energies[:count])
        metrics = diatomics.calc_diatomic_metrics(reference, pred, interpolate=200)["H"]
        for key in (Key.pbe_bond_length_error, Key.pbe_well_depth_error):
            assert metrics[key] == 0 if eligible else np.isnan(metrics[key])


@pytest.mark.parametrize("end", [5, 6])
def test_pbe_pair_counts(end: int) -> None:
    """Truncating PBE self-predictions keeps all reference-eligible comparisons."""
    reference = diatomics.load_dft_reference_curves()
    curves = {}
    for symbol, curve in reference.homo_nuclear.items():
        keep = curve.distances <= end
        curves[symbol] = DiatomicCurve(
            curve.distances[keep], curve.energies[keep], curve.forces[keep]
        )
    metrics = diatomics.calc_diatomic_metrics(
        reference, DiatomicCurves(np.array([]), curves), interpolate=200
    )
    keys = (Key.pbe_bond_length_error, Key.pbe_well_depth_error, Key.pbe_vib_freq_error)
    for key in keys:
        assert sum(np.isfinite(values[key]) for values in metrics.values()) == 81


def test_missing_common_grid_points() -> None:
    """Reject missing samples even when removed from the declared grid too."""
    distances = np.linspace(0.1, 6, 119)
    reference = h_curves(distances)
    pred = h_curves(distances[(distances < 0.7) | (distances > 3.5)])
    with pytest.raises(ValueError, match="grid has gaps"):
        diatomics.score_diatomic_curves("emt", reference, pred)


def test_load_dft_reference_curves(tmp_path: Path) -> None:
    """DFT reference loader converts bundled JSON schema to DiatomicCurves."""
    forces = [
        [[0.1, 0, 0], [-0.1, 0, 0]],
        [[0.0, 0, 0], [0.0, 0, 0]],
    ]
    ref_path = tmp_path / "diatomics-dft.json.gz"
    h2_curve = {"distances": [0.7, 1.0], "energies": [0.2, 0.0], "forces": forces}
    ref_path.write_bytes(gzip.compress(json.dumps({"PBE": {"H-H": h2_curve}}).encode()))

    curves = diatomics.load_dft_reference_curves(ref_path=f"{ref_path}")

    assert list(curves.homo_nuclear) == ["H"]
    curve = curves.homo_nuclear["H"]
    np.testing.assert_array_equal(curve.distances, np.array([0.7, 1.0]))
    np.testing.assert_array_equal(curve.energies, np.array([0.2, 0.0]))
    np.testing.assert_array_equal(curve.forces, np.asarray(forces))


def base_curve(
    distances: np.ndarray, *, equilibrium_distance: float = 1.5
) -> np.ndarray:
    """Simple Morse potential."""
    return 5 * (1 - np.exp(-2 * (distances - equilibrium_distance))) ** 2 - 5


def make_element_curves(
    curves_by_elem: dict[str, np.ndarray],
    distances: np.ndarray | None = None,
    forces: np.ndarray | None = None,
) -> DiatomicCurves:
    """Wrap per-element energy arrays in DiatomicCurves (log grid + zero forces)."""
    distances = np.logspace(1, -1, 40) if distances is None else distances
    homo_nuclear = {
        elem: DiatomicCurve(
            distances=distances,
            energies=energies,
            forces=np.zeros((len(distances), 2, 3)) if forces is None else forces,
        )
        for elem, energies in curves_by_elem.items()
    }
    return DiatomicCurves(distances=distances, homo_nuclear=homo_nuclear)


def h_curves(
    distances: np.ndarray,
    energies: np.ndarray | None = None,
    forces: np.ndarray | None = None,
) -> DiatomicCurves:
    """Wrap one H-H curve in DiatomicCurves (energies/forces default to zeros)."""
    energies = np.zeros(len(distances)) if energies is None else energies
    return make_element_curves({"H": energies}, distances=distances, forces=forces)


@pytest.mark.parametrize(
    (
        "equilibrium_distance",
        "energy_shift",
        "pbe_energy_mae",
        "energy_jump",
    ),
    [
        (1.5, 0, 0, 1.22),
        (1.5, 1, 0, 1.22),
        (2.0, 0, 14.08, 3.35),
    ],
    ids=["no_mod", "vertical_shift", "morse"],
)
def test_curve_shifts(
    equilibrium_distance: float,
    energy_shift: float,
    pbe_energy_mae: float,
    energy_jump: float,
) -> None:
    """Test metrics for various curve modifications."""
    distances = np.logspace(1, -1, 40)
    ref_energies = base_curve(distances)
    pred_energies = (
        base_curve(distances, equilibrium_distance=equilibrium_distance) + energy_shift
    )
    dummy_forces = np.zeros((len(distances), 2, 3))
    dummy_forces[:, 0, 0] = -np.gradient(ref_energies, distances)
    dummy_forces[:, 1, 0] = np.gradient(ref_energies, distances)

    ref_curves = h_curves(distances, ref_energies, dummy_forces)
    pred_curves = h_curves(distances, pred_energies, dummy_forces)
    metrics_out = diatomics.calc_diatomic_metrics(ref_curves, pred_curves)

    expected_metrics = {
        Key.pbe_energy_mae: pbe_energy_mae,
        Key.tortuosity: 1,
        Key.energy_jump: energy_jump,
    }
    for metric_key, expect in expected_metrics.items():
        actual = metrics_out["H"][metric_key]
        assert actual == pytest.approx(expect, abs=0.5), f"{metric_key=}"


@pytest.mark.parametrize(
    ("ref_distances", "pred_distances", "interpolate"),
    [
        (np.array([0.1, 0.2]), np.array([2.0, 2.5, 3.0, 3.5, 3.7]), 50),
        (np.array([0.3, 0.4]), np.array([2.0, 2.5, 3.0, 3.5, 3.7]), 50),
        (
            np.array([0.8, 1.2, 1.6, 2.0, 2.4]),
            np.array([0.9, 1.3, 1.7, 2.1, 2.5]),
            False,
        ),
    ],
    ids=["masked_empty", "no_overlap", "mismatched_grid_no_interp"],
)
def test_pbe_force_mae_skips_unusable_ref_window(
    ref_distances: np.ndarray, pred_distances: np.ndarray, interpolate: bool | int
) -> None:
    """PBE force MAE skips unusable reference windows and grids."""
    metrics_out = diatomics.calc_diatomic_metrics(
        h_curves(ref_distances),
        h_curves(pred_distances),
        metrics={Key.pbe_force_mae: {}},
        interpolate=interpolate,
    )

    assert metrics_out["H"] == {}


def test_calc_diatomic_metrics_gates_low_quality_refs_and_non_mp_elements() -> None:
    """Non-MP and in-window non-finite curves are skipped; jumpy refs lose pbe_*."""
    distances = np.logspace(1, -1, 40)
    smooth = base_curve(distances)
    # oscillating reference: large alternating jumps at every point in the window
    jumpy = smooth + 5 * (-1) ** np.arange(len(distances))
    # non-finite reference: cannot be scored against and must not crash the gate
    non_finite = np.full(len(distances), np.nan)
    ref_curves = make_element_curves(
        {"H": smooth, "Ho": jumpy, "Po": smooth, "Er": non_finite}
    )
    # distances[14] ~ 1.9 A lies inside the Li/Mg windows; distances[0] = 10 A lies
    # beyond Na's 3.1 * r_vdw cutoff
    nan_in_window, nan_outside_window = smooth.copy(), smooth.copy()
    nan_in_window[14] = nan_outside_window[0] = np.nan
    pred_curves = make_element_curves(
        {
            "H": smooth,
            "Ho": smooth,
            "Po": smooth,
            "Er": smooth,
            "Li": nan_in_window,
            "Na": nan_outside_window,
            "Mg": smooth,
        }
    )
    pred_curves.homo_nuclear["Mg"].forces[14, 0, 0] = np.nan

    assert diatomics.find_low_quality_dft_refs(ref_curves) == {"Ho", "Er"}
    metrics_out = diatomics.calc_diatomic_metrics(ref_curves, pred_curves)
    # curves non-finite inside the scored window (Li energies, Mg forces) are skipped
    # instead of aborting the model; out-of-window NaNs (Na) are never scored
    assert set(metrics_out) == {"H", "Ho", "Er", "Na"}
    assert np.isfinite(list(metrics_out["Na"].values())).all()
    assert Key.pbe_energy_mae in metrics_out["H"]
    # jumpy/non-finite reference: self-consistency metrics only, no ref-relative ones
    for gated_elem in ("Ho", "Er"):
        assert Key.pbe_energy_mae not in metrics_out[gated_elem]
        assert Key.tortuosity in metrics_out[gated_elem]
    # without reference curves there is no quality gate but non-MP skip still applies
    no_ref_out = diatomics.calc_diatomic_metrics(None, pred_curves)
    assert set(no_ref_out) == {"H", "Ho", "Er", "Na"}


def test_bundled_pbe_reference_is_smooth_and_bonded_along_x() -> None:
    """Bundled PBE curves pass the quality gate; forces lie on x like model dimers."""
    ref_curves = diatomics.load_dft_reference_curves("PBE")

    assert diatomics.find_low_quality_dft_refs(ref_curves) == set()
    # model dimers are built along x (diatomics.generate_diatomics), and pbe_force_mae
    # scores the x component, so the reference must use the same bond axis
    for curve in ref_curves.homo_nuclear.values():
        forces = np.asarray(curve.forces)
        assert np.abs(forces[..., 1:]).max() < 0.15 * np.abs(forces[..., 0]).max()


@pytest.mark.parametrize("predicted_elements", [("H", "Cs"), ("Cs",), ()])
def test_vib_freq_coverage(predicted_elements: tuple[str, ...]) -> None:
    """Failed and missing predictions never shrink the reference-only denominator."""
    reference = diatomics.load_dft_reference_curves("PBE")
    cesium = reference.homo_nuclear["Cs"]
    curves = {
        "H": reference.homo_nuclear["H"],
        "Cs": DiatomicCurve(
            cesium.distances, np.zeros_like(cesium.energies), cesium.forces
        ),
    }
    predictions = DiatomicCurves(
        reference.distances,
        {element: curves[element] for element in predicted_elements},
    )
    metrics = diatomics.calc_diatomic_metrics(
        reference, predictions, metrics={Key.pbe_vib_freq_error: {}}
    )
    coverage = diatomics.calc_vib_freq_coverage(reference, predictions, metrics)
    assert coverage["n_eligible"] == 81
    assert coverage["n_valid"] == int("H" in predicted_elements)
    assert coverage["failed_elements"] == (["Cs"] if "Cs" in predicted_elements else [])
    assert len(coverage["missing_elements"]) == 81 - len(predicted_elements)
    assert not set(predicted_elements) & set(coverage["missing_elements"])
    # Unbound and non-MP references are excluded for every model.
    assert not {"He", "Ne", "Ar", "Kr", "Xe", "Po"} & set(coverage["missing_elements"])
    assert diatomics.calc_vib_freq_coverage(
        DiatomicCurves(np.array([]), {"H": DiatomicCurve([], [], [])}), predictions, {}
    ) == dict(n_valid=0, n_eligible=0, failed_elements=[], missing_elements=[])
    with pytest.raises(ValueError, match=r"reference-ineligible elements.*He"):
        diatomics.calc_vib_freq_coverage(
            reference, predictions, metrics | {"He": {Key.pbe_vib_freq_error: 1.0}}
        )


def test_diatomic_curve_metrics(
    pred_ref_diatomic_curves: tuple[DiatomicCurves, DiatomicCurves],
) -> None:
    """Test full metrics calculation pipeline."""
    ref_curves, pred_curves = pred_ref_diatomic_curves

    # all energy + force metrics are computed (DiatomicCurve always carries forces)
    metrics = diatomics.calc_diatomic_metrics(ref_curves, pred_curves)
    assert set(metrics) == {"H", "He"}
    for elem_metrics in metrics.values():
        assert set(map(str, elem_metrics)) == diatomics.DIATOMIC_METRIC_KEYS
        assert np.isfinite(list(elem_metrics.values())).all()

    custom_metrics: dict[str, dict[str, object]] = {
        Key.pbe_wall_dist_mae: {"thresholds_ev": (1.0,)},
    }
    custom_results = diatomics.calc_diatomic_metrics(
        ref_curves, pred_curves, metrics=custom_metrics
    )
    assert set(custom_results["H"]) == set(custom_metrics)
    assert custom_results["H"][Key.pbe_wall_dist_mae] >= 0

    modified_dists = ref_curves.distances * 1.001  # 0.1% difference
    modified_ref_curves = DiatomicCurves(
        distances=modified_dists,
        homo_nuclear={
            elem: DiatomicCurve(
                distances=modified_dists, energies=curve.energies, forces=curve.forces
            )
            for elem, curve in ref_curves.homo_nuclear.items()
        },
        hetero_nuclear=ref_curves.hetero_nuclear,
    )

    with pytest.raises(
        ValueError,
        match="Reference and predicted distances must be same when interpolate=False",
    ):
        diatomics.calc_diatomic_metrics(
            modified_ref_curves, pred_curves, interpolate=False
        )

    for interpolate in (True, 50):
        interp_results = diatomics.calc_diatomic_metrics(
            modified_ref_curves, pred_curves, interpolate=interpolate
        )
        # interpolation onto the shifted grid still yields every finite metric
        for elem, elem_metrics in interp_results.items():
            assert set(elem_metrics) == set(metrics[elem])
            assert np.isfinite(list(elem_metrics.values())).all()
        assert interp_results.keys() == metrics.keys()

    with pytest.raises(
        ValueError,
        match=re.escape(
            "unknown_metrics={'invalid'}. Valid keys: ['energy_diff_flips'"
        ),
    ):
        diatomics.calc_diatomic_metrics(
            ref_curves, pred_curves, metrics={"invalid": {}}
        )
    with pytest.raises(ValueError, match="uncorrected_energy"):
        diatomics.calc_diatomic_metrics(
            ref_curves, pred_curves, metrics={Key.dft_energy: {}}
        )


def test_write_metrics_to_yaml(
    diatomics_model: tuple[Model, Path],
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Metrics and the file's cost block land in YAML, keeping curated metadata."""
    model, yaml_path = diatomics_model
    pred_file = "models/mace/mace-mp-0/2025-02-13-diatomics.json.gz"
    pred_file_url = "https://figshare.com/files/fake-url-00000"
    # url/size/md5 survive recomputing the declared source.
    existing_file_refs = {
        "pred_file": make_file_ref(
            pred_file, url=pred_file_url, size=12345, md5="a" * 32
        ),
    }

    for refs in (existing_file_refs, {"pred_file": make_file_ref(pred_file)}):
        write_diatomics_yaml(model, yaml_path, refs)
        assert diatomics.write_metrics_to_yaml(model, {}, run_metadata={}) == refs
        assert yaml.safe_load(yaml_path.read_text())["metrics"]["diatomics"] == refs

    # New runs, including overwrites at the same path, cannot inherit old provenance.
    new_pred_file = "models/mace/mace-mp-0/2026-06-28-diatomics.json.gz"
    old_cost = {"cost": {"source": "runner", "hardware": "H200", "run_time_sec": 99}}
    # paths in the cache dir are stored as models/... names; relative paths resolve
    # against the cwd, so a bare name only works from inside the cache dir
    monkeypatch.chdir(artifact_cache)
    for path_arg, name in (
        (artifact_path(pred_file), pred_file),
        (artifact_path(new_pred_file), new_pred_file),
        (new_pred_file, new_pred_file),
    ):
        write_diatomics_yaml(model, yaml_path, existing_file_refs | old_cost)
        assert diatomics.write_metrics_to_yaml(
            model, {}, pred_file_path=path_arg, run_metadata={}
        ) == {"pred_file": make_file_ref(name)}
    # inside the cache dir but outside models/, or outside the cache dir entirely
    for outside_path in (
        f"{yaml_path.parent}/outside.json.gz",
        f"{artifact_cache.parent}/models/mace/mace-mp-0/outside.json.gz",
    ):
        with pytest.raises(ValueError, match="must be inside"):
            diatomics.write_metrics_to_yaml(
                model, {}, pred_file_path=outside_path, run_metadata={}
            )

    write_diatomics_yaml(model, yaml_path, existing_file_refs)
    metrics_by_element: dict[str, dict[str, float]] = {
        "H": {Key.energy_jump: 1.0, Key.tortuosity: 1.0},
        "He": {Key.energy_jump: 2.0, Key.tortuosity: 1.5},
    }
    expected_metrics = {
        Key.energy_jump: 1.5,
        Key.tortuosity: 1.25,
    }
    result = diatomics.write_metrics_to_yaml(model, metrics_by_element, run_metadata={})
    assert (
        yaml.safe_load(yaml_path.read_text())["metrics"]["diatomics"]
        == result
        == {**existing_file_refs, **expected_metrics}
    )

    # pred_file_path overrides the existing pred_file (dropping its url/size/md5);
    # the file's cost block is recorded right after pred_file, audit keys ignored
    write_diatomics_yaml(model, yaml_path, existing_file_refs)
    run_cost = {"hardware": "H100", "run_time_sec": 120.0, "max_gpu_mem_gb": 11.5}
    file_run_metadata = {
        "cost_source": "runner",
        **run_cost,
        "excluded_formula_reasons": {"He-He": "invalid or unsupported curve"},
        "versions": {"ase": "3.29.0"},
        "hostnames": ["node-a"],
    }
    # Only a new registration imports the run's exclusions. A recompute uses
    # precisely the roster scored using the YAML, even if it excludes nothing.
    recomputed = diatomics.write_metrics_to_yaml(
        model, metrics_by_element, run_metadata=file_run_metadata
    )
    assert "excluded_formula_reasons" not in recomputed
    result = diatomics.write_metrics_to_yaml(
        model,
        metrics_by_element,
        pred_file_path=new_pred_file,
        run_metadata=file_run_metadata,
    )
    assert result == {
        "pred_file": make_file_ref(new_pred_file),
        "cost": {"source": "runner", **run_cost},
        "excluded_formula_reasons": {"He-He": "invalid or unsupported curve"},
        **expected_metrics,
    }
    assert list(result)[:2] == ["pred_file", "cost"]

    # recomputes re-derive the cost from the file while curated exclusions written
    # after Model.metadata was cached survive
    assert model.metrics["diatomics"]["cost"]["run_time_sec"] == 120  # caches
    update_yaml_file(
        str(yaml_path),
        "metrics.diatomics",
        {"cost": {"source": "runner", "hardware": "H100", "run_time_sec": 7.0}}
        | {"excluded_formula_reasons": {"Li-Li": "curated"}},
    )
    recomputed = diatomics.write_metrics_to_yaml(
        model, metrics_by_element, run_metadata=file_run_metadata
    )
    assert recomputed["cost"] == result["cost"]
    assert recomputed["excluded_formula_reasons"] == {"Li-Li": "curated"}
    assert yaml.safe_load(yaml_path.read_text())["metrics"]["diatomics"] == recomputed

    # a recompute keeps the reproducibility verdict, a new registration drops it
    repro = {"status": "reproduced", "rel_changes": {"tortuosity": 0.0}}
    update_yaml_file(str(yaml_path), "metrics.diatomics", {"reproducibility": repro})
    kept = diatomics.write_metrics_to_yaml(
        model, metrics_by_element, run_metadata=file_run_metadata
    )
    assert kept["reproducibility"] == repro
    replaced = diatomics.write_metrics_to_yaml(
        model,
        metrics_by_element,
        pred_file_path=new_pred_file,
        run_metadata=file_run_metadata,
    )
    assert "reproducibility" not in replaced


def test_eval_window() -> None:
    """eval_window returns element-specific bounds and handles missing vdW radii."""
    atomic_num_h = atomic_numbers["H"]
    r_min, r_max = eval_window("H-H", 6.0)
    assert r_min == pytest.approx(0.9 * covalent_radii[atomic_num_h])
    assert r_max == pytest.approx(min(3.1 * vdw_alvarez.vdw_radii[atomic_num_h], 6.0))
    # seps_max caps r_max (3.1 * vdW(Cu) > 6)
    assert eval_window("Cu-Cu", 6.0)[1] == pytest.approx(6.0)

    # Og lies beyond ASE's vdW radius table, so seps_max alone caps r_max
    r_min, r_max = eval_window("Og-Og", 6.0)
    assert r_min == pytest.approx(0.9 * covalent_radii[atomic_numbers["Og"]])
    assert r_max == pytest.approx(6.0)


def test_general_window_excludes_deeper_overlap() -> None:
    """General metrics ignore the steep repulsive region below 0.9*r_cov."""
    dists = np.linspace(0.1, 6.0, 60)  # spans below H's window (~0.28 Å) and above
    energies = np.exp(-dists)  # smooth, small gradient in-window
    energies[dists < 0.2] = 1e6  # huge spike in the excluded deep-overlap region
    pred = h_curves(dists, energies)
    metrics = diatomics.calc_diatomic_metrics(ref_curves=None, pred_curves=pred)
    # the 1e6 spike is below H's r_min so the in-window smooth curve has no jump
    assert metrics["H"][Key.energy_jump] == pytest.approx(0)


def test_diatomic_metric_means() -> None:
    """Broken elements cost as much as missing ones, inapplicable ones nothing."""
    errors = {"H": 0.2, "He": 0.4, "Li": 1e6, "B": np.inf, "Be": np.nan}
    keys = (
        "pbe_energy_mae",
        "force_jump",
        "force_energy_mismatch",
        "energy_diff_flips",
    )
    metrics = {elem: dict.fromkeys(keys, value) for elem, value in errors.items()}
    metrics["H"] |= {"force_flips": 0}  # below its floor of 1, which earns full credit
    metrics["He"] |= {"force_flips": 2}
    assert diatomics.diatomic_metric_means(metrics) == {
        "pbe_energy_mae": (0.2 + 0.4 + 2 * 0.8) / 4,
        "force_jump": 500000,  # the infinite error counts as the largest
        "force_energy_mismatch": 500000,
        "energy_diff_flips": 333300,
        "force_flips": 1.5,
    }
    # Reproducibility checks see that an exploding curve changed.
    plain = diatomics.diatomic_metric_means(metrics, robust=False)
    assert plain == dict.fromkeys(keys, 333300) | {
        "force_energy_mismatch": 500000,
        "force_flips": 1,
    }
    # Most elements failing leaves no finite median. Errors can't be negative.
    failed = {"H": {"force_jump": np.inf}, "He": {"force_jump": 1.0}}
    assert diatomics.diatomic_metric_means(failed) == {}
    with pytest.raises(ValueError, match="Negative force_jump: -inf"):
        diatomics.diatomic_metric_means({"H": {"force_jump": -np.inf}})


@pytest.mark.parametrize("model", [m for m in Model if m.metrics.get("diatomics")])
def test_published_metrics_lie_on_their_score_scale(model: Model) -> None:
    """A CDS metric outside its scale was not averaged by diatomic_metric_means."""
    published = model.metrics["diatomics"]
    for metric, scale in diatomics.SCORE_SCALES.items():
        if (value := published.get(metric)) is not None:
            assert scale["floor"] <= value <= scale["baseline"], metric


def test_exclusions_cannot_hide_scorable_curves() -> None:
    """A model can't drop a curve for being bad, only for being impossible to score."""
    distances = np.linspace(0.3, 6, 58)
    curves = h_curves(distances, base_curve(distances))
    model = Model["mace_mp_0"]
    reasons = {"H-H": "exploding errors"}
    with pytest.raises(ValueError, match=r"excluded curves of \['H'\] can be scored"):
        diatomics.score_diatomic_curves(
            model, curves, curves, excluded_formula_reasons=reasons
        )


def test_pbe_metrics_window() -> None:
    """PBE errors start 5 eV up the PBE wall and reach 6 A. Only walls go deeper."""
    distances = np.linspace(0.3, 6, 58)
    energies = base_curve(distances)
    above_far = energies - energies[-1]
    start_idx = int(np.flatnonzero(above_far <= 5)[0])
    ref_curves = h_curves(distances, energies)

    def score(
        energies: np.ndarray, distances: np.ndarray = distances
    ) -> dict[str, float]:
        pred_curves = h_curves(distances, energies)
        metrics = diatomics.calc_diatomic_metrics(
            ref_curves, pred_curves, interpolate=200
        )["H"]
        return {key: val for key, val in metrics.items() if key.startswith("pbe_")}

    wall_key = Key.pbe_wall_dist_mae
    exact = score(energies)
    assert exact == pytest.approx(dict.fromkeys(exact, 0), abs=1e-12)
    # softer above the window: only the wall distance notices
    softer = energies.copy()
    softer[:start_idx] = energies[start_idx] + 0.5 * (
        energies[:start_idx] - energies[start_idx]
    )
    soft_errors = score(softer)
    assert soft_errors.pop(wall_key) > 0.01
    assert soft_errors == pytest.approx(dict.fromkeys(soft_errors, 0), abs=1e-12)
    # wrong at 5 A, beyond H's ~3.7 A general window: energy and force errors notice
    bump = energies + np.exp(-((distances - 5) ** 2) / 0.1)
    assert score(bump)[Key.pbe_energy_mae] > 0.05

    # a prediction ending early is compared up to its end, where both are aligned
    short = distances <= 5.5
    assert score(energies[short], distances[short]) == pytest.approx(exact, abs=1e-3)

    # Deep minima just outside either endpoint must not set the well. Sampling
    # the two linear segments at the cutoffs explicitly gives the same scores.
    start = distances[start_idx]
    grid = np.array([0.5, start - 0.125, start + 0.125, 1.5, 2, 3, 5.875, 6.125])
    holes = np.array([100, -10, 10, -5, -2, -1, 10, -10])
    clipped = np.sort(np.append(grid[:-1], [start, 6]))
    expected = score(np.interp(clipped, grid, holes), clipped)
    assert expected[Key.pbe_well_depth_error] < 0.01
    actual = score(holes[::-1], grid[::-1])
    for key in expected.keys() - {Key.pbe_vib_freq_error}:
        assert actual[key] == expected[key]

    # without a point at or below the window start, or failing at 5 A, there are no
    # PBE errors but the vibrational frequency
    failed = np.where(distances == distances[47], np.nan, energies)
    late = distances > distances[start_idx]
    for pred_energies, pred_distances in (
        (failed, distances),
        (energies[late], distances[late]),
    ):
        assert set(score(pred_energies, pred_distances)) == {Key.pbe_vib_freq_error}
        with pytest.raises(ValueError, match="no scorable diatomic curves"):
            diatomics.score_diatomic_curves(
                Model["mace_mp_0"],
                ref_curves,
                h_curves(pred_distances, pred_energies),
                excluded_formula_reasons={},
            )


def test_write_metrics_drops_deprecated_and_handles_nan(
    diatomics_model: tuple[Model, Path],
) -> None:
    """Recompute drops deprecated keys, skips NaN elements, unions per-element keys."""
    model, yaml_path = diatomics_model
    # existing block carries a deprecated metric (smoothness) + a nested file ref
    existing_file_refs = {
        "pred_file": make_file_ref(
            "models/mace/mace-mp-0/2025-02-13-diatomics.json.gz",
            url="https://figshare.com/files/x",
        ),
        "smoothness": 9.9,
    }
    write_diatomics_yaml(model, yaml_path, existing_file_refs)

    # Preserve first-seen order even when a metric's first finite value comes later.
    metrics: dict[str, dict[str, float]] = {
        "H": {
            Key.energy_jump: float("nan"),
            Key.tortuosity: 2.0,
            Key.pbe_energy_mae: 0.5,
            Key.pbe_vib_freq_error: 47.7,
        },
        "He": {
            Key.energy_jump: 3.0,
            Key.tortuosity: float("nan"),
            Key.pbe_vib_freq_error: float("nan"),
        },
    }
    coverage = diatomics.VibFreqCoverage(
        n_valid=1, n_eligible=3, failed_elements=["He"], missing_elements=["Li"]
    )
    result = diatomics.write_metrics_to_yaml(
        model, metrics, run_metadata={}, vib_freq_coverage=coverage
    )

    assert "smoothness" not in result  # deprecated key fully dropped
    assert "smoothness" not in yaml_path.read_text(encoding="utf-8")
    assert file_ref_url(result["pred_file"]) == "https://figshare.com/files/x"
    assert "pred_file_url" not in result
    assert list(result)[1:3] == ["energy_jump", "tortuosity"]
    assert result["energy_jump"] == 3.0
    assert result["tortuosity"] == 2.0  # mean over the one finite value
    assert result["pbe_energy_mae"] == 0.5  # unioned key present only on H
    assert result["pbe_vib_freq_error"] == 47.7  # over the one finite value
    assert result["pbe_vib_freq_coverage"] == coverage
    assert yaml.safe_load(yaml_path.read_text())["metrics"]["diatomics"] == result

    # All-nonfinite metrics are omitted and stale coverage is cleared.
    all_nan = diatomics.write_metrics_to_yaml(
        model,
        {"H": {Key.tortuosity: float("nan"), Key.force_jump: float("inf")}},
        run_metadata={},
    )
    assert "tortuosity" not in all_nan
    assert "force_jump" not in all_nan
    assert "tortuosity" not in yaml_path.read_text(encoding="utf-8")
    assert "pbe_vib_freq_coverage" not in all_nan  # stale coverage must not survive
