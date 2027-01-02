"""Test diatomic curve metrics calculation functions."""

import gzip
import json
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import pytest
import yaml
from ase.data import atomic_numbers, covalent_radii

from matbench_discovery import ROOT, artifact_path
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
        "homo-nuclear": {
            "H-H": {"energies": energies, "forces": forces},
            "He-He": {"energies": [], "forces": []},  # failed curves are dropped
        },
    }
    curves = DiatomicCurves.from_dict(data)
    np.testing.assert_array_equal(curves.distances, distances)
    assert list(curves.homo_nuclear) == ["H"]
    np.testing.assert_array_equal(curves.homo_nuclear["H"].distances, distances)
    np.testing.assert_array_equal(curves.homo_nuclear["H"].energies, energies)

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
    # a heteronuclear curve must not replace that of its first element
    data["homo-nuclear"]["H-He"] = data["homo-nuclear"]["H-H"]
    with pytest.raises(ValueError, match="H-He is not homonuclear"):
        DiatomicCurves.from_dict(data)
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
        metrics = diatomics.calc_diatomic_metrics(reference, pred)["H"]
        for key in (Key.pbe_bond_length_error, Key.pbe_well_depth_error):
            assert metrics[key] == pytest.approx(0 if eligible else np.nan, nan_ok=True)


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
        reference, DiatomicCurves(np.array([]), curves)
    )
    keys = (Key.pbe_bond_length_error, Key.pbe_well_depth_error, Key.pbe_vib_freq_error)
    for key in keys:
        assert sum(np.isfinite(values[key]) for values in metrics.values()) == 81


@pytest.mark.parametrize(
    ("low", "high", "message"),
    [(0.7, 3.5, "grid has gaps"), (5.9, 7, r"curves end at 5\.900 Å, not 6\.000 Å")],
)
def test_missing_common_grid_points(low: float, high: float, message: str) -> None:
    """Reject missing samples even when removed from the declared grid too."""
    distances = np.linspace(0.1, 6, 119)
    reference = h_curves(distances)
    pred = h_curves(distances[(distances < low + 1e-6) | (distances > high)])
    with pytest.raises(ValueError, match=message):
        diatomics.score_diatomic_curves("emt", reference, pred)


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


SELF_CONSISTENCY_KEYS = [
    Key.tortuosity,
    Key.energy_diff_flips,
    Key.energy_jump,
    Key.force_flips,
    Key.force_total_variation,
    Key.force_jump,
]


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
    # published YAML files list the metrics in this order
    assert list(metrics_out["H"]) == [
        Key.pbe_wall_dist_mae,
        Key.pbe_energy_mae,
        Key.pbe_bond_length_error,
        Key.pbe_well_depth_error,
        Key.pbe_vib_freq_error,
        *SELF_CONSISTENCY_KEYS,
        Key.force_energy_mismatch,
        Key.pbe_force_mae,
    ]
    # jumpy, non-finite or no reference: self-consistency metrics only
    for elem in ("Ho", "Er", "Na"):
        assert list(metrics_out[elem]) == SELF_CONSISTENCY_KEYS


def test_bundled_pbe_reference_is_smooth_and_bonded_along_x() -> None:
    """Bundled PBE curves pass the quality gate; forces lie on x like model dimers."""
    ref_curves = diatomics.load_dft_reference_curves()
    with gzip.open(f"{ROOT}/site/src/lib/diatomics-dft.json.gz") as file:
        raw_curves = json.load(file)["PBE"]
    assert [f"{elem}-{elem}" for elem in ref_curves.homo_nuclear] == list(raw_curves)
    for key in ("distances", "energies", "forces"):
        actual = getattr(ref_curves.homo_nuclear["Cu"], key)
        np.testing.assert_array_equal(actual, raw_curves["Cu-Cu"][key])

    assert diatomics.find_low_quality_dft_refs(ref_curves) == set()
    # model dimers are built along x (diatomics.generate_diatomics), and pbe_force_mae
    # scores the x component, so the reference must use the same bond axis
    for curve in ref_curves.homo_nuclear.values():
        forces = np.asarray(curve.forces)
        assert np.abs(forces[..., 1:]).max() < 0.15 * np.abs(forces[..., 0]).max()


@pytest.mark.parametrize("predicted_elements", [("H", "Cs"), ("Cs",), ()])
def test_vib_freq_coverage(predicted_elements: tuple[str, ...]) -> None:
    """Failed and missing predictions never shrink the reference-only denominator."""
    reference = diatomics.load_dft_reference_curves()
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
    metrics = diatomics.calc_diatomic_metrics(reference, predictions)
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
    # covalent and van der Waals radii of H are 0.31 and 1.2 Å
    assert eval_window("H-H") == pytest.approx((0.9 * 0.31, 3.1 * 1.2))
    assert diatomics.wall_cutoff("H-H") == pytest.approx(0.8 * 0.31)
    # Og lies beyond ASE's vdW radius table
    assert eval_window("Og") == (0.9 * covalent_radii[atomic_numbers["Og"]], np.inf)


def test_general_window_excludes_deeper_overlap() -> None:
    """General metrics ignore the steep repulsive region below 0.9*r_cov."""
    dists = np.linspace(0.1, 6.0, 60)  # spans below H's window (~0.28 Å) and above
    energies = np.exp(-dists)  # smooth, small gradient in-window
    energies[dists < 0.2] = 1e6  # huge spike in the excluded deep-overlap region
    pred = h_curves(dists, energies)
    metrics = diatomics.calc_diatomic_metrics(h_curves(dists), pred)
    # the 1e6 spike is below H's r_min so the in-window smooth curve has no jump
    assert metrics["H"][Key.energy_jump] == pytest.approx(0)


def test_metric_values() -> None:
    """Each key holds its own metric, and references may come in any order."""
    dists = np.linspace(0.3, 3.5, 33)  # inside H's window
    energies = base_curve(dists) + 0.3 * np.sin(9 * dists)
    forces = np.zeros((33, 2, 3))
    forces[:, 0, 0] = 2 * np.cos(7 * dists)
    pred = h_curves(dists, energies, forces)
    ref_forces = forces.copy()
    ref_forces[:, 0, 0] += 0.5
    ref_forces[:, 1, 0] -= 0.5
    ref = h_curves(dists[::-1], base_curve(dists)[::-1], ref_forces[::-1])
    metrics = diatomics.calc_diatomic_metrics(ref, pred)["H"]
    expected = {
        Key.tortuosity: diatomics.calc_tortuosity(dists, energies),
        Key.energy_diff_flips: diatomics.calc_energy_diff_flips(dists, energies),
        Key.energy_jump: diatomics.calc_energy_jump(dists, energies),
        Key.force_flips: diatomics.calc_force_flips(dists, forces),
        Key.force_total_variation: diatomics.calc_force_total_variation(dists, forces),
        Key.force_jump: diatomics.calc_force_jump(dists, forces),
    }
    assert len(set(expected.values())) == len(expected) == len(SELF_CONSISTENCY_KEYS)
    assert {key: metrics[key] for key in SELF_CONSISTENCY_KEYS} == expected
    assert metrics["pbe_force_mae"] == pytest.approx(0.5, rel=1e-12)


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
    failed["H"]["force_jump"] = -np.inf
    with pytest.raises(ValueError, match="Negative force_jump: -inf"):
        diatomics.diatomic_metric_means(failed)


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
    energies = base_curve(distances) - 3  # references may use any energy zero too
    above_far = energies - energies[-1]
    start_idx = int(np.flatnonzero(above_far <= 5)[0])
    ref_curves = h_curves(distances, energies)

    def score(
        energies: np.ndarray, distances: np.ndarray = distances
    ) -> dict[str, float]:
        pred_curves = h_curves(distances, energies)
        metrics = diatomics.calc_diatomic_metrics(ref_curves, pred_curves)["H"]
        return {key: val for key, val in metrics.items() if key.startswith("pbe_")}

    wall_key = Key.pbe_wall_dist_mae
    exact = score(energies)
    assert exact == pytest.approx(dict.fromkeys(exact, 0), abs=1e-12)
    # models may use any energy zero
    assert score(energies + 100) == pytest.approx(exact, abs=1e-10)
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
    assert score(energies[short], distances[short]) == pytest.approx(exact, abs=1e-12)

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

    # without points on both sides of the window start, or failing at 5 A, there are no
    # PBE errors but the vibrational frequency
    failed = np.where(distances == distances[47], np.nan, energies)
    failed_forces = np.broadcast_to(failed[:, None, None], (len(failed), 2, 3))
    late, early = distances > start, distances <= start
    for pred_curves in (
        h_curves(distances, failed),
        h_curves(distances, energies, failed_forces),
        h_curves(distances[late], energies[late]),
        h_curves(distances[early], energies[early]),
    ):
        metrics = diatomics.calc_diatomic_metrics(ref_curves, pred_curves)["H"]
        pbe_keys = {key for key in metrics if key.startswith("pbe_")}
        assert pbe_keys == {Key.pbe_vib_freq_error}
        with pytest.raises(ValueError, match="no scorable diatomic curves"):
            diatomics.score_diatomic_curves(
                Model["mace_mp_0"],
                ref_curves,
                pred_curves,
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
