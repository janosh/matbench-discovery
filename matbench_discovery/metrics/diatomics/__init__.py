"""Metrics for analyzing diatomic potential energy curves.

Big props to Tamas Stenczel and Yuan Chiang who spearheaded this type of PES
smoothness analysis in https://github.com/stenczelt/MACE-MP-work for the MACE-MP
paper https://arxiv.org/abs/2401.00096 (see fig. 56) and MLIP Arena
https://huggingface.co/spaces/atomind/mlip-arena, respectively.
"""

import gzip
import json
from collections.abc import Collection, Mapping
from dataclasses import dataclass
from typing import Any, Self, TypedDict

import numpy as np
from ase.data import atomic_numbers, covalent_radii, vdw_alvarez
from numpy.typing import ArrayLike

from matbench_discovery import PKG_DIR, ROOT, artifact_name
from matbench_discovery.calculators import CalcModel
from matbench_discovery.cost import with_cost_block
from matbench_discovery.enums import Key, Model
from matbench_discovery.metrics.diatomics.energy import (
    PBE_WINDOW_MAX_ENERGY_EV,
    _interp_curve,
    _window_grid,
    calc_energy_diff_flips,
    calc_energy_jump,
    calc_pbe_bond_length_error,
    calc_pbe_energy_mae,
    calc_pbe_vib_freq_error,
    calc_pbe_wall_dist_mae,
    calc_pbe_well_depth_error,
    calc_tortuosity,
)
from matbench_discovery.metrics.diatomics.force import (
    calc_force_energy_mismatch,
    calc_force_flips,
    calc_force_jump,
    calc_force_mae,
    calc_force_total_variation,
)
from matbench_discovery.model_yaml import (
    FileRef,
    file_ref_name,
    merge_file_ref,
    update_yaml_file,
)


class VibFreqCoverage(TypedDict):
    """Fit coverage over a model-independent set of eligible reference curves."""

    n_valid: int
    n_eligible: int
    failed_elements: list[str]
    missing_elements: list[str]


DiatomicsYamlValue = str | float | dict[str, str] | FileRef | VibFreqCoverage | None
# Elements absent from the Materials Project (MP covers 89 elements: H-Pu minus these
# five), and hence from MPtrj/OMat24-derived training data. Models trained on MP data
# cannot predict them, so diatomic metrics skip them for every model (and the runner
# tolerates their missing curves without per-model exclusion bookkeeping).
NON_MP_ELEMENTS = frozenset({"Po", "At", "Rn", "Fr", "Ra"})
DIATOMIC_WALL_R_MIN_FACTOR = 0.8
# The widest interval on the runner's 119-point geometric grid is 0.205 Å.
MAX_GRID_STEP = 0.21
# Curves may end this far (Å) before the reference does. Energies are aligned at the
# last point, so a missing tail would change the scores.
MAX_MISSING_TAIL = 0.05

# Per-element values at which a CDS metric earns full (floor) and no credit (baseline).
# The site scores with the same file (combined-scores.svelte.ts).
with open(f"{PKG_DIR}/metrics/diatomics/score-scales.json", encoding="utf-8") as _file:
    SCORE_SCALES = json.load(_file)
# Diagnostics outside CDS that one exploding curve can raise without limit
MEDIAN_METRICS = frozenset(
    {
        Key.force_energy_mismatch,
        Key.force_jump,
        Key.force_total_variation,
        Key.pbe_vib_freq_error,
    }
)


class DiatomicCurve:
    """Energies and forces for a single diatomic molecule at multiple distances."""

    distances: np.ndarray  # shape (n_distances,)
    energies: np.ndarray  # shape (n_distances,)
    forces: np.ndarray  # shape (n_distances, n_atoms, 3)

    def __init__(
        self, distances: ArrayLike, energies: ArrayLike, forces: ArrayLike
    ) -> None:
        """Convert inputs to numpy arrays and check per-distance lengths agree."""
        self.distances = np.asarray(distances)
        self.energies = np.asarray(energies)
        self.forces = np.asarray(forces)

        n_dist, n_e = len(self.distances), len(self.energies)
        if n_e != n_dist:
            raise ValueError(f"distance and energy counts differ: {n_dist} != {n_e}")
        if (n_f := len(self.forces)) != n_dist:
            raise ValueError(f"distance and force counts differ: {n_dist} != {n_f}")


def homonuclear_element(formula: str) -> str:
    """Element of a homonuclear curve key, ``H`` or ``H-H``."""
    elem, _, partner = formula.partition("-")
    if partner not in {"", elem}:
        raise ValueError(f"{formula} is not homonuclear")
    return elem


@dataclass
class DiatomicCurves:
    """Distance grid and homonuclear curves by element symbol."""

    distances: np.ndarray  # shape (n_distances,)
    homo_nuclear: dict[str, DiatomicCurve]

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> Self:
        """Create DiatomicCurves from a dictionary loaded from JSON."""
        distances = np.asarray(data["distances"])
        if (
            distances.ndim != 1
            or not distances.size
            or not np.isfinite(distances).all()
        ):
            raise ValueError("Expected a nonempty finite distance grid")
        direction = 1 if distances[0] < distances[-1] else -1
        grid = distances[::direction]
        if np.any(grid[1:] <= grid[:-1]):
            raise ValueError("Expected a strictly monotonic distance grid")

        curves = {}
        for formula, curve in data.get("homo-nuclear", {}).items():
            if not len(curve["energies"]):
                continue
            # Only samples below the wall cutoff may be trimmed.
            samples = np.asarray(curve.get("distances", distances))
            omitted = len(grid) - len(samples)
            if not np.array_equal(samples[::direction], grid[omitted:]) or (
                omitted and grid[omitted - 1] >= wall_cutoff(formula)
            ):
                raise ValueError(
                    f"{formula} must cover the distance grid from the wall cutoff"
                )
            curves[homonuclear_element(formula)] = DiatomicCurve(
                samples, curve["energies"], curve.get("forces", [])
            )
        return cls(distances=distances, homo_nuclear=curves)


def load_dft_reference_curves(functional: str = "PBE") -> DiatomicCurves:
    """Load bundled DFT reference curves keyed by element symbol."""
    with gzip.open(f"{ROOT}/site/src/lib/diatomics-dft.json.gz") as file:
        references = json.load(file)[functional]
    return DiatomicCurves(
        distances=np.array([]),
        homo_nuclear={
            homonuclear_element(formula): DiatomicCurve(
                curve["distances"], curve["energies"], curve["forces"]
            )
            for formula, curve in references.items()
        },
    )


def find_low_quality_dft_refs(ref_curves: DiatomicCurves) -> set[str]:
    """Elements whose DFT reference curve is too jumpy to score models against.

    A reference curve is flagged when its own smoothness metrics (evaluated over the
    same element-specific window used to score models) mark it as oscillatory: total
    energy jump at sign-flip points >= 1.5 eV AND at least 3 energy-difference sign
    flips. Requiring both avoids flagging curves with a few large but possibly physical
    features (e.g. Cr2's shelf) or many tiny numerical wiggles. SCF convergence issues
    can produce discontinuities that overwhelm the model error signal; exclusions are
    recomputed from the supplied curves.
    """
    low_quality: set[str] = set()
    for elem_symbol, curve in ref_curves.homo_nuclear.items():
        r_min, r_max = eval_window(elem_symbol)
        mask = (curve.distances >= r_min) & (curve.distances <= r_max)
        if mask.sum() < 5:
            continue  # too few in-window points to assess smoothness
        window = curve.distances[mask], curve.energies[mask]
        # non-finite reference energies can't be scored against (and would crash the
        # smoothness metrics)
        if not np.isfinite(window[1]).all() or (
            calc_energy_jump(*window) >= 1.5 and calc_energy_diff_flips(*window) >= 3
        ):
            low_quality.add(elem_symbol)
    return low_quality


def eval_window(formula: str, *, r_min_factor: float = 0.9) -> tuple[float, float]:
    """MLIP Arena window in Å, from 0.9 covalent radii (0.8 for the wall)
    to 3.1 van der Waals radii, or unbounded for elements without one.
    """
    atomic_num = atomic_numbers[formula.partition("-")[0]]
    vdw_radii = vdw_alvarez.vdw_radii
    r_vdw = vdw_radii[atomic_num] if atomic_num < len(vdw_radii) else np.nan
    r_max = 3.1 * r_vdw if np.isfinite(r_vdw) else np.inf
    return r_min_factor * covalent_radii[atomic_num], r_max


def wall_cutoff(formula: str) -> float:
    """First required distance, including samples within 1e-12 Å of the wall."""
    r_min, _ = eval_window(formula, r_min_factor=DIATOMIC_WALL_R_MIN_FACTOR)
    return float(r_min - 1e-12)


def calc_diatomic_metrics(
    ref_curves: DiatomicCurves, pred_curves: DiatomicCurves
) -> dict[str, dict[str, float]]:
    """Calculate each element's metrics from its predicted and reference curves.

    Elements outside the Materials Project set (NON_MP_ELEMENTS) are skipped since
    MP-trained models cannot support them. Elements without a reference curve or whose
    curve is too jumpy to score against (see find_low_quality_dft_refs) still get
    self-consistency metrics but no reference-relative pbe_* metrics.
    """
    results: dict[str, dict[str, float]] = {}
    low_quality_refs = find_low_quality_dft_refs(ref_curves)
    for elem_symbol, pred_data in pred_curves.homo_nuclear.items():
        if elem_symbol in NON_MP_ELEMENTS:
            continue  # score all models on the same MP-supported element set
        # Apply the same physical bounds independently to both grids.
        pred_dists = pred_data.distances
        r_min, r_max = eval_window(elem_symbol)
        pred_mask = (pred_dists >= r_min) & (pred_dists <= r_max)
        if pred_mask.sum() < 5:  # too few points in window for stable metrics
            print(f"Skipping {elem_symbol} diatomic metrics: <5 points in eval window")
            continue
        seps_pred = pred_dists[pred_mask]
        pred_energies = pred_data.energies[pred_mask]
        pred_forces = pred_data.forces[pred_mask]

        # skip curves still non-finite within the window (model instability at scored
        # geometries); they'd fail metric validation and abort the whole model otherwise
        if not (np.isfinite(pred_energies).all() and np.isfinite(pred_forces).all()):
            print(f"Skipping {elem_symbol} diatomic metrics: non-finite curve values")
            continue

        smoothness: dict[str, float] = {
            Key.tortuosity: calc_tortuosity(seps_pred, pred_energies),
            Key.energy_diff_flips: calc_energy_diff_flips(seps_pred, pred_energies),
            Key.energy_jump: calc_energy_jump(seps_pred, pred_energies),
            Key.force_flips: calc_force_flips(seps_pred, pred_forces),
            Key.force_total_variation: calc_force_total_variation(
                seps_pred, pred_forces
            ),
            Key.force_jump: calc_force_jump(seps_pred, pred_forces),
        }
        ref_data = ref_curves.homo_nuclear.get(elem_symbol)
        # Keep self-consistency metrics even when the reference fails the quality gate.
        if ref_data is None or elem_symbol in low_quality_refs:
            results[elem_symbol] = smoothness
            continue

        order = np.argsort(ref_data.distances)
        ref_dists = ref_data.distances[order]
        ref_energies = ref_data.energies[order]

        # Keep the native samples bracketing both endpoints for interpolation
        # and the force-energy consistency check.
        above_far = ref_energies - ref_energies[-1]
        r_start = float(ref_dists[above_far <= PBE_WINDOW_MAX_ENERGY_EV][0])
        r_end = min(float(ref_dists[-1]), float(pred_dists.max()))
        pred_order = np.argsort(pred_dists)
        grid = pred_dists[pred_order]
        left = grid.searchsorted(r_start, side="right") - 1
        right = grid.searchsorted(r_end)
        in_window = pred_order[left : right + 1]
        distances = pred_dists[in_window]
        energies = pred_data.energies[in_window]
        forces = pred_data.forces[in_window]
        # YAML files list the metrics in the order they are merged below
        energy_errors: dict[str, float] = {}
        force_errors: dict[str, float] = {}
        if (
            left >= 0
            and r_start < r_end
            and np.isfinite(energies).all()
            and np.isfinite(forces).all()
        ):
            seps_ref = _window_grid(ref_dists, r_start, r_end)
            # Binding eligibility depends on the full PBE well, even for
            # predictions that end just short of 6 Å.
            bound = ref_dists >= r_start
            well = _window_grid(distances, r_start, r_end)
            well_args = (
                ref_dists[bound],
                ref_energies[bound],
                well,
                np.interp(well, distances, energies),
            )
            energy_errors = {
                Key.pbe_wall_dist_mae: calc_pbe_wall_dist_mae(
                    ref_dists, ref_energies, pred_dists, pred_data.energies, r_start
                ),
                Key.pbe_energy_mae: calc_pbe_energy_mae(
                    seps_ref,
                    np.interp(seps_ref, ref_dists, ref_energies),
                    distances,
                    energies,
                ),
                Key.pbe_bond_length_error: calc_pbe_bond_length_error(*well_args),
                Key.pbe_well_depth_error: calc_pbe_well_depth_error(*well_args),
            }
            force_errors = {
                Key.force_energy_mismatch: calc_force_energy_mismatch(
                    distances, energies, forces
                ),
                Key.pbe_force_mae: calc_force_mae(
                    seps_ref,
                    _interp_curve(seps_ref, ref_dists, ref_data.forces[order]),
                    distances,
                    forces,
                ),
            }
        else:
            print(
                f"Skipping {elem_symbol} PBE errors: prediction doesn't cover the "
                f"compared {r_start:.2f}-{r_end:.2f} Å"
            )
        ref_mask = (ref_dists >= r_min) & (ref_dists <= r_max)
        energy_errors[Key.pbe_vib_freq_error] = calc_pbe_vib_freq_error(
            elem_symbol,
            ref_dists[ref_mask],
            ref_energies[ref_mask],
            seps_pred,
            pred_energies,
        )
        results[elem_symbol] = energy_errors | smoothness | force_errors

    return results


def get_excluded_formula_reasons(
    model: CalcModel,
    invalid_formulas: Collection[str] = (),
    curves: Collection[str] = (),
) -> dict[str, str]:
    """Combine YAML-curated and run-discovered exclusions for one model.

    Curated reasons take precedence, but no formula with a curve is excluded: a rerun
    may succeed where the registered one failed. Formulas with elements outside the
    Materials Project set are omitted because metrics skip them globally.
    """
    reasons = dict.fromkeys(invalid_formulas, "invalid or unsupported curve")
    if model != "emt":  # the debug calculator has no Model YAML to curate exclusions in
        curated = model.metrics.get("diatomics") or {}
        reasons |= curated.get("excluded_formula_reasons", {})
    return {
        formula: reasons[formula]
        for formula in sorted(reasons)
        if formula not in curves and NON_MP_ELEMENTS.isdisjoint(formula.split("-"))
    }


def score_diatomic_curves(
    model: CalcModel,
    ref_curves: DiatomicCurves,
    pred_curves: DiatomicCurves,
    *,
    excluded_formula_reasons: Mapping[str, str] | None = None,
    allow_partial_rerun: bool = False,
) -> dict[str, dict[str, float]]:
    """Per-element diatomic metrics scored as published.

    Drops the model's curated exclusions. An independent rerun may lose curves, in which
    case the count contributes to the reproducibility verdict. Published scores require
    full coverage.
    """
    # A gap shared by every curve also disappears from the top-level grid.
    if (np.abs(np.diff(pred_curves.distances)) > MAX_GRID_STEP).any():
        raise ValueError(f"{model}: grid has gaps larger than {MAX_GRID_STEP} Å")
    if excluded_formula_reasons is None:
        excluded_formula_reasons = get_excluded_formula_reasons(model)
    excluded = set(map(homonuclear_element, excluded_formula_reasons))
    eligible = ref_curves.homo_nuclear.keys() - NON_MP_ELEMENTS - excluded
    metrics = calc_diatomic_metrics(ref_curves, pred_curves)
    # An exclusion is for a curve that can't be evaluated, never for a bad one.
    scorable = sorted(
        elem for elem in excluded if Key.pbe_energy_mae in metrics.get(elem, {})
    )
    if scorable and not allow_partial_rerun:
        raise ValueError(f"{model}: excluded curves of {scorable} can be scored")
    # A curve can pass the smoothness checks but fail in the wider PBE window.
    # Count it as missing unless the reference itself failed the quality gate.
    low_quality_refs = find_low_quality_dft_refs(ref_curves)
    scored = {
        elem: values
        for elem, values in metrics.items()
        if elem in eligible
        and (Key.pbe_energy_mae in values or elem in low_quality_refs)
    }
    if not scored:
        raise ValueError(f"{model}: no scorable diatomic curves")
    # The site derives coverage from exclusions. A partial file must never get
    # the same coverage as a complete run.
    if not allow_partial_rerun and (missing := eligible - scored.keys()):
        raise ValueError(f"{model}: missing diatomic curves for {sorted(missing)}")
    ref_end = max(ref_curves.homo_nuclear[elem].distances.max() for elem in scored)
    pred_end = min(pred_curves.homo_nuclear[elem].distances.max() for elem in scored)
    if pred_end < ref_end - MAX_MISSING_TAIL:
        raise ValueError(
            f"{model}: curves end at {pred_end:.3f} Å, not {ref_end:.3f} Å"
        )
    return scored


def score_predictions(
    model: Model,
    data: dict[str, Any],
    *,
    excluded_formula_reasons: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Score a new run or registered file for write_metrics_to_yaml."""
    reference = load_dft_reference_curves()
    predictions = DiatomicCurves.from_dict(data)
    metrics = score_diatomic_curves(
        model, reference, predictions, excluded_formula_reasons=excluded_formula_reasons
    )
    return {
        "metrics": metrics,
        "run_metadata": data.get("run_metadata", {}),
        "vib_freq_coverage": calc_vib_freq_coverage(reference, predictions, metrics),
    }


def calc_vib_freq_coverage(
    ref_curves: DiatomicCurves,
    pred_curves: DiatomicCurves,
    metrics: dict[str, dict[str, float]],
) -> VibFreqCoverage:
    """Count valid, failed/excluded and missing fits against reference-only eligibility.

    Eligibility uses each reference's full evaluation window, never a model's grid or
    supported elements. Low-quality, unbound and non-MP references are excluded for all
    models. The supplied metrics must have model-specific exclusions applied, matching
    the published finite mean.
    """
    eligible = set()
    excluded_refs = NON_MP_ELEMENTS | find_low_quality_dft_refs(ref_curves)
    for element, curve in ref_curves.homo_nuclear.items():
        if element in excluded_refs:
            continue
        lower, upper = eval_window(element)
        mask = (curve.distances >= lower) & (curve.distances <= upper)
        distances, energies = curve.distances[mask], curve.energies[mask]
        if len(distances) >= 3 and np.isfinite(
            calc_pbe_vib_freq_error(element, distances, energies, distances, energies)
        ):
            eligible.add(element)
    valid = {
        element
        for element, values in metrics.items()
        if np.isfinite(values.get(Key.pbe_vib_freq_error, np.nan))
    }
    if invalid := valid - eligible:
        raise ValueError(
            "Frequency metrics include reference-ineligible elements: "
            f"{sorted(invalid)}"
        )
    missing = eligible - pred_curves.homo_nuclear.keys()
    return VibFreqCoverage(
        n_valid=len(valid),
        n_eligible=len(eligible),
        failed_elements=sorted(eligible - valid - missing),
        missing_elements=sorted(missing),
    )


def diatomic_metric_means(
    metrics: dict[str, dict[str, float]], *, robust: bool = True
) -> dict[str, float]:
    """One value per metric over all elements, at 4 significant figures in first-seen
    metric order. NaN means that a metric doesn't apply to an element, e.g. the bond
    length of a pair PBE doesn't bind, infinity that the prediction fails it. Metrics
    without a finite average are omitted.

    Published (robust) values survive a few exploding curves. The mean of a CDS metric
    clips each element to the metric's scale, so the site's subscore of the mean is the
    mean of the elements' subscores and a broken curve costs as much as a missing one.
    Unbounded diagnostics are medians. Reproducibility checks compare the plain means of
    finite values, which also change when only an exploding curve does.
    """
    metric_values: dict[str, list[float]] = {}
    for elem_metrics in metrics.values():
        for metric, value in elem_metrics.items():
            metric_values.setdefault(str(metric), []).append(value)
    medians = MEDIAN_METRICS if robust else {Key.force_energy_mismatch}
    averages: dict[str, float] = {}
    for metric, elem_values in metric_values.items():
        values = np.array(elem_values, dtype=float)
        if (values < 0).any():
            raise ValueError(f"Negative {metric}: {values.min()}")
        if robust and (scale := SCORE_SCALES.get(metric)):
            values = values.clip(scale["floor"], scale["baseline"])
        values = values[~np.isnan(values) if metric in medians else np.isfinite(values)]
        if values.size:
            average = np.median(values) if metric in medians else np.mean(values)
            if np.isfinite(average):
                averages[metric] = float(f"{average:.4}")
    return averages


def write_metrics_to_yaml(
    model: Model,
    metrics: dict[str, dict[str, float]],
    pred_file_path: str | None = None,
    *,
    run_metadata: Mapping[str, object],
    vib_freq_coverage: VibFreqCoverage | None = None,
    replace_author_reported: bool = False,
) -> dict[str, DiatomicsYamlValue]:
    """Write per-element averages and fit coverage to metrics.diatomics and
    return the written block (provenance first; absent metrics are removed).

    A recompute (pred_file_path=None) keeps the file ref, excluded_formula_reasons
    and reproducibility verdict; a pred_file_path (inside $MBD_CACHE_DIR/models)
    registers a new run, dropping old file metadata even at the same filename.
    run_metadata is the prediction file's own run_metadata (empty if absent): it yields
    the cost block (cost.with_cost_block), an optional pred_file_url and a new run's
    exclusions.
    """

    def build_block(previous: dict[str, Any]) -> dict[str, Any]:
        """Build the section from the prior one read under update_yaml_file's lock."""
        recompute = pred_file_path is None
        existing = previous if recompute else {}  # only a recompute reuses metadata
        block: dict[str, Any] = {}
        pred_name = file_ref_name(existing.get("pred_file"))
        if pred_file_path is not None:
            pred_name = artifact_name(pred_file_path)
        if pred_name is not None:
            url = run_metadata.get("pred_file_url")
            block["pred_file"] = merge_file_ref(
                existing.get("pred_file"),
                pred_name,
                url=url if isinstance(url, str) else None,
            )
        if exclusions := (existing if recompute else run_metadata).get(
            "excluded_formula_reasons"
        ):
            block["excluded_formula_reasons"] = exclusions
        block |= diatomic_metric_means(metrics)
        if vib_freq_coverage is not None:
            block["pbe_vib_freq_coverage"] = vib_freq_coverage
        if recompute and "reproducibility" in previous:
            block["reproducibility"] = previous["reproducibility"]
        return with_cost_block(
            block,
            run_metadata,
            after="pred_file",
            existing=previous,
            same_artifact=recompute,
            context=f"{model.name} metrics.diatomics",
            replace_author_reported=replace_author_reported,
        )

    written = update_yaml_file(model.yaml_path, "metrics.diatomics", build_block)
    print(f"Wrote {model.label} diatomic metrics to {model.yaml_path}")
    return dict(written["metrics"]["diatomics"])
