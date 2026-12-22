"""Metrics for analyzing diatomic potential energy curves.

Big props to Tamas Stenczel and Yuan Chiang who spearheaded this type of PES
smoothness analysis in https://github.com/stenczelt/MACE-MP-work for the MACE-MP
paper https://arxiv.org/abs/2401.00096 (see fig. 56) and MLIP Arena
https://huggingface.co/spaces/atomind/mlip-arena, respectively.
"""

import gzip
import json
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, Self, TypedDict

import numpy as np
from ase.data import atomic_numbers, covalent_radii, vdw_alvarez
from numpy.typing import ArrayLike

from matbench_discovery import PKG_DIR, artifact_name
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
DIATOMIC_METRIC_KEYS = frozenset(
    str(key)
    for key in (
        Key.tortuosity,
        Key.force_flips,
        Key.energy_jump,
        Key.energy_diff_flips,
        Key.force_total_variation,
        Key.force_jump,
        Key.force_energy_mismatch,
        Key.pbe_wall_dist_mae,
        Key.pbe_energy_mae,
        Key.pbe_bond_length_error,
        Key.pbe_well_depth_error,
        Key.pbe_force_mae,
        Key.pbe_vib_freq_error,
    )
)

# Per-element values at which a CDS metric earns full (floor) and no credit (baseline).
# The site scores with the same file (combined-scores.svelte.ts).
with open(f"{PKG_DIR}/metrics/diatomics/score-scales.json", encoding="utf-8") as _file:
    SCORE_SCALES: dict[str, dict[str, float]] = json.load(_file)
# Diagnostics outside CDS that one exploding curve can raise without limit
MEDIAN_METRICS = frozenset(
    {
        Key.force_energy_mismatch,
        Key.force_jump,
        Key.force_total_variation,
        Key.pbe_vib_freq_error,
    }
)


def _homo_key(formula: str) -> str:
    """Return element key for homonuclear pair labels, else formula unchanged."""
    elem1, sep, elem2 = formula.partition("-")
    return elem1 if sep and elem1 == elem2 else formula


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


@dataclass
class DiatomicCurves:
    """Distance grid and curves by element (H) or pair (H-He)."""

    distances: np.ndarray  # shape (n_distances,)
    homo_nuclear: dict[str, DiatomicCurve]
    hetero_nuclear: dict[str, DiatomicCurve] = field(default_factory=dict)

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

        def make_curves(section: str) -> dict[str, DiatomicCurve]:
            curves = {}
            for formula, curve in data.get(section, {}).items():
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
                key = _homo_key(formula) if section == "homo-nuclear" else formula
                curves[key] = DiatomicCurve(
                    samples, curve["energies"], curve.get("forces", [])
                )
            return curves

        return cls(
            distances=distances,
            homo_nuclear=make_curves("homo-nuclear"),
            hetero_nuclear=make_curves("hetero-nuclear"),
        )


def load_dft_reference_curves(
    functional: str = "PBE", ref_path: str | None = None
) -> DiatomicCurves:
    """Load bundled DFT reference curves as DiatomicCurves keyed by formula."""
    from matbench_discovery import ROOT

    dft_ref_path = ref_path or f"{ROOT}/site/src/lib/diatomics-dft.json.gz"
    with gzip.open(dft_ref_path, mode="rt", encoding="utf-8") as file:
        references = json.load(file)[functional]
    return DiatomicCurves(
        distances=np.array([]),
        homo_nuclear={
            _homo_key(formula): DiatomicCurve(
                distances=curve["distances"],
                energies=curve["energies"],
                forces=curve.get("forces", []),
            )
            for formula, curve in references.items()
        },
    )


def find_low_quality_dft_refs(
    ref_curves: DiatomicCurves,
    *,
    min_energy_jump: float = 1.5,
    min_energy_flips: int = 3,
) -> set[str]:
    """Elements whose DFT reference curve is too jumpy to score models against.

    A reference curve is flagged when its own smoothness metrics (evaluated over the
    same element-specific window used to score models) mark it as oscillatory: total
    energy jump at sign-flip points >= min_energy_jump AND number of energy-difference
    sign flips >= min_energy_flips. Requiring both avoids flagging curves with a few
    large but possibly physical features (e.g. Cr2's shelf) or many tiny numerical
    wiggles. SCF convergence issues can produce discontinuities that overwhelm
    the model error signal; exclusions are recomputed from the supplied curves.

    Args:
        ref_curves (DiatomicCurves): DFT reference curves keyed by element symbol.
        min_energy_jump (float): Flag threshold for calc_energy_jump in eV.
        min_energy_flips (int): Flag threshold for calc_energy_diff_flips.

    Returns:
        set[str]: Element symbols with low-quality reference curves.
    """
    low_quality: set[str] = set()
    for elem_symbol, curve in ref_curves.homo_nuclear.items():
        seps, energies = curve.distances, curve.energies
        if seps.size == 0:
            continue
        r_min, r_max = eval_window(elem_symbol, float(np.max(seps)))
        mask = (seps >= r_min) & (seps <= r_max)
        if mask.sum() < 5:
            continue  # too few in-window points to assess smoothness
        if not np.isfinite(energies[mask]).all():
            # non-finite reference energies can't be scored against (and would crash
            # the smoothness metrics below)
            low_quality.add(elem_symbol)
            continue
        if (
            calc_energy_jump(seps[mask], energies[mask]) >= min_energy_jump
            and calc_energy_diff_flips(seps[mask], energies[mask]) >= min_energy_flips
        ):
            low_quality.add(elem_symbol)
    return low_quality


def eval_window(
    elem_symbol: str, seps_max: float, *, r_min_factor: float = 0.9
) -> tuple[float, float]:
    """MLIP Arena window in Å, from 0.9 covalent radii (0.8 for the wall)
    to 3.1 van der Waals radii or the last separation, whichever is smaller.
    """
    atomic_num = atomic_numbers[elem_symbol.split("-", maxsplit=1)[0]]
    r_min = r_min_factor * covalent_radii[atomic_num]
    vdw_radii = vdw_alvarez.vdw_radii
    r_vdw = vdw_radii[atomic_num] if atomic_num < len(vdw_radii) else np.nan
    r_max = min(3.1 * r_vdw, seps_max) if np.isfinite(r_vdw) else seps_max
    return r_min, r_max


def wall_cutoff(formula: str) -> float:
    """First required distance, including samples within 1e-12 Å of the wall."""
    r_min, _ = eval_window(formula, np.inf, r_min_factor=DIATOMIC_WALL_R_MIN_FACTOR)
    return float(r_min - 1e-12)


def calc_diatomic_metrics(
    ref_curves: DiatomicCurves | None,
    pred_curves: DiatomicCurves,
    metrics: dict[str, dict[str, Any]] | None = None,
    *,
    interpolate: bool | int = False,
) -> dict[str, dict[str, float]]:
    """Calculate diatomic curve metrics comparing predicted curves to reference curves.

    Args:
        ref_curves (DiatomicCurves | None): Reference energy curves for each element.
            If None, only metrics that don't require reference data will be calculated.
        pred_curves (DiatomicCurves): Predicted energy curves for each element.
        metrics (dict[str, dict[str, Any]] | None): Map of metric names to
            dictionaries of keyword arguments for each metric function. If None, uses
            all metrics with default parameters. To use a subset of metrics, provide
            a dictionary with those metric names as keys and their keyword arguments
            as values. Empty dictionaries will use default parameters.
        interpolate (bool | int): If False (default), uses the provided points directly.
            If True, uses default number of points for interpolation.
            If an integer, uses that many points for interpolation.
            This value is passed to each metric function that supports it.

    Returns:
        dict[str, dict[str, float]]: Map of element symbols to metric dicts with keys
            being the metric names and values being the metric values. Elements outside
            the Materials Project set (NON_MP_ELEMENTS) are skipped entirely since
            MP-trained models cannot support them. Elements whose DFT reference curve
            is too jumpy to score against (see find_low_quality_dft_refs) still get
            self-consistency metrics but no reference-relative pbe_* metrics.
    """
    requested_metric_keys = (
        {str(key) for key in metrics} if metrics is not None else DIATOMIC_METRIC_KEYS
    )
    if unknown_metrics := requested_metric_keys - DIATOMIC_METRIC_KEYS:
        raise ValueError(
            f"{unknown_metrics=}. Valid keys: {sorted(DIATOMIC_METRIC_KEYS)}"
        )
    requested_metrics = {Key(key) for key in requested_metric_keys}

    results: dict[str, dict[str, float]] = {}
    metric_kwargs = {Key(key): kwargs.copy() for key, kwargs in (metrics or {}).items()}
    for key in requested_metrics & {
        Key.pbe_energy_mae,
        Key.pbe_force_mae,
    }:
        metric_kwargs.setdefault(key, {}).setdefault("interpolate", interpolate)

    low_quality_refs = find_low_quality_dft_refs(ref_curves) if ref_curves else set()
    for elem_symbol, pred_data in pred_curves.homo_nuclear.items():
        if _homo_key(elem_symbol) in NON_MP_ELEMENTS:
            continue  # score all models on the same MP-supported element set
        # Apply the same physical bounds independently to both grids.
        pred_dists = pred_data.distances
        r_min, r_max = eval_window(elem_symbol, np.inf)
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

        energy_args = (seps_pred, pred_energies)
        force_args = (seps_pred, pred_forces)
        # (metric_key, function, positional args) for metrics needing only the
        # predicted curve
        metric_calls: list[tuple[Key, Any, tuple[Any, ...]]] = [
            (Key.tortuosity, calc_tortuosity, energy_args),
            (Key.energy_diff_flips, calc_energy_diff_flips, energy_args),
            (Key.energy_jump, calc_energy_jump, energy_args),
            (Key.force_flips, calc_force_flips, force_args),
            (Key.force_total_variation, calc_force_total_variation, force_args),
            (Key.force_jump, calc_force_jump, force_args),
        ]

        # Keep self-consistency metrics even when the reference fails the quality gate.
        if (
            ref_curves
            and _homo_key(elem_symbol) not in low_quality_refs
            and (ref_data := ref_curves.homo_nuclear.get(elem_symbol))
        ):
            order = np.argsort(ref_data.distances)
            ref_dists = ref_data.distances[order]
            ref_energies = ref_data.energies[order]
            ref_mask = (ref_dists >= r_min) & (ref_dists <= r_max)
            vib_freq_args = (
                elem_symbol,
                ref_dists[ref_mask],
                ref_energies[ref_mask],
                *energy_args,
            )
            metric_calls.insert(
                0, (Key.pbe_vib_freq_error, calc_pbe_vib_freq_error, vib_freq_args)
            )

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
            if (
                left >= 0
                and r_start < r_end
                and len(distances) >= 2
                and np.isfinite(energies).all()
                and np.isfinite(forces).all()
            ):
                seps_ref = _window_grid(ref_dists, r_start, r_end)
                pair_args = (
                    seps_ref,
                    np.interp(seps_ref, ref_dists, ref_energies),
                    distances,
                    energies,
                )
                # Binding eligibility depends on the full PBE well, even for
                # predictions that end just short of 6 Å.
                bound = ref_dists >= r_start
                well = _window_grid(distances, r_start, r_end)
                bond_args = (
                    ref_dists[bound],
                    ref_energies[bound],
                    well,
                    np.interp(well, distances, energies),
                )
                force_pair_args = (
                    seps_ref,
                    _interp_curve(seps_ref, ref_dists, ref_data.forces[order]),
                    distances,
                    forces,
                )
                wall_args = (
                    ref_dists,
                    ref_energies,
                    pred_dists,
                    pred_data.energies,
                    r_start,
                )
                metric_calls[:0] = [
                    (Key.pbe_wall_dist_mae, calc_pbe_wall_dist_mae, wall_args),
                    (Key.pbe_energy_mae, calc_pbe_energy_mae, pair_args),
                    (Key.pbe_bond_length_error, calc_pbe_bond_length_error, bond_args),
                    (Key.pbe_well_depth_error, calc_pbe_well_depth_error, bond_args),
                ]
                metric_calls += [
                    (
                        Key.force_energy_mismatch,
                        calc_force_energy_mismatch,
                        (distances, energies, forces),
                    ),
                    (Key.pbe_force_mae, calc_force_mae, force_pair_args),
                ]
            else:
                print(
                    f"Skipping {elem_symbol} PBE errors: prediction doesn't cover the "
                    f"compared {r_start:.2f}-{r_end:.2f} Å"
                )

        results[elem_symbol] = {
            key: calc_fn(*args, **metric_kwargs.get(key, {}))
            for key, calc_fn, args in metric_calls
            if key in requested_metrics
        }

    return results


def score_diatomic_curves(
    model: CalcModel,
    ref_curves: DiatomicCurves,
    pred_curves: DiatomicCurves,
    *,
    excluded_formula_reasons: Mapping[str, str] | None = None,
    allow_partial_rerun: bool = False,
) -> dict[str, dict[str, float]]:
    """Per-element diatomic metrics scored as published.

    Interpolates ref and pred onto 200 shared points and drops the model's curated
    exclusions. An independent rerun may lose curves, in which case the count
    contributes to the reproducibility verdict. Published scores require full coverage.
    """
    # deferred: exclusions imports NON_MP_ELEMENTS from this module
    from matbench_discovery.metrics.diatomics.exclusions import (
        get_excluded_formula_reasons,
    )

    # A gap shared by every curve also disappears from the top-level grid.
    if (np.abs(np.diff(pred_curves.distances)) > MAX_GRID_STEP).any():
        raise ValueError(f"{model}: grid has gaps larger than {MAX_GRID_STEP} Å")
    if excluded_formula_reasons is None:
        excluded_formula_reasons = get_excluded_formula_reasons(model)
    excluded = {_homo_key(formula) for formula in excluded_formula_reasons}
    eligible = ref_curves.homo_nuclear.keys() - NON_MP_ELEMENTS - excluded
    metrics = calc_diatomic_metrics(ref_curves, pred_curves, interpolate=200)
    # An exclusion is for a curve that can't be evaluated, never for a bad one.
    scorable = sorted(
        elem for elem in excluded if Key.pbe_energy_mae in metrics.get(elem, {})
    )
    if scorable and not allow_partial_rerun:
        raise ValueError(f"{model}: excluded curves of {scorable} can be scored")
    # A curve can pass the smoothness checks but fail in the wider PBE window.
    # Count it as missing unless the reference itself failed the quality gate.
    scored = {elem: values for elem, values in metrics.items() if elem in eligible}
    unscored = {
        elem for elem, values in scored.items() if Key.pbe_energy_mae not in values
    }
    if unscored:
        for elem in unscored - find_low_quality_dft_refs(ref_curves):
            del scored[elem]
    if not scored:
        raise ValueError(f"{model}: no scorable diatomic curves")
    # The site derives coverage from exclusions. A partial file must never get
    # the same coverage as a complete run.
    if not allow_partial_rerun and (missing := eligible - scored.keys()):
        raise ValueError(f"{model}: missing diatomic curves for {sorted(missing)}")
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
    models. The supplied metrics must be computed with default frequency-fit settings
    and have model-specific exclusions applied, matching the published finite mean.
    """
    eligible = set()
    excluded_refs = NON_MP_ELEMENTS | find_low_quality_dft_refs(ref_curves)
    for element, curve in ref_curves.homo_nuclear.items():
        if element in excluded_refs or len(curve.distances) < 3:
            continue
        lower, upper = eval_window(element, float(curve.distances.max()))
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
