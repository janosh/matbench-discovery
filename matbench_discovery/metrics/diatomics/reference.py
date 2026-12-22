"""Build and postprocess DFT diatomic reference curves from spin candidates."""

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise
from operator import itemgetter
from typing import Any, Literal

SpinCandidate = int | str
CurvePoint = dict[str, Any]


@dataclass(frozen=True)
class CurvePostprocessEdit:
    """Metadata for one DFT reference curve postprocess edit."""

    kind: Literal[
        "isolated_spin_branch_drop",
        "isolated_energy_bump",
        "collapsed_scf_point",
    ]
    distance: float
    original_spin: str
    replacement_spin: str | None
    original_energy: float
    replacement_energy: float | None
    expected_energy: float


def point_energy(point: Mapping[str, Any]) -> float:
    """Return the final, sigma->0 energy from a curve point."""
    return float(point["energies"][-1])


def finite_energy_points(points: Sequence[Mapping[str, Any]]) -> list[CurvePoint]:
    """Return copies of the points with finite final energies and distances."""
    finite_points: list[CurvePoint] = []
    for point in points:
        try:
            values = point_energy(point), float(point["distance"])
        except LookupError, TypeError, ValueError:
            continue
        if all(map(math.isfinite, values)):
            finite_points.append(dict(point))
    return finite_points


def count_dissociation_tail_jumps(energies: Sequence[float]) -> int:
    """Count steps of at least 0.1 eV among up to the final three points.

    At the largest sampled separations, a molecular PEC should be approaching its
    dissociation limit. A large step there signals a branch hop such as the failed
    O/r2SCAN 6 Å point. The short-range endpoint is deliberately ignored because a
    steep repulsive wall is physical.
    """
    return sum(abs(after - before) >= 0.1 for before, after in pairwise(energies[-3:]))


def count_magmom_discontinuities(magmoms: Sequence[Sequence[float] | None]) -> int:
    """Count adjacent points where either atom's local moment changes by >= 1 μB.

    Missing moments are skipped. This is a diagnostic rather than an automatic
    rejection criterion because a genuine spin crossover can also change local
    moments discontinuously.
    """
    return sum(
        any(
            abs(after - before) >= 1
            for before, after in zip(previous, current, strict=True)
        )
        for previous, current in pairwise(magmoms)
        if previous is not None and current is not None
    )


def drop_collapsed_scf_points(
    points: Sequence[CurvePoint], spin_candidate: str
) -> tuple[list[CurvePoint], list[CurvePostprocessEdit]]:
    """Drop variationally collapsed SCF points from one candidate curve.

    Some fixed-spin runs (mostly f-electron heavy lanthanides) collapse to spurious
    solutions tens to thousands of eV below the rest of their own branch (e.g. one
    Gd/r2SCAN AFM point at -261 eV between -74 eV neighbors). No smooth PEC has a
    single-point dip of 20 eV; wells are eV-scale. Such points would always win the
    per-distance min-merge, so they must be removed per candidate before merging.
    Iterates so consecutive collapsed points peel off one by one.
    """
    kept = sorted(points, key=itemgetter("distance"))
    edits: list[CurvePostprocessEdit] = []
    idx = 0
    while len(kept) > 1 and idx < len(kept):
        energy = point_energy(kept[idx])
        neighbors = kept[max(idx - 1, 0) : idx] + kept[idx + 1 : idx + 2]
        expected_energy = min(map(point_energy, neighbors))
        if energy >= expected_energy - 20:
            idx += 1
            continue
        edits.append(
            CurvePostprocessEdit(
                kind="collapsed_scf_point",
                distance=kept[idx]["distance"],
                original_spin=spin_candidate,
                replacement_spin=None,
                original_energy=energy,
                replacement_energy=None,
                expected_energy=expected_energy,
            )
        )
        del kept[idx]
        idx = 0
    return kept, edits


def _lowest_points(
    points_by_spin: Mapping[SpinCandidate, Sequence[CurvePoint]],
) -> dict[tuple[float, str], CurvePoint]:
    """Lowest point of each spin candidate at each distance, rounded to 1e-4 Å to align
    the candidates.
    """
    lowest: dict[tuple[float, str], CurvePoint] = {}
    for candidate, points in points_by_spin.items():
        spin = str(candidate)
        for point in points:
            key = round(point["distance"], 4), spin
            if key not in lowest or point_energy(point) < point_energy(lowest[key]):
                lowest[key] = {**point, "spin_candidate": spin}
    return lowest


def merge_min_energy_curve(
    candidate_points: Mapping[SpinCandidate, Sequence[CurvePoint]],
) -> list[CurvePoint]:
    """Merge spin candidates by taking the lowest-energy point at each distance."""
    merged: dict[float, CurvePoint] = {}
    for (distance, _), point in _lowest_points(candidate_points).items():
        best = merged.get(distance)
        if best is None or point_energy(point) < point_energy(best):
            merged[distance] = point
    return [merged[distance] for distance in sorted(merged)]


def replace_isolated_spin_branch_drops(
    merged_points: Sequence[CurvePoint],
    candidate_points: Mapping[SpinCandidate, Sequence[CurvePoint]],
    min_drop_ev: float,
) -> tuple[list[CurvePoint], list[CurvePostprocessEdit]]:
    """Replace isolated severe downward spin-branch drops with the neighbor spin.

    The adiabatic minimum over many spin candidates can contain one-point SCF branch
    failures: an interior point drops by many eV to a different spin candidate, while
    the curve immediately recovers. These isolated downward spikes are not physical
    smooth PEC behavior. If either neighboring spin branch exists at the same distance
    and is closer to the local linear trend, this function replaces the dropped point
    by the smoothest neighboring-branch point.
    """
    processed = list(merged_points)
    edits: list[CurvePostprocessEdit] = []
    lowest = _lowest_points(candidate_points)

    for idx in range(1, len(processed) - 1):
        left, point, right = processed[idx - 1 : idx + 2]
        spin = point["spin_candidate"]
        neighbor_spins = left["spin_candidate"], right["spin_candidate"]
        energy = point_energy(point)
        expected_energy = _linear_expected_energy(left, point, right)
        # the linear trend between the neighbors never lies below the lower one
        lower_neighbor = min(point_energy(left), point_energy(right))
        if spin in neighbor_spins or energy > lower_neighbor - min_drop_ev:
            continue

        distance = round(point["distance"], 4)
        replacements = [
            lowest[distance, neighbor]
            for neighbor in neighbor_spins
            if (distance, neighbor) in lowest
        ]
        if not replacements:
            continue
        residuals = [
            abs(point_energy(replacement) - expected_energy)
            for replacement in replacements
        ]
        replacement = replacements[residuals.index(min(residuals))]
        if (
            point_energy(replacement) < energy + min_drop_ev
            or min(residuals) >= expected_energy - energy
        ):
            continue

        processed[idx] = {
            **replacement,
            "dropped_spin_candidate": spin,
            "postprocess_reason": "isolated_spin_branch_energy_drop",
        }
        edits.append(
            CurvePostprocessEdit(
                kind="isolated_spin_branch_drop",
                distance=point["distance"],
                original_spin=spin,
                replacement_spin=replacement["spin_candidate"],
                original_energy=energy,
                replacement_energy=point_energy(replacement),
                expected_energy=expected_energy,
            )
        )

    return processed, edits


def remove_isolated_energy_bumps(
    merged_points: Sequence[CurvePoint],
) -> tuple[list[CurvePoint], list[CurvePostprocessEdit]]:
    """Remove isolated upward SCF glitches >= 0.1 eV from otherwise smooth branches."""
    edits: list[CurvePostprocessEdit] = []
    kept = list(merged_points[:1])
    for left, point, right in zip(
        merged_points, merged_points[1:], merged_points[2:], strict=False
    ):
        energy = point_energy(point)
        # the linear trend between the neighbors never exceeds the higher one
        if energy < max(point_energy(left), point_energy(right)) + 0.1:
            kept.append(point)
            continue
        edits.append(
            CurvePostprocessEdit(
                kind="isolated_energy_bump",
                distance=point["distance"],
                original_spin=point["spin_candidate"],
                replacement_spin=None,
                original_energy=energy,
                replacement_energy=None,
                expected_energy=_linear_expected_energy(left, point, right),
            )
        )
    return [*kept, *merged_points[1:][-1:]], edits


def merge_postprocessed_min_energy_curve(
    candidate_points: Mapping[SpinCandidate, Sequence[CurvePoint]],
    *,
    min_drop_ev: float = 3.0,
) -> tuple[list[CurvePoint], list[CurvePostprocessEdit]]:
    """Merge spin candidates of finite points and remove isolated SCF artifacts."""
    # drop variationally collapsed points per candidate first: they'd always win the
    # per-distance min-merge and no neighbor-branch replacement could outbid them
    cleaned: dict[SpinCandidate, list[CurvePoint]] = {}
    collapse_edits: list[CurvePostprocessEdit] = []
    for candidate, points in candidate_points.items():
        cleaned[candidate], edits = drop_collapsed_scf_points(points, str(candidate))
        collapse_edits += edits

    merged = merge_min_energy_curve(cleaned)
    merged, drop_edits = replace_isolated_spin_branch_drops(
        merged, cleaned, min_drop_ev
    )
    merged, bump_edits = remove_isolated_energy_bumps(merged)
    return merged, collapse_edits + drop_edits + bump_edits


def _linear_expected_energy(
    left: CurvePoint, point: CurvePoint, right: CurvePoint
) -> float:
    """Interpolate the local expected energy from immediate neighbors."""
    left_energy = point_energy(left)
    fraction = (point["distance"] - left["distance"]) / (
        right["distance"] - left["distance"]
    )
    return left_energy + fraction * (point_energy(right) - left_energy)
