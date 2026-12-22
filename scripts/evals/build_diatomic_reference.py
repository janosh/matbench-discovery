"""Build the bundled DFT diatomic reference from spin-candidate DFT curves."""

import argparse
import json
import math
import os
from collections import Counter
from dataclasses import asdict
from typing import Any

from matbench_discovery import ROOT
from matbench_discovery.metrics.diatomics.reference import (
    count_dissociation_tail_jumps,
    count_magmom_discontinuities,
    finite_energy_points,
    merge_min_energy_curve,
    merge_postprocessed_min_energy_curve,
    point_energy,
)
from matbench_discovery.site_payloads import write_json_gz

FUNC_LABEL = {"pbe": "PBE", "r2scan": "r2SCAN"}
MIN_COMPLETE_POINTS = 45


def has_finite_forces(forces: object) -> bool:
    """Return whether forces are two finite Cartesian 3-vectors."""
    if not isinstance(forces, list) or len(forces) != 2:
        return False
    return all(
        isinstance(atom, list)
        and len(atom) == 3
        and all(
            isinstance(component, int | float) and math.isfinite(component)
            for component in atom
        )
        for atom in forces
    )


def finite_magmoms(magmoms: object) -> list[float] | None:
    """Return two finite site moments, or None when the block is missing/malformed."""
    if (
        not isinstance(magmoms, list)
        or len(magmoms) != 2
        or not all(
            isinstance(moment, int | float) and math.isfinite(moment)
            for moment in magmoms
        )
    ):
        return None
    return [float(moment) for moment in magmoms]


def load_candidate_points(
    src_dir: str, symbol: str, xc: str, candidate: int | str
) -> list[dict[str, Any]]:
    """Load one candidate curve's finite-energy and finite-force points."""
    suffix = "0afm" if candidate == "afm" else candidate
    path = f"{src_dir}/{symbol}_{xc}_n{suffix}/curve.json"
    if not os.path.isfile(path):
        return []
    with open(path, encoding="utf-8") as file:
        points = json.load(file).get("points", [])

    finite_points: list[dict[str, Any]] = []
    for point in finite_energy_points(points):  # copies, so cleaning is safe
        if not has_finite_forces(point.get("forces")):
            continue
        if "magmoms" in point:
            point["magmoms"] = finite_magmoms(point["magmoms"])
        finite_points.append(point)
    return finite_points


def serializable_curve(points: list[dict[str, Any]]) -> dict[str, list[Any]]:
    """Convert merged curve points to the bundled reference JSON schema.

    Besides distances/energies/forces, each point carries its site-projected magnetic
    moments (LORBIT=11, eV-scale spin-state hops show up as magmom discontinuities)
    and the winning spin candidate ("<NUPDOWN>" or "afm") so spin-aware MLIPs can be
    compared against the reference spin state directly (suggested by Andrew Rosen).
    """
    return {
        "distances": [round(point["distance"], 6) for point in points],
        "energies": [round(point["energies"][-1], 6) for point in points],
        "forces": [
            [[round(comp, 6) for comp in atom] for atom in point["forces"]]
            for point in points
        ],
        "magmoms": [
            [round(moment, 3) for moment in moments]
            if (moments := point.get("magmoms"))
            else None
            for point in points
        ],
        "spin_candidates": [point["spin_candidate"] for point in points],
    }


def build_reference(
    *,
    src_dir: str,
    candidate_map_path: str,
    out_path: str,
    merged_dir: str | None = None,
    min_drop_ev: float = 3.0,
    postprocess: bool = True,
    allow_incomplete: bool = False,
) -> dict[str, Counter[str]]:
    """Build and write the reference file, returning summary counts.

    Raises:
        ValueError: If any spin candidate is incomplete and allow_incomplete is False.
    """
    with open(candidate_map_path, encoding="utf-8") as file:
        candidate_map = json.load(file)  # element: spin candidates

    refs: dict[str, dict[str, dict[str, list[Any]]]] = {
        label: {} for label in FUNC_LABEL.values()
    }
    summary: dict[str, Counter[str]] = {
        "merged": Counter(),
        "skipped": Counter(),
        "short_candidate_pairs": Counter(),
        "tail_jump_pairs": Counter(),
        "magmom_jump_pairs": Counter(),
        "postprocess_edits": Counter(),
    }
    quality_rows: list[dict[str, object]] = []
    for symbol, candidates in candidate_map.items():
        for xc, label in FUNC_LABEL.items():
            candidate_points = {
                candidate: load_candidate_points(src_dir, symbol, xc, candidate)
                for candidate in candidates
            }
            short_candidates = {
                candidate: len(points)
                for candidate, points in candidate_points.items()
                if len(points) < MIN_COMPLETE_POINTS
            }
            if postprocess:
                merged_points, edits = merge_postprocessed_min_energy_curve(
                    candidate_points, min_drop_ev=min_drop_ev
                )
            else:
                merged_points = merge_min_energy_curve(candidate_points)
                edits = []
            quality: dict[str, object] = {
                "symbol": symbol,
                "xc": xc,
                "merged_points": len(merged_points),
                "short_candidates": short_candidates,
            }
            if len(merged_points) < 2:
                # record dropped pairs so one vanishing between rebuilds (e.g. all
                # candidate curves missing/corrupt) stays visible in the reports
                summary["skipped"][label] += 1
                quality_rows.append(quality | {"skipped": True})
                continue

            refs[label][f"{symbol}-{symbol}"] = serializable_curve(merged_points)
            summary["merged"][label] += 1
            summary["postprocess_edits"][label] += len(edits)
            tail_jumps = count_dissociation_tail_jumps(
                [point_energy(point) for point in merged_points]
            )
            magmom_jumps = count_magmom_discontinuities(
                [point.get("magmoms") for point in merged_points]
            )
            summary["tail_jump_pairs"][label] += bool(tail_jumps)
            summary["magmom_jump_pairs"][label] += bool(magmom_jumps)
            summary["short_candidate_pairs"][label] += bool(short_candidates)
            if short_candidates or tail_jumps or magmom_jumps:
                quality_rows.append(
                    quality | {"tail_jumps": tail_jumps, "magmom_jumps": magmom_jumps}
                )
            if merged_dir:
                curve = {
                    "element": symbol,
                    "functional": xc,
                    "points": merged_points,
                    "postprocess": {"postprocess_edits": list(map(asdict, edits))},
                }
                os.makedirs(f"{merged_dir}/{symbol}_{xc}", exist_ok=True)
                curve_path = f"{merged_dir}/{symbol}_{xc}/curve.json"
                with open(curve_path, "w", encoding="utf-8") as file:
                    json.dump(curve, file)

    if merged_dir:
        os.makedirs(merged_dir, exist_ok=True)
        with open(
            f"{merged_dir}/reference-quality.json", "w", encoding="utf-8"
        ) as file:
            json.dump(quality_rows, file, indent=2)
    if not allow_incomplete and (
        summary["skipped"].total() or summary["short_candidate_pairs"].total()
    ):
        raise ValueError(
            "Refusing to write incomplete DFT reference: "
            f"skipped={dict(summary['skipped'])}, "
            f"short_candidates={dict(summary['short_candidate_pairs'])}"
        )

    write_json_gz(out_path, refs)  # mtime=0, no filename: byte-reproducible
    return summary


def main() -> None:
    """Parse CLI arguments and build the DFT diatomic reference."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--src-dir", default=f"{ROOT}/tmp/diatomics-candidates")
    parser.add_argument("--candidate-map", default=f"{ROOT}/tmp/adiabatic_cands.json")
    parser.add_argument(
        "--out-path", default=f"{ROOT}/site/src/lib/diatomics-dft.json.gz"
    )
    parser.add_argument("--merged-dir", default=f"{ROOT}/tmp/diatomics-merged")
    parser.add_argument("--min-drop-ev", type=float, default=3.0)
    parser.add_argument("--no-postprocess", action="store_true")
    parser.add_argument(
        "--allow-incomplete",
        action="store_true",
        help="Write an incomplete reference instead of failing (diagnostics only)",
    )
    args = parser.parse_args()

    summary = build_reference(
        src_dir=args.src_dir,
        candidate_map_path=args.candidate_map,
        out_path=args.out_path,
        merged_dir=args.merged_dir,
        min_drop_ev=args.min_drop_ev,
        postprocess=not args.no_postprocess,
        allow_incomplete=args.allow_incomplete,
    )
    size_kb = os.path.getsize(args.out_path) / 1024
    print(f"wrote {args.out_path} ({size_kb:.0f} KB)")
    print({metric: dict(counts) for metric, counts in summary.items()})


if __name__ == "__main__":
    main()
