"""Unified diatomic pair-repulsion curve runner for all MLIP models.

Every model registered in matbench_discovery.calculators runs through this one script,
the same registry that powers ``scripts/run_md.py``. Model dependency trees conflict, so
the script relaunches itself in the model's own ``uv run --with`` environment
(--print-cmd prints that command instead). Usage:

    # smoke-test a model end-to-end in seconds before committing to the full sweep
    uv run scripts/run_diatomics.py --model orb_v3 --dry-run

    # full homonuclear sweep (H-U) + metrics written to the model YAML
    uv run scripts/run_diatomics.py --model orb_v3 --write-yaml

    # in a Slurm array (--array=0-7), each task predicts every n-th element into
    # per-element shard files, then one job merges the shards and writes the YAML
    uv run scripts/run_diatomics.py --model orb_v3 --n-shards 8 \
        --shard-index $SLURM_ARRAY_TASK_ID
    uv run scripts/run_diatomics.py --model orb_v3 --merge-shards --write-yaml
"""

# /// script
# requires-python = ">=3.14"
# dependencies = ["ase>=3.29", "numpy", "pandas", "scipy", "tqdm", "matbench-discovery"]
#
# [tool.uv.sources]
# matbench-discovery = { path = "../", editable = true }
# ///

import argparse
import gzip
import json
import os
import time
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from glob import glob

import numpy as np
from ase.calculators.calculator import Calculator
from ase.data import chemical_symbols

from matbench_discovery import artifact_path, today
from matbench_discovery.calculators import (
    CALCULATORS,
    CalcModel,
    load_calculator,
    resolve_cli_calculator,
)
from matbench_discovery.cost import LOAD_ALREADY_CHARGED, merge_audit_metadata
from matbench_discovery.diatomics import (
    HOMO_NUCLEAR_KEY,
    CurveDict,
    DiatomicResults,
    calc_diatomic_curves,
)
from matbench_discovery.metrics.diatomics import DIATOMIC_WALL_R_MIN_FACTOR, eval_window
from matbench_discovery.metrics.diatomics.exclusions import (
    get_excluded_formula_reasons,
    is_non_mp_formula,
)
from matbench_discovery.model_yaml import artifact_date_from_prefix, artifact_filename
from matbench_discovery.runners import (
    add_common_runner_args,
    add_shard_args,
    isolated_run_args,
    resolve_sharded_prefix,
    run_isolated,
    validate_sharded_write_args,
)
from matbench_discovery.runs import memory_peaks, shard_selection


def trim_curve_to_finite(formula: str, curve: CurveDict) -> CurveDict | None:
    """Trim unscored non-finite points or reject a curve with scored ones.

    JSON cannot store NaN/Infinity. The scored range is 0.8x covalent radius, where DFT
    curves start, to the largest distance, where PBE errors align the curves; a
    non-finite value within it returns None so the curve is recorded as excluded. Below
    it, the curve is cut at the outermost non-finite point, where the wall metric ends.
    """
    energies = np.asarray(curve["energies"], dtype=float)
    forces = np.asarray(curve["forces"], dtype=float)
    if energies.size == 0 or forces.size == 0:
        return None
    distances = np.asarray(curve["distances"], dtype=float)
    finite = np.isfinite(energies) & np.isfinite(forces).all(axis=(1, 2))
    r_min, _ = eval_window(
        formula, distances.max(), r_min_factor=DIATOMIC_WALL_R_MIN_FACTOR
    )
    if not finite[distances >= r_min - 1e-12].all():
        return None
    if finite.all():
        return curve
    kept = distances > distances[~finite].max()
    return {
        "distances": distances[kept].tolist(),
        "energies": energies[kept].tolist(),
        "forces": forces[kept].tolist(),
    }


def predict_curves(
    calculator: Calculator,
    model: CalcModel,
    z_values: Sequence[int],
    distances: np.ndarray,
) -> tuple[DiatomicResults, list[str]]:
    """Predict homonuclear curves, trimming unscored non-finite points.

    Returns the finite curves and the formulas dropped for non-finite scored points
    (NaN/Infinity are not valid JSON and unscored points carry no information).
    """
    curves: DiatomicResults = {}
    calc_diatomic_curves(
        pairs=[(z_value, z_value) for z_value in z_values],
        calculator=calculator,
        model_name=str(model),
        distances=distances,
        results=curves,
    )
    invalid_formulas = []
    for formula in list(curves):
        trimmed = trim_curve_to_finite(formula, curves[formula])
        if trimmed is None:
            invalid_formulas.append(formula)
            del curves[formula]
        else:
            curves[formula] = trimmed
    return curves, invalid_formulas


def write_results(
    json_path: str,
    curves: DiatomicResults,
    distances: np.ndarray,
    run_metadata: Mapping[str, object],
) -> dict[str, object]:
    """Write curves + run provenance in the schema DiatomicCurves.from_dict reads."""
    results: dict[str, object] = {
        HOMO_NUCLEAR_KEY: curves,
        "hetero-nuclear": {},
        "distances": distances.tolist(),
        # provenance (hardware, run time, exclusions) so shards can be aggregated later
        "run_metadata": dict(run_metadata),
    }
    os.makedirs(os.path.dirname(json_path), exist_ok=True)
    with gzip.open(json_path, mode="wt") as file:
        # allow_nan=False catches non-finite values that slipped past the trim
        json.dump(results, file, allow_nan=False, default=lambda arr: arr.tolist())
    return results


def main() -> int:
    """Parse args and run (or dry-run) the diatomic curve sweep for one model."""
    parser = add_common_runner_args(
        argparse.ArgumentParser(description=__doc__),
        dry_run_help="Smoke test: a few elements at a few distances",
    )
    add_shard_args(
        parser,
        merge_shards_help="Merge per-element shard files into the final artifact",
        write_yaml_help="Compute + write metrics to model YAML (unsharded runs or "
        "--merge-shards)",
    )
    parser.add_argument(
        "--max-z",
        type=int,
        default=92,
        help="Max atomic number for homonuclear pairs (default 92 = U)",
    )
    parser.add_argument(
        "--min-dist", type=float, default=0.1, help="Min separation in Å"
    )
    parser.add_argument(
        "--max-dist", type=float, default=6.0, help="Max separation in Å"
    )
    parser.add_argument(
        "--n-points", type=int, default=119, help="Number of log-spaced distances"
    )
    parser.add_argument(
        "--checkpoint",
        help="Override the model checkpoint/artifact for supported calculators",
    )
    args = parser.parse_args()

    calc_model = resolve_cli_calculator(
        parser, args.model, list_models=args.list_models, task="diatomics"
    )
    if calc_model is None:
        return 0
    if args.min_dist <= 0 or args.max_dist <= 0 or args.max_dist <= args.min_dist:
        parser.error("--min-dist and --max-dist must be positive with max > min")
    if args.max_z < 1:
        parser.error("--max-z must be a positive integer")
    if args.write_yaml and args.max_z != 92:
        parser.error("--write-yaml requires --max-z 92")
    if args.n_points < 2:
        parser.error("--n-points must be >= 2 (a curve needs at least 2 points)")
    # an unsharded run writes the final artifact, so it may --write-yaml unmerged
    validate_sharded_write_args(parser, args, write_requires_merge=False)

    run_args = isolated_run_args(
        args,
        calc_model,
        {
            "dtype": args.dtype,
            "device": args.device,
            "min-dist": args.min_dist,
            "max-dist": args.max_dist,
            "n-points": args.n_points,
            "max-z": args.max_z,
            "out-dir": args.out_dir,
            "shard-dir": args.shard_dir,
            "n-shards": args.n_shards,
            "shard-index": args.shard_index,
            "checkpoint": args.checkpoint,
        },
        ("dry-run", "merge-shards", "write-yaml", "replace-author-reported"),
    )
    command = CALCULATORS[calc_model].uv_run_cmd("scripts/run_diatomics.py", *run_args)
    if (code := run_isolated(command, print_only=args.print_cmd)) is not None:
        return code

    # the submission Model (None for the emt debug calculator, which has no YAML); its
    # per-model artifact dir is e.g. mace_mpa_0 -> models/mace/mace-mpa-0
    model = None if calc_model == "emt" else calc_model
    model_dir = model.artifact_dir if model else f"models/{calc_model}"
    out_dir = args.out_dir or artifact_path(model_dir)

    max_z = 3 if args.dry_run else args.max_z
    all_z_values = list(range(1, max_z + 1))
    n_shards, shard_index = 1, 0
    if not args.merge_shards:
        try:
            n_shards, shard_index = shard_selection(args.n_shards, args.shard_index)
        except ValueError as exc:
            parser.error(str(exc))
        if n_shards > max_z:
            parser.error(f"--n-shards ({n_shards}) cannot exceed {max_z=}")
        if args.write_yaml and n_shards > 1:
            parser.error(
                "--write-yaml is only supported by unsharded runs or "
                "the --merge-shards task"
            )
    n_points = 10 if args.dry_run else args.n_points
    # geometric spacing densifies the short-range repulsive wall, where unphysical
    # wiggles and discontinuities are most diagnostic (matches the MACE-MP convention)
    distances = np.geomspace(args.min_dist, args.max_dist, n_points)
    # reuse one prior shard dir (or --shard-dir) so shards from an earlier date can be
    # resumed/merged; the merged artifact inherits that date. Dry runs get their own
    # shard and artifact dirs so a smoke test can never clobber a real run.
    dry_suffix = "-dry-run" if args.dry_run else ""
    try:
        shard_dir, artifact_prefix = resolve_sharded_prefix(
            default_prefix=f"{out_dir}/{today}-diatomics{dry_suffix}",
            prior_shard_pattern=f"{out_dir}/*-diatomics{dry_suffix}-shards",
            task="diatomics",
            shard_dir=args.shard_dir,
        )
    except ValueError as exc:
        parser.error(str(exc))
    artifact_date = artifact_date_from_prefix(artifact_prefix, fallback=today)
    artifact_dir = f"{out_dir}/dry-run" if args.dry_run else out_dir
    json_path = f"{artifact_dir}/{artifact_filename(artifact_date, 'diatomics')}"

    if args.merge_shards:
        curves: DiatomicResults = {}
        shard_metadatas: list[dict[str, object]] = []
        # Normalize both sides because glob returns OS-native separators on Windows.
        expected_paths = [
            os.path.normpath(f"{shard_dir}/Z{z_value:03d}-diatomics.json.gz")
            for z_value in all_z_values
        ]
        shard_paths = sorted(
            map(os.path.normpath, glob(f"{shard_dir}/Z*-diatomics.json.gz"))
        )
        if shard_paths != expected_paths:
            parser.error(f"Expected shard files {expected_paths}, got {shard_paths}")
        for shard_path in shard_paths:
            with gzip.open(shard_path, mode="rt") as file:
                shard = json.load(file)
            shard_distances = shard["distances"]
            if shard_path == shard_paths[0]:
                distances = np.asarray(shard_distances)
            elif shard_distances != distances.tolist():
                parser.error(f"Inconsistent distances in {shard_path}")
            curves.update(shard.get(HOMO_NUCLEAR_KEY, {}))
            shard_metadatas.append(shard.get("run_metadata", {}))
        expected_formulas = {
            f"{chemical_symbols[z_value]}-{chemical_symbols[z_value]}"
            for z_value in all_z_values
        }
        missing_formulas = {
            formula
            for formula in expected_formulas - set(curves)
            # metrics skip non-MP elements, so models may omit their curves
            if not is_non_mp_formula(formula)
        }
        # deliberately no run-discovered invalid_formulas here (unlike the single-run
        # branch below): a shard's self-reported exclusions must not leak into the
        # merged output, so missing curves are only accepted once curated in the YAML
        exclusion_reasons = get_excluded_formula_reasons(calc_model)
        if unexpected_missing := missing_formulas - set(exclusion_reasons):
            parser.error(f"Missing curves in shards: {sorted(unexpected_missing)}")
        if not curves:
            parser.error(f"{calc_model}: shards in {shard_dir} hold 0 diatomic curves")
        # all-or-nothing cost provenance: mixed GPUs or any shard missing a field
        # drops it rather than reporting a partial sum or one shard's label
        run_metadata = merge_audit_metadata(shard_metadatas, strict=True)
        run_metadata["excluded_formula_reasons"] = exclusion_reasons
        results = write_results(json_path, curves, distances, run_metadata)
        print(f"Merged {len(curves)}/{max_z} diatomic curves into {json_path}")
    else:
        z_values = all_z_values[shard_index::n_shards]
        calculator, runtime = load_calculator(
            calc_model, device=args.device, dtype=args.dtype, checkpoint=args.checkpoint
        )
        hardware = runtime["hardware"]
        print(
            f"\nPredicting {len(z_values)} diatomic curves for {calc_model} on "
            f"{hardware} (shard {shard_index + 1}/{n_shards})"
        )
        # sharded runs write one resumable file per element (what --merge-shards
        # expects); an unsharded run predicts every element into the final artifact
        z_groups = [[z_value] for z_value in z_values] if n_shards > 1 else [z_values]
        n_curves_written = 0
        for z_group in z_groups:
            start_time = time.perf_counter()
            curves, invalid_formulas = predict_curves(
                calculator, calc_model, z_group, distances
            )
            if n_shards == 1 and not curves:  # never write an empty final artifact
                break
            n_curves_written += len(curves)
            # steady-state compute: the first file carries the model load
            run_time_sec = round(time.perf_counter() - start_time, 2)
            exclusion_reasons = get_excluded_formula_reasons(
                calc_model, invalid_formulas
            )
            run_metadata = {
                **runtime,
                "run_time_sec": run_time_sec,
                "n_shards": n_shards,
                # peak memory covers calculator load + sweep so far (one process)
                **memory_peaks(runtime, calculator, succeeded=bool(curves)),
                "completed_at": datetime.now(UTC).isoformat(),
                "excluded_formula_reasons": exclusion_reasons,
            }
            runtime = {**runtime, **LOAD_ALREADY_CHARGED}
            if n_shards > 1:
                out_path = f"{shard_dir}/Z{z_group[0]:03d}-diatomics.json.gz"
            else:  # final artifact: same merged run_metadata form as --merge-shards
                out_path = json_path
                run_metadata = merge_audit_metadata([run_metadata], strict=True)
                run_metadata["excluded_formula_reasons"] = exclusion_reasons
            results = write_results(out_path, curves, distances, run_metadata)
            print(
                f"Wrote {len(curves)}/{len(z_group)} diatomic curves to {out_path} "
                f"on {hardware} in {run_time_sec:.1f} s"
            )
        # one element file may legitimately be empty (unsupported element), a whole
        # task without any curve (e.g. an env/package incompatibility) failed
        if n_curves_written == 0:
            raise RuntimeError(
                f"{calc_model} wrote 0 diatomic curves for Z={z_values} "
                f"(shard {shard_index + 1}/{n_shards}): every pair failed"
            )

    if args.write_yaml:
        if model is None:  # debug models like emt have no YAML to write to
            print(f"Skipping metrics.diatomics write: {calc_model!r} is not a Model")
            return 0
        from matbench_discovery.metrics import diatomics

        ref_curves = diatomics.load_dft_reference_curves("PBE")
        pred_curves = diatomics.DiatomicCurves.from_dict(results)
        metrics = diatomics.score_diatomic_curves(
            calc_model,
            ref_curves,
            pred_curves,
            excluded_formula_reasons=exclusion_reasons,
        )
        mean_metrics = diatomics.write_metrics_to_yaml(
            model,
            metrics,
            pred_file_path=json_path,
            run_metadata=run_metadata,
            replace_author_reported=args.replace_author_reported,
            vib_freq_coverage=diatomics.calc_vib_freq_coverage(
                ref_curves, pred_curves, metrics
            ),
        )
        print(f"\n{calc_model} mean diatomic metrics:")
        for key, val in mean_metrics.items():
            print(f"  {key}: {val}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
