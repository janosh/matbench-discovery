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

from matbench_discovery import artifact_path, atomic_output_path, today
from matbench_discovery.calculators import (
    CALCULATORS,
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
from matbench_discovery.metrics import diatomics
from matbench_discovery.metrics.diatomics import get_excluded_formula_reasons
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
    if not finite[distances >= diatomics.wall_cutoff(formula)].all():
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
    calculator: Calculator, z_values: Sequence[int], distances: np.ndarray
) -> tuple[DiatomicResults, list[str]]:
    """Predict homonuclear curves, trimming unscored non-finite points.

    Returns the finite curves and the formulas dropped for non-finite scored points
    (NaN/Infinity are not valid JSON and unscored points carry no information).
    """
    symbols = [chemical_symbols[z_value] for z_value in z_values]
    predicted = calc_diatomic_curves(symbols, calculator, distances.tolist())
    trimmed = {
        formula: trim_curve_to_finite(formula, curve)
        for formula, curve in predicted.items()
    }
    curves = {formula: curve for formula, curve in trimmed.items() if curve is not None}
    return curves, [formula for formula in trimmed if formula not in curves]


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
    with gzip.open(json_path, mode="wt") as file:
        # allow_nan=False catches non-finite values that slipped past the trim
        json.dump(results, file, allow_nan=False, default=lambda arr: arr.tolist())
    return results


def main(argv: Sequence[str] | None = None) -> int:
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
    args = parser.parse_args(argv)

    calc_model = resolve_cli_calculator(
        parser,
        args.model,
        list_models=args.list_models,
        task="diatomics",
        write_yaml=args.write_yaml,
    )
    if calc_model is None:
        return 0
    if not 0 < args.min_dist < args.max_dist:
        parser.error("--min-dist and --max-dist must be positive with max > min")
    if args.max_z < 1:
        parser.error("--max-z must be a positive integer")
    if args.write_yaml:
        for dest in ("max_z", "min_dist", "max_dist", "n_points", "checkpoint"):
            if getattr(args, dest) != (default := parser.get_default(dest)):
                flag = f"--{dest.replace('_', '-')}"
                parser.error(f"--write-yaml requires the default {flag} ({default})")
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
        if args.shard_dir and n_shards == 1:
            parser.error("--shard-dir needs --n-shards > 1 or --merge-shards")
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
    artifact_date = today
    if args.merge_shards or n_shards > 1:
        # reuse one prior shard dir (or --shard-dir) so shards from an earlier date can
        # be resumed/merged; the merged artifact inherits that date. Dry runs get their
        # own shard and artifact dirs so a smoke test can never clobber a real run.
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
    model_to_register = model if args.write_yaml else None
    overwrite = model_to_register is not None or args.dry_run
    if n_shards == 1 and not overwrite and os.path.isfile(json_path):
        raise FileExistsError(f"Refusing to overwrite {json_path}")

    shard_metadata: list[dict[str, object]] = []
    if args.merge_shards:
        curves: DiatomicResults = {}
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
            # tolerance: geomspace may round differently on the machine that merges
            if len(shard_distances) != n_points or not np.allclose(
                shard_distances, distances, rtol=1e-12, atol=0
            ):
                parser.error(f"{shard_path} doesn't use the requested distance grid")
            metadata = shard["run_metadata"]
            checkpoint = metadata.get("checkpoint", "unrecorded")
            if args.write_yaml and checkpoint is not None:
                parser.error(
                    "--write-yaml requires shards from the default checkpoint, "
                    f"{shard_path} used {checkpoint}"
                )
            curves.update(shard.get(HOMO_NUCLEAR_KEY, {}))
            shard_metadata.append(metadata)
        # Only YAML-curated exclusions count at merge, never a shard's own claims.
        exclusion_reasons = get_excluded_formula_reasons(calc_model, curves=curves)
        symbols = set(chemical_symbols[1 : max_z + 1]) - diatomics.NON_MP_ELEMENTS
        expected = {f"{symbol}-{symbol}" for symbol in symbols}
        if missing := expected - curves.keys() - exclusion_reasons.keys():
            parser.error(f"Missing curves in shards: {sorted(missing)}")
    else:
        z_values = all_z_values[shard_index::n_shards]
        calculator, runtime = load_calculator(
            calc_model,
            device=args.device,
            dtype=args.dtype,
            checkpoint=args.checkpoint,
            task="diatomics",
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
            curves, invalid_formulas = predict_curves(calculator, z_group, distances)
            n_curves_written += len(curves)
            # steady-state compute: the first file carries the model load
            run_time_sec = round(time.perf_counter() - start_time, 2)
            exclusion_reasons = get_excluded_formula_reasons(
                calc_model, invalid_formulas, curves
            )
            run_metadata = {
                **runtime,
                "run_time_sec": run_time_sec,
                "n_shards": n_shards,
                "checkpoint": args.checkpoint,  # None if default
                # peak memory covers calculator load + sweep so far (one process)
                **memory_peaks(runtime, calculator, succeeded=bool(curves)),
                "completed_at": datetime.now(UTC).isoformat(),
                "excluded_formula_reasons": exclusion_reasons,
            }
            if n_shards == 1:
                shard_metadata.append(run_metadata)
                break
            runtime = {**runtime, **LOAD_ALREADY_CHARGED}
            out_path = f"{shard_dir}/Z{z_group[0]:03d}-diatomics.json.gz"
            # Unsupported pairs can produce empty shards. Never silently replace
            # a successful prediction with a failed retry.
            if not curves and os.path.isfile(out_path):
                with gzip.open(out_path, "rt") as file:
                    if json.load(file)[HOMO_NUCLEAR_KEY]:
                        raise FileExistsError(f"Refusing to empty shard {out_path}")
            with atomic_output_path(out_path) as temporary_path:
                write_results(temporary_path, curves, distances, run_metadata)
            print(f"Wrote {out_path} on {hardware} in {run_time_sec:.1f} s")
        if n_curves_written == 0:
            raise RuntimeError(
                f"{calc_model} wrote 0 diatomic curves for Z={z_values} "
                f"(shard {shard_index + 1}/{n_shards}): every pair failed"
            )
        if n_shards > 1:
            return 0

    # Publish only after scoring and the YAML update both succeed.
    run_metadata = merge_audit_metadata(shard_metadata, strict=True)
    run_metadata["excluded_formula_reasons"] = exclusion_reasons
    mean_metrics = None
    with atomic_output_path(json_path, overwrite=overwrite) as temporary_path:
        results = write_results(temporary_path, curves, distances, run_metadata)
        if model_to_register is not None:
            scored = diatomics.score_predictions(
                model_to_register, results, excluded_formula_reasons=exclusion_reasons
            )
            mean_metrics = diatomics.write_metrics_to_yaml(
                model_to_register,
                **scored,
                pred_file_path=json_path,
                replace_author_reported=args.replace_author_reported,
            )
    if mean_metrics is not None:
        print(f"\n{calc_model} mean diatomic metrics:")
        for key, val in mean_metrics.items():
            print(f"  {key}: {val}")
    print(f"Wrote {len(curves)}/{max_z} diatomic curves to {json_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
