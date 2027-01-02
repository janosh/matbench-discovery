"""Recompute the scores a branch adds or changes from the files they came from and fail
if a declared number is wrong. CI runs this on every PR against its base commit.

Discovery, phonons, MD and diatomics are rescored in full. Matching every relaxed
structure to DFT takes ~20 CPU minutes, so geo-opt scores are recomputed from the
model's analysis Parquet, and N_SAMPLED random rows of that from the structures.
Undeclared scores are fine: ingestion computes them. Declared ones that the files don't
yield fail.

Example usage:
    uv run --with-editable . scripts/evals/check_scores.py origin/main
"""

import argparse
import gzip
import json
import os
import random
import re
import subprocess
from collections.abc import Callable, Mapping, Sequence
from numbers import Integral, Real
from typing import Any

import numpy as np
from pymatgen.core import Structure

from matbench_discovery import ROOT, artifact_path, symmetry, wbm_symmetry
from matbench_discovery.cli import evaluate_models
from matbench_discovery.enums import Key, Model
from matbench_discovery.metrics.diatomics import diatomic_metric_means
from matbench_discovery.metrics.geo_opt import calc_geo_opt_metrics
from matbench_discovery.model_yaml import (
    file_ref_name,
    file_ref_url,
    round_trip_yaml,
    symprec_key,
)
from matbench_discovery.remote.download import resolve_verified_file
from matbench_discovery.symmetry_files import SYMPRECS, read_symmetry_file
from scripts.evals import diatomics, discovery, md, phonons
from scripts.evals.geo_opt import load_dft_structs

N_SAMPLED = 2_000  # relaxed structures compared to their rows in the analysis file
# a few structures sit on a symmetry tolerance, where platforms may disagree
MAX_SAMPLE_MISMATCH = 0.002
MAX_MODELS = 8  # per task, keeps CI fast if a PR rescores the whole roster
# keys of a metrics section, besides file references, that aren't scores
METADATA = {
    "analysis_input_md5",
    "cost",
    "excluded_formula_reasons",
    "format_version",
    "harmonic",
    "reason",
    "reproducibility",
    "status",
}
MATERIAL_ID = re.compile(rb'"material_id": ?"([^"]+)"')


def score_phonons(model: Model) -> dict[str, dict[str, float]]:
    """Kappa metrics under their YAML keys."""
    scores = phonons.score(model)
    renamed = {"srme": "κ_SRME", "sre": "κ_SRE", "srd": "κ_SRD"}
    renamed["failure_rate"] = "κ_failure_rate"
    return {"kappa_103": {renamed.get(key, key): val for key, val in scores.items()}}


def score_geo_opt(model: Model) -> dict[str, Any]:
    """Score the registered analysis file after checking a random sample of its rows
    against the relaxed structures. Returns no scores if there is no analysis file.
    """
    section = model.metrics["geo_opt"]
    references = wbm_symmetry.load_reference()
    analyses = {}
    for symprec in SYMPRECS:
        ref = (section.get(symprec_key(symprec)) or {}).get("analysis_file") or {}
        if (name := file_ref_name(ref)) is None:
            return {}
        path = resolve_verified_file(
            artifact_path(name), url=file_ref_url(ref), label=name, md5=ref.get("md5")
        )
        analyses[symprec] = read_symmetry_file(path, symprec)

    ids = set(analyses[SYMPRECS[0]].index)
    # unseeded, so that no one can know which rows will be looked at
    sampled = set(random.sample(sorted(ids), min(N_SAMPLED, len(ids))))
    if (geo_opt_path := model.geo_opt_path) is None:
        raise ValueError(f"{model.name} declares no geo_opt pred_file")
    structs: dict[str, Structure] = {}
    found = set()
    with gzip.open(geo_opt_path, mode="rb") as file:
        for line in file:  # decoding only the sampled lines is 50x faster
            if match := MATERIAL_ID.search(line):
                found.add(mat_id := match[1].decode())
                if mat_id in sampled:
                    structs[mat_id] = Structure.from_dict(json.loads(line)["structure"])
    if diff := sorted(ids ^ found):
        raise ValueError(
            f"analysis_file and pred_file have different materials: {len(diff)} are in "
            f"only one of them, e.g. {diff[:5]}"
        )
    distances = symmetry.structure_distances(structs, load_dft_structs(sampled))

    off: set[str] = set()
    for symprec, analysis in analyses.items():
        recomputed = symmetry.pred_vs_ref_struct_symmetry(
            symmetry.analyze_symmetry(structs, symprec=symprec),
            references[symprec],
            distances,
        )
        declared = analysis.loc[recomputed.index]
        # RMSDs are normalized by (volume / site)^(1/3) and count up to 0.05
        for key, atol in (
            (Key.structure_rmsd_vs_dft, 1e-6),
            (Key.spg_num_diff, 0),
            (Key.n_sym_ops_diff, 0),
        ):
            pair = (
                frame[key].to_numpy(float, na_value=np.nan)
                for frame in (declared, recomputed)
            )
            same = np.isclose(*pair, rtol=0, atol=atol, equal_nan=True)
            off.update(recomputed.index[~same])
    print(f"\t{len(off)} of {len(sampled)} sampled structures differ")
    if len(off) > MAX_SAMPLE_MISMATCH * len(sampled):
        raise ValueError(
            f"analysis_file disagrees with the relaxed structures of {len(off)} out of "
            f"{len(sampled)} sampled materials, e.g. {sorted(off)[:5]}"
        )

    scores = {
        symprec: calc_geo_opt_metrics(analysis, references[symprec])
        for symprec, analysis in analyses.items()
    }
    return {
        str(Key.rmsd_auc): scores[SYMPRECS[0]][Key.rmsd_auc],
        **{symprec_key(symprec): row for symprec, row in scores.items()},
    }


def score_diatomics(model: Model) -> dict[str, object]:
    """Mean diatomic metrics and the coverage of the vibrational frequency fits."""
    scores = diatomics.score(model)
    return {
        **diatomic_metric_means(scores["metrics"]),
        "pbe_vib_freq_coverage": scores["vib_freq_coverage"],
    }


SCORERS: dict[str, Callable[[Model], Mapping[Any, Any]]] = {
    "discovery": discovery.score,
    "geo_opt": score_geo_opt,
    "phonons": score_phonons,
    "md": md.score,
    "diatomics": score_diatomics,
}


def find_mismatches(
    declared: Mapping[str, Any], scores: Mapping[Any, Any], atol: float
) -> list[str]:
    """Declared scores that the files don't yield, or that are neither within atol of
    the recomputed score nor equal to it at 4 significant digits. Counts must be equal.
    """
    scores = {str(key): score for key, score in scores.items()}
    found = []
    for key, value in declared.items():
        score = scores.get(key)
        # equality covers counts, lists and nulls without a score
        if key in METADATA or key.endswith("_file") or value == score:
            continue
        if key not in scores:
            found.append(f"{key} can't be recomputed from the submitted files")
        elif isinstance(value, Mapping) and isinstance(score, Mapping):
            nested = find_mismatches(value, score, atol)
            found += [f"{key}.{mismatch}" for mismatch in nested]
        elif not (isinstance(value, Real | None) and isinstance(score, Real)):
            found.append(f"{key} is {score}, not {value}")
        elif isinstance(score, Integral) or not (
            float(f"{score:.4g}") == value
            or np.isclose(
                np.nan if value is None else value,
                score,
                rtol=0,
                atol=atol,
                equal_nan=True,
            )
        ):
            found.append(f"{key} is {score:.5g}, not {value}")
    return found


def changed_tasks(base: str) -> dict[Model, list[str]]:
    """Submitted tasks whose metrics section differs from the base commit's."""

    def git(*args: str) -> subprocess.CompletedProcess[str]:
        cmd = ("git", *args)
        return subprocess.run(
            cmd,
            capture_output=True,
            encoding="utf-8",
            cwd=ROOT,
            check=args[0] == "diff",
        )

    diff = git("diff", "--name-only", base, "--", "*.yml").stdout.splitlines()
    paths = {os.path.normpath(f"{ROOT}/{path}"): path for path in diff}
    changed = {}
    for model in Model:
        if (path := paths.get(os.path.normpath(model.yaml_path))) is None:
            continue
        # empty for a new file
        old = round_trip_yaml.load(git("show", f"{base}:{path}").stdout) or {}
        tasks = [
            task
            for task in SCORERS
            if (section := model.metrics.get(task))
            and section.keys() - {"reason", "status"}  # partial sections have scores
            and section != (old.get("metrics") or {}).get(task)
        ]
        if tasks:
            changed[model] = tasks
    return changed


def main(raw_args: Sequence[str] | None = None) -> int:
    """Check every changed task, of up to MAX_MODELS models each."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("base", help="Commit to compare model YAMLs to")
    changed = changed_tasks(parser.parse_args(raw_args).base)

    exit_code = 0
    for task, scorer in SCORERS.items():

        def check_one(
            model: Model, task: str = task, scorer: Callable[..., Any] = scorer
        ) -> str | None:
            atol = 5.1e-4 if task == "discovery" else 5.1e-5  # as the evals round
            scores = scorer(model)
            if found := find_mismatches(model.metrics[task], scores, atol):
                raise ValueError(f"wrong metrics.{task}: {'; '.join(found)}")
            return None if scores else "no scores and no analysis_file yet"

        models = [model for model, tasks in changed.items() if task in tasks]
        if len(models) > MAX_MODELS:
            print(f"\nChecking a random {MAX_MODELS} of {len(models)} changed models")
            models = random.sample(models, MAX_MODELS)
        exit_code |= evaluate_models(task, models, check_one)
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
