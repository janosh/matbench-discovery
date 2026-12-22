"""Functions to calculate and save geometry optimization metrics."""

import os
from typing import Any, Final

import numpy as np
import pandas as pd

from matbench_discovery import artifact_name, file_digest
from matbench_discovery.enums import Key, Model
from matbench_discovery.model_yaml import (
    commented_map_with_units,
    make_file_ref,
    merge_file_ref,
    symprec_key,
    update_yaml_file,
)
from matbench_discovery.symmetry_files import SYMPRECS

# normalized RMSD at and beyond which a structure scores 0 in rmsd_auc
RMSD_AUC_CUTOFF: Final = 0.05


def rmsd_auc(
    rmsds: pd.Series, ref_ids: pd.Index, cutoff: float = RMSD_AUC_CUTOFF
) -> float:
    """Normalized area under the RMSD CDF on [0, cutoff] over all reference structures.

    The integral of the empirical CDF F over [0, c] equals mean(max(c - rmsd, 0)), so
    this is mean(max(1 - rmsd / cutoff, 0)), exact and independent of how a plotted CDF
    is sampled. Every reference structure counts: a missing prediction or a structure
    the matcher could not pair with its DFT counterpart scores 0, the same as one at
    or beyond the cutoff. Predictions for IDs outside ref_ids are not part of the
    test set and are ignored. 1 means every structure's atomic positions match DFT
    exactly. RMSD is blind to lattice strain the matcher accepts (ltol 0.2, angle_tol
    5 degrees): such a cell scores as if it matched DFT's.

    Raises:
        ValueError: On an empty or duplicated test set, duplicate prediction IDs, no
            test-set ID with an RMSD (e.g. a frame without its material_id index),
            non-float RMSDs, or negative RMSDs.
    """
    if len(ref_ids) == 0:
        raise ValueError("rmsd_auc needs at least one reference structure")
    for label, ids in (("ref_ids", ref_ids), ("rmsds.index", rmsds.index)):
        if dupes := ids[ids.duplicated()].unique().tolist():
            raise ValueError(f"duplicate {label} {dupes[:5]}")
    if not pd.api.types.is_float_dtype(rmsds.dtype):
        raise ValueError(f"RMSDs must be floats (NaN = unmatched), got {rmsds.dtype}")
    rmsd = rmsds.reindex(ref_ids).to_numpy(float)
    if np.isnan(rmsd).all():
        raise ValueError(
            f"no reference ID has an RMSD: {rmsds.index[:3].tolist()} vs "
            f"{ref_ids[:3].tolist()}"
        )
    if (rmsd < 0).any():  # NaN compares False
        raise ValueError(f"negative RMSDs: {rmsd[rmsd < 0][:5].tolist()}")
    scores = np.clip(1 - rmsd / cutoff, 0, None)
    return float(np.nan_to_num(scores, nan=0.0).mean())


def write_metrics_to_yaml(
    model: Model,
    metrics_by_symprec: dict[float, dict[str, float]],
    analysis_path: str,
    *,
    analysis_input_md5: str,
    regenerated: bool = False,
) -> dict[str, Any]:
    """Update both precisions and the task-level RMSD score in one locked write.

    Retain the registered references for unchanged cached analyses. Newly generated
    results share a file and register its new checksum without any old URL.
    """
    if set(metrics_by_symprec) != set(SYMPRECS):
        raise ValueError(f"Expected both symmetry precisions {SYMPRECS}")
    name = artifact_name(analysis_path)
    if not name.endswith(".parquet"):
        raise ValueError("Both symmetry precisions require a single Parquet file")
    metric_units: dict[str, str] = {
        Key.n_sym_ops_mae: "dimensionless",
        Key.symmetry_decrease: "fraction",
        Key.symmetry_match: "fraction",
        Key.symmetry_increase: "fraction",
        Key.symmetry_lateral: "fraction",
        Key.n_structures: "count",
        Key.n_symmetry_changes: "count",
        Key.symmetry_preservation: "fraction",
        Key.symmetry_recovery: "fraction",
    }
    for row in metrics_by_symprec.values():
        missing = {key for key in (Key.rmsd_auc, *metric_units) if pd.isna(row[key])}
        if not missing.intersection({Key.n_structures, Key.n_symmetry_changes}):
            if row[Key.n_symmetry_changes] == 0:
                missing.discard(Key.symmetry_recovery)
            if row[Key.n_symmetry_changes] == row[Key.n_structures]:
                missing.discard(Key.symmetry_preservation)
        if missing:
            raise ValueError(
                f"{model.name} geo_opt metrics {sorted(map(str, missing))} are missing"
            )
    scores = {round(float(row[Key.rmsd_auc]), 4) for row in metrics_by_symprec.values()}
    if len(scores) != 1:
        raise ValueError(f"RMSD score varies between precisions for {model.name}")
    score_key = str(Key.rmsd_auc)
    generated = None
    if regenerated:
        generated = make_file_ref(
            name,
            size=os.path.getsize(analysis_path),
            md5=file_digest(analysis_path, "md5"),
        )

    def merge_block(previous: dict[str, Any]) -> dict[str, Any]:
        """Keep unrelated task metadata and any extra per-precision fields."""
        pred = previous.get("pred_file") or {}
        if (
            pred != model.metrics["geo_opt"]["pred_file"]
            or pred.get("md5", analysis_input_md5) != analysis_input_md5
        ):
            raise RuntimeError(f"Geometry changed while scoring {model.name}")
        result = commented_map_with_units(
            {
                **previous,
                "analysis_input_md5": analysis_input_md5,
                score_key: next(iter(scores)),
            },
            {score_key: "fraction"},
        )
        for prec, row in metrics_by_symprec.items():
            key = symprec_key(prec)
            prior = dict(previous.get(key) or {})
            previous_ref = prior.pop("analysis_file", None)
            values: dict[str, int | float | None] = {
                str(metric): None
                if pd.isna(row[metric])
                else int(row[metric])
                if unit == "count"
                else round(float(row[metric]), 4)
                for metric, unit in metric_units.items()
            }
            analysis = (
                dict(generated) if generated else merge_file_ref(previous_ref, name)
            )
            result[key] = commented_map_with_units(
                {
                    **prior,
                    **values,
                    "analysis_file": previous_ref
                    if previous_ref == analysis
                    else analysis,
                },
                metric_units,
            )
        return result

    written = update_yaml_file(model.yaml_path, "metrics.geo_opt", merge_block)
    model.__dict__.pop("metadata", None)
    return dict(written["metrics"]["geo_opt"])


def calc_geo_opt_metrics(
    df_model_analysis: pd.DataFrame, reference: pd.DataFrame
) -> dict[str, float]:
    """Calculate geometry optimization metrics for a single model.

    Args:
        df_model_analysis (pd.DataFrame): DataFrame with geometry optimization metrics
            for one model, indexed by material ID. Required columns are:
            - structure_rmsd_vs_dft: RMSD between predicted and DFT structures
            - n_sym_ops_diff: Difference in number of symmetry operations vs DFT
            - spg_num_diff: Difference in space group number vs DFT
        reference: WBM starting and DFT space groups, indexed by test-set ID.
            Extra predictions are dropped and missing IDs score zero in RMSD AUC.

    Returns:
        dict[str, float]: Geometry optimization metrics with keys:
            - rmsd_auc: Normalized RMSD CDF area up to RMSD_AUC_CUTOFF (see rmsd_auc)
            - n_sym_ops_mae: Mean absolute error in number of symmetry operations
            - symmetry_decrease: Fraction of structures with decreased symmetry
            - symmetry_match: Fraction of structures with matching symmetry
            - symmetry_increase: Fraction of structures with increased symmetry
            - symmetry_lateral: Fraction whose space group changed with the same
              number of symmetry operations (the 4 fractions sum to 1)
            - symmetry_preservation: Match rate when DFT kept the starting group.
            - symmetry_recovery: Match rate when DFT changed the starting group.
            - n_symmetry_changes: Valid rows where DFT changed the starting group.
            - n_structures: Number of structures with valid symmetry data, the
              only ones the symmetry metrics are calculated on
    """
    # Validate the original material IDs before reindexing can hide a disjoint index.
    ref_ids = reference.index
    auc = rmsd_auc(df_model_analysis[Key.structure_rmsd_vs_dft], ref_ids)
    df_model_analysis = df_model_analysis.reindex(ref_ids)
    # float64 views: nullable ints propagate pd.NA through comparisons and
    # give a pd.NA mean (which float() rejects) when no row has valid symmetry
    spg_diff = df_model_analysis[Key.spg_num_diff].astype(float)
    n_sym_ops_diff = df_model_analysis[Key.n_sym_ops_diff].astype(float)

    # symmetry metrics use only structures with valid symmetry results: detection can
    # fail in the symmetry finder itself, leaving model vs algo blame unassignable
    # both diffs must be present, else a row lands in no bucket and the 4 fractions
    # sum to less than 1
    valid_sym_mask = spg_diff.notna() & n_sym_ops_diff.notna()
    n_valid_sym = valid_sym_mask.sum()
    changed_mask = (spg_diff != 0) & valid_sym_mask
    sym_buckets = {
        Key.symmetry_decrease: (n_sym_ops_diff < 0) & changed_mask,
        Key.symmetry_match: ~changed_mask & valid_sym_mask,
        Key.symmetry_increase: (n_sym_ops_diff > 0) & changed_mask,
        Key.symmetry_lateral: (n_sym_ops_diff == 0) & changed_mask,
    }

    initial, dft = reference[Key.init_spg_num], reference[Key.spg_num]
    if (valid_sym_mask & (initial.isna() | dft.isna())).any():
        raise ValueError("Missing initial or DFT space group")
    changed = (initial != dft) & valid_sym_mask
    matches = sym_buckets[Key.symmetry_match]
    return {
        str(Key.n_symmetry_changes): int(changed.sum()),
        str(Key.symmetry_preservation): float(
            matches[valid_sym_mask & ~changed].mean()
        ),
        str(Key.symmetry_recovery): float(matches[changed].mean()),
        str(Key.rmsd_auc): auc,
        str(Key.n_sym_ops_mae): float(n_sym_ops_diff[valid_sym_mask].abs().mean()),
        **{
            str(key): float(mask.sum() / n_valid_sym) if n_valid_sym else float("nan")
            for key, mask in sym_buckets.items()
        },
        str(Key.n_structures): n_valid_sym,
    }
