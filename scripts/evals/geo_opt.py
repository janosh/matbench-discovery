"""Run this script to add/update geometry optimization analysis for new models to
individual CSV files (one per symprec value) in a model's directory.

Output files will have the same name as the input file containing the model's relaxed
structures, but with the symprec value and moyopy version appended to the filename.

Note: StructureMatcher is configured with stol=1.0 and scale=False for exact matching.
RMSD values are normalized (unitless) and NaN where no match was found. They are
scored by metrics.geo_opt.rmsd_auc, where unmatched and missing structures score 0.

Example usage:
    uv run --with-editable . scripts/evals/geo_opt.py \
        --models mace_mp_0 m3gnet --symprec 1e-2 1e-5
    # only analyze first 10 structures (CSV goes to a debug/ subdir, no YAML write)
    uv run --with-editable . scripts/evals/geo_opt.py --debug 10
    uv run --with-editable . scripts/evals/geo_opt.py --workers 4
"""

# %%
import importlib.metadata
import itertools
import multiprocessing as mp
import os
from concurrent.futures import ProcessPoolExecutor
from typing import TYPE_CHECKING, Any, Final

import pandas as pd
from pymatgen.core import Structure

from matbench_discovery import (
    DEFAULT_CACHE_DIR,
    artifact_path,
    atomic_output_path,
    file_digest,
    symmetry,
    today,
)
from matbench_discovery.cli import eval_models, eval_parser, parse_cli_args
from matbench_discovery.enums import DataFiles, Key, Model
from matbench_discovery.metrics import geo_opt
from matbench_discovery.model_yaml import (
    artifact_filename,
    file_lock,
    file_ref_name,
    file_ref_url,
    parse_artifact_filename,
    symprec_key,
)
from matbench_discovery.remote.download import resolve_verified_file

if TYPE_CHECKING:
    from collections.abc import Collection, Sequence

DFT_REFERENCE_FILES: Final[dict[float, DataFiles]] = {
    1e-2: DataFiles.wbm_dft_geo_opt_symprec_1e_2,
    1e-5: DataFiles.wbm_dft_geo_opt_symprec_1e_5,
}


def load_model_structs(model: Model, debug_mode: int) -> dict[str, Structure]:
    """Parse a model's geo-opt JSON Lines into Structures by ID (slow, GBs of RAM)."""
    if (geo_opt_path := model.geo_opt_path) is None:
        raise ValueError(f"{model.label} has no metrics.geo_opt.pred_file")
    try:
        df_ml_structs = pd.read_json(geo_opt_path, lines=True)
    except Exception as exc:
        exc.add_note(f"{model.label=} {geo_opt_path=}")
        raise

    if missing_columns := {"material_id", "structure"} - set(df_ml_structs):
        raise ValueError(
            f"Missing canonical geo-opt columns {sorted(missing_columns)} in "
            f"{geo_opt_path}"
        )
    material_ids = df_ml_structs["material_id"]
    if material_ids.isna().any():
        raise ValueError(f"Null material_id values in {geo_opt_path}")
    if dupes := sorted(material_ids[material_ids.duplicated()].astype(str).unique()):
        raise ValueError(f"Duplicate material_id values in {geo_opt_path}: {dupes}")
    df_ml_structs = df_ml_structs.set_index("material_id")

    if debug_mode:
        df_ml_structs = df_ml_structs.head(debug_mode)

    return {
        mat_id: Structure.from_dict(struct_dict)
        for mat_id, struct_dict in df_ml_structs["structure"].items()
    }


def load_dft_structs(
    material_ids: Collection[str] | None = None, chunk_size: int = 10_000
) -> dict[str, Structure]:
    """WBM DFT-relaxed structures by ID: all of them, or only material_ids. Read in
    chunks, so memory holds the requested Structures instead of every WBM entry.
    """
    dft_structs: dict[str, Structure] = {}
    wbm_cse_path = DataFiles.wbm_computed_structure_entries.path
    with pd.read_json(
        wbm_cse_path, lines=True, orient="records", chunksize=chunk_size
    ) as reader:
        for df_chunk in reader:
            cses = df_chunk.set_index(Key.mat_id)[Key.computed_structure_entry]
            # not Index.isin, which rebuilds a hash table of the whole set per chunk
            if material_ids is not None:
                cses = cses[[mat_id in material_ids for mat_id in cses.index]]
            dft_structs |= {
                mat_id: Structure.from_dict(cse[Key.structure])
                for mat_id, cse in cses.items()
            }
            if material_ids is not None and len(dft_structs) == len(material_ids):
                break  # the rest of the file holds nothing requested
    return dft_structs


def analysis_is_stale(
    geo_opt_md5: str | None, analysis_md5: str | None, geo_opt_path: str, csv_path: str
) -> bool:
    """Whether an analysis CSV predates its geo-opt file (e.g. a discovery merge
    rewrote it): a published analysis (``analysis_md5``) once the geo-opt ref lost its
    md5, an unpublished one when older than the geo-opt file on disk.
    """
    if analysis_md5:
        return not geo_opt_md5
    return (
        os.path.isfile(geo_opt_path)
        and os.path.isfile(csv_path)
        and os.path.getmtime(geo_opt_path) > os.path.getmtime(csv_path)
    )


def analyze_model_symprec(
    model: Model,
    symprec: float,
    moyo_version: str,
    df_dft_analysis: pd.DataFrame,
    *,
    debug_mode: int = 0,
    pbar_pos: int = 0,  # tqdm progress bar position
    overwrite: bool = False,
) -> pd.DataFrame | None:
    """Analyze a single model for a single symprec value."""
    # Serialize verification, CSV publication and metadata updates for this model.
    with file_lock(f"{model.yaml_path}.geo-opt"):
        model.__dict__.pop("metadata", None)
        geo_opt_metrics: dict[str, Any] = model.metrics.get("geo_opt") or {}

        # only the registered name: a cached analysis never needs the multi-GB file
        geo_opt_ref = geo_opt_metrics.get("pred_file") or {}
        geo_opt_name = file_ref_name(geo_opt_ref)
        if not geo_opt_name:
            print(f"⚠️ {model.label} has no relaxed structures file")
            return None
        geo_opt_path = artifact_path(geo_opt_name)

        symprec_str = symprec_key(symprec)
        geo_opt_basename = os.path.basename(geo_opt_path)
        if parse_artifact_filename(geo_opt_basename) != "geo_opt":
            raise ValueError(f"Expected geo-opt artifact, got {geo_opt_path!r}")
        analysis_name = artifact_filename(
            geo_opt_basename[:10],
            "geo_opt_analysis",
            symprec=symprec,
            moyo_version=moyo_version,
        )
        geo_opt_dir = os.path.dirname(geo_opt_path)
        analysis_ref: dict[str, Any] = {}  # a published analysis at exactly this path
        if debug_mode:
            # Separate each subset size from other debug runs and the full CSV.
            geo_opt_csv_path = f"{geo_opt_dir}/debug/{debug_mode}/{analysis_name}"
        else:
            geo_opt_csv_path = f"{geo_opt_dir}/{analysis_name}"
            # `or {}`: a null YAML value (symprec=1e-2: ~) must read as no metrics
            symprec_metrics = geo_opt_metrics.get(symprec_str) or {}
            published_ref = symprec_metrics.get("analysis_file") or {}
            published_name = file_ref_name(published_ref)
            if published_name and artifact_path(published_name) == geo_opt_csv_path:
                analysis_ref = published_ref
        stale = analysis_is_stale(
            geo_opt_ref.get("md5"),
            analysis_ref.get("md5"),
            geo_opt_path,
            geo_opt_csv_path,
        )
        analysis_url = file_ref_url(analysis_ref)
        if (
            analysis_ref
            and not overwrite
            and not stale
            and (os.path.isfile(geo_opt_csv_path) or analysis_url)
        ):
            resolve_verified_file(
                geo_opt_csv_path,
                url=analysis_url,
                label=f"{model.label} {symprec_str}",
                md5=analysis_ref.get("md5"),
            )

        reuse_csv = os.path.isfile(geo_opt_csv_path) and not overwrite and not stale
        if stale:
            print(f"{geo_opt_csv_path} predates {geo_opt_path}: recomputing")
        if reuse_csv:
            # Rederive summary metrics from the cached CSV below.
            print(f"{model.label} already analyzed at {geo_opt_csv_path}")
            df_ml_geo_analysis = pd.read_csv(geo_opt_csv_path, index_col=0)
        else:
            # only reached without a cached CSV or with overwrite=True, so an existing
            # file here is always being overwritten
            action = "Overwriting" if os.path.isfile(geo_opt_csv_path) else "Analyzing"
            print(f"{action} {model.label} for {symprec=}")
            model_structs = load_model_structs(model, debug_mode)

            pbar_desc = f"Process {pbar_pos}: Analyzing {model.label} for {symprec=}"
            df_model_analysis = symmetry.analyze_symmetry(
                model_structs,
                pbar=dict(desc=pbar_desc, position=pbar_pos, leave=True),
                symprec=symprec,
            )

            pbar_desc = (
                f"Process {pbar_pos}: Comparing DFT vs {model.label} for {symprec=}"
            )
            df_ml_geo_analysis = symmetry.pred_vs_ref_struct_symmetry(
                df_model_analysis,
                df_dft_analysis,
                model_structs,
                # only the DFT counterparts of this model's structures, loaded here
                # since a cached analysis needs none of them
                load_dft_structs(set(model_structs)),
                pbar=dict(desc=pbar_desc, position=pbar_pos, leave=True),
            )

            with atomic_output_path(geo_opt_csv_path) as tmp_path:
                df_ml_geo_analysis.to_csv(tmp_path, compression="gzip")
            print(f"Completed {model.label} {symprec=}, saved to {geo_opt_csv_path}")

        # a debug subset is scored on its own structures, not the full test set
        ref_ids = df_ml_geo_analysis.index if debug_mode else df_dft_analysis.index
        metrics_dict = geo_opt.calc_geo_opt_metrics(df_ml_geo_analysis, ref_ids)
        df_metrics = pd.DataFrame([metrics_dict])
        if debug_mode:
            print(
                f"Debug results for {model.label} ({debug_mode} structures, {symprec=})"
                f"\n{df_metrics.T}"
            )
        else:
            geo_opt.write_metrics_to_yaml(
                model,
                df_metrics,
                geo_opt_csv_path,
                symprec=symprec,
                regenerated=not reuse_csv,
            )
        return df_metrics


def write_dft_reference(
    dft_structs: dict[str, Structure], symprec: float, moyo_version: str, out_dir: str
) -> pd.DataFrame:
    """Recompute the WBM DFT symmetry reference into a new file named by date and
    moyo version (never overwriting one) to upload and register in data-files.yml.
    """
    out_path = (
        f"{out_dir}/wbm/{today}-dft-geo-opt-{symprec_key(symprec)}"
        f"-moyo={moyo_version}.csv.gz"
    )
    if os.path.isfile(out_path):
        raise FileExistsError(f"Refusing to overwrite DFT reference {out_path}")
    df_dft_analysis = symmetry.analyze_symmetry(
        dft_structs,
        pbar=dict(desc=f"Getting DFT symmetries {symprec=}"),
        symprec=symprec,
    )
    with atomic_output_path(out_path, overwrite=False) as tmp_path:
        df_dft_analysis.to_csv(tmp_path, compression="gzip")
    md5 = file_digest(out_path, "md5")
    print(f"Wrote {out_path} ({md5=}): upload and register it in data-files.yml")
    return df_dft_analysis


def main(raw_args: list[str] | None = None) -> int:
    """Analyze geometry optimization results.

    Args:
        raw_args: Command line arguments. Defaults to sys.argv[1:].

    Returns:
        Exit code (0 for success).
    """
    parser = eval_parser()
    geo_opt_group = parser.add_argument_group(
        "geo_opt", "Arguments for geometry optimization analysis"
    )
    geo_opt_group.add_argument(
        "--symprec",
        nargs="+",
        type=float,
        default=[1e-2, 1e-5],
        help="Symmetry precision values to analyze.",
    )
    geo_opt_group.add_argument(
        "--write-dft-reference",
        action="store_true",
        help="Recompute the WBM DFT symmetry reference with the installed moyopy.",
    )
    geo_opt_group.add_argument(
        "--debug", type=int, default=0, help="If > 0, analyze only this many."
    )
    geo_opt_group.add_argument(
        "--workers", type=int, default=max(1, mp.cpu_count() - 1)
    )
    geo_opt_group.add_argument(
        "--overwrite", action="store_true", help="Recompute cached analysis CSVs."
    )
    args = parse_cli_args(raw_args, parser=parser)
    models = eval_models(args)

    # > 0 activates debug mode, analyzing only that many structures
    debug_mode: Final[int] = args.debug
    symprec_values: Final[Sequence[float]] = args.symprec
    moyo_version = importlib.metadata.version("moyopy")

    # %% Check the registered DFT reference for each symprec value before the slow WBM
    # load. Model analyses are only comparable to a reference from the same moyo
    # version, so a mismatch fails here instead of silently mixing moyo versions.
    reference_files: dict[float, DataFiles] = {}
    for symprec in symprec_values:
        data_file = DFT_REFERENCE_FILES.get(symprec)
        if data_file is None:
            raise ValueError(
                f"No registered DFT reference for {symprec=}, available: "
                f"{sorted(DFT_REFERENCE_FILES)}"
            )
        ref_suffix = f"-moyo={moyo_version}.csv.gz"
        if not args.write_dft_reference and not data_file.rel_path.endswith(ref_suffix):
            raise ValueError(
                f"Installed moyopy {moyo_version} does not match the registered "
                f"DFT reference {data_file.rel_path}. Install the registered version, "
                "or pass --write-dft-reference and register the new file in "
                "data-files.yml"
            )
        reference_files[symprec] = data_file

    # %%
    dft_analysis_dict: dict[float, pd.DataFrame]
    if args.write_dft_reference:
        dft_structs = load_dft_structs()
        dft_analysis_dict = {
            symprec: write_dft_reference(
                dft_structs, symprec, moyo_version, DEFAULT_CACHE_DIR
            )
            for symprec in reference_files
        }
    else:  # model analyses load the DFT structures they compare to themselves
        dft_analysis_dict = {
            symprec: pd.read_csv(data_file.path).set_index(Key.mat_id)
            for symprec, data_file in reference_files.items()
        }

    tasks = list(itertools.product(models, symprec_values))
    n_workers = min(len(tasks), args.workers)

    # %% Process model-symprec combinations in parallel
    print(
        f"\nAnalyzing {len(tasks)} model-symprec combos using {n_workers} processes..."
    )

    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        futures = [
            executor.submit(
                analyze_model_symprec,
                model=model,
                symprec=symprec,
                moyo_version=moyo_version,
                df_dft_analysis=dft_analysis_dict[symprec],
                debug_mode=debug_mode,
                pbar_pos=idx,  # assign unique position to each task's progress bar
                overwrite=args.overwrite,
            )
            for idx, (model, symprec) in enumerate(tasks)
        ]
        for future in futures:
            future.result()  # re-raises any worker exception

    print(f"\nAll {len(tasks)} model-symprec combinations processed!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
