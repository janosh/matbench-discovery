"""Score model geometry optimizations and write one paired Parquet file per model.

Both symmetry precisions share the material IDs and StructureMatcher distances.
Only a registered Parquet bound to the current geometry can skip structure matching.

Note: StructureMatcher is configured with stol=1.0 and scale=False for exact matching.
RMSD values are normalized (unitless) and NaN where no match was found. They are
scored by metrics.geo_opt.rmsd_auc, where unmatched and missing structures score 0.

Example usage:
    uv run scripts/evals/geo_opt.py \
        --models mace_mp_0 m3gnet --symprec 1e-2 1e-5
    # only analyze first 10 structures (Parquet goes to a debug/ subdir, no YAML write)
    uv run scripts/evals/geo_opt.py --debug 10
    uv run scripts/evals/geo_opt.py --workers 4
"""

# %%
import gzip
import importlib.metadata
import json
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
    symprec_key,
    validate_artifact_path,
)
from matbench_discovery.remote.download import resolve_verified_file
from matbench_discovery.symmetry_files import (
    SYMPRECS,
    read_symmetry_file,
    write_symmetry_file,
)

if TYPE_CHECKING:
    from collections.abc import Collection

DFT_REFERENCE_FILES: Final[dict[float, DataFiles]] = {
    1e-2: DataFiles.wbm_dft_geo_opt_symprec_1e_2,
    1e-5: DataFiles.wbm_dft_geo_opt_symprec_1e_5,
}


def load_model_structs(
    model: Model, debug_mode: int, geo_opt_path: str | None = None
) -> dict[str, Structure]:
    """Decode JSON Lines directly, preserving every float in the original structure."""
    if geo_opt_path is None:
        geo_opt_path = model.geo_opt_path
    if geo_opt_path is None:
        raise ValueError(f"{model.label} has no metrics.geo_opt.pred_file")
    structs: dict[str, Structure] = {}
    try:
        with gzip.open(geo_opt_path, "rb") as file:
            for line in file:
                record = json.loads(line)
                if missing := {"material_id", "structure"} - record.keys():
                    raise ValueError(
                        f"Missing canonical geo-opt columns {sorted(missing)}"
                    )
                mat_id = record["material_id"]
                if not isinstance(mat_id, str) or not mat_id:
                    raise ValueError(f"Invalid material_id {mat_id!r}")
                if mat_id in structs:
                    raise ValueError(f"Duplicate material_id {mat_id!r}")
                structs[mat_id] = Structure.from_dict(record["structure"])
                if debug_mode and len(structs) == debug_mode:
                    break
    except Exception as exc:
        exc.add_note(f"{model.label=} {geo_opt_path=}")
        raise
    return structs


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


def _reuse_analysis(metrics: dict[str, Any], name: str, geo_md5: str | None) -> bool:
    """Verify one registered Parquet bound to the exact geometry and moyo version."""
    if not geo_md5 or metrics.get("analysis_input_md5") != geo_md5:
        return False
    refs = [
        (metrics.get(symprec_key(prec)) or {}).get("analysis_file") or {}
        for prec in SYMPRECS
    ]
    if not all(file_ref_name(ref) == name and ref.get("md5") for ref in refs):
        return False
    ref, other = refs
    if ref != other:
        raise ValueError(f"Inconsistent references to {name}")
    path, url = artifact_path(name), file_ref_url(ref)
    if not os.path.isfile(path) and not url:
        return False
    resolve_verified_file(path, url=url, label=name, md5=ref["md5"])
    return True


def analyze_model(
    model: Model,
    moyo_version: str,
    dft_analyses: dict[float, pd.DataFrame],
    *,
    debug_mode: int = 0,
    pbar_pos: int = 0,
    overwrite: bool = False,
    write_debug: bool = True,
) -> dict[float, dict[str, float]] | None:
    """Load structures and compute distances once, then score both precisions."""
    with file_lock(f"{model.yaml_path}.geo-opt"):
        if not debug_mode:
            model.__dict__.pop("metadata", None)
        metrics = model.metrics.get("geo_opt") or {}
        pred = metrics.get("pred_file") or {}
        if not (name := file_ref_name(pred)):
            print(f"⚠️ {model.label} has no relaxed structures file")
            return None
        validate_artifact_path(name, model.artifact_dir)
        if not name.endswith("-geo-opt.jsonl.gz"):
            raise ValueError(f"Expected geo-opt artifact, got {name!r}")

        # Migrated structures can live under indexed/<digest>/, but their analysis
        # stays at the model root.
        filename = artifact_filename(
            os.path.basename(name)[:10], "geo_opt_paired", moyo_version=moyo_version
        )
        analysis_name = f"{model.artifact_dir}/{filename}"
        path = artifact_path(analysis_name)
        registered_path = artifact_path(name)
        geo_md5 = pred.get("md5")
        if debug_mode:
            path = artifact_path(f"{model.artifact_dir}/debug/{debug_mode}/{filename}")
        elif os.path.isfile(registered_path):
            actual = file_digest(registered_path, "md5")
            if geo_md5 and geo_md5 != actual:
                raise ValueError(f"Geometry checksum mismatch: {registered_path}")
            geo_md5 = actual

        # A verified cache hit needs no geometry or DFT structure downloads.
        cached = (
            not debug_mode
            and not overwrite
            and model.metadata["lifecycle"] in {"active", "superseded"}
            and _reuse_analysis(metrics, analysis_name, geo_md5)
        )
        if cached:
            print(f"Scoring cached analyses for {model.label}")
            columns = (Key.spg_num_diff, Key.n_sym_ops_diff, Key.structure_rmsd_vs_dft)
            analyses = {
                prec: read_symmetry_file(path, prec, columns=columns)
                for prec in dft_analyses
            }
        else:
            local = model.geo_opt_path
            if not local or (
                not debug_mode and not os.path.samefile(local, registered_path)
            ):
                raise ValueError(f"Unexpected geometry path: {local}")
            if not debug_mode and not geo_md5:
                geo_md5 = file_digest(local, "md5")
            structs = load_model_structs(model, debug_mode, local)
            progress = dict(position=pbar_pos, leave=True)
            distances = symmetry.structure_distances(
                structs,
                load_dft_structs(set(structs)),
                pbar=dict(desc=f"Matching {model.label} to DFT", **progress),
            )
            analyses = {}
            for prec, reference in dft_analyses.items():
                predicted = symmetry.analyze_symmetry(
                    structs,
                    pbar=dict(
                        desc=f"Analyzing {model.label} {symprec_key(prec)}", **progress
                    ),
                    symprec=prec,
                )
                analyses[prec] = symmetry.pred_vs_ref_struct_symmetry(
                    predicted, reference, distances
                )

        scores = {
            prec: geo_opt.calc_geo_opt_metrics(
                frame, frame.index if debug_mode else dft_analyses[prec].index
            )
            for prec, frame in analyses.items()
        }
        if (
            not cached
            and (not debug_mode or write_debug)
            and set(analyses) == set(SYMPRECS)
        ):
            write_symmetry_file(analyses, path)
            print(f"Saved {model.label} analyses to {path}")
        if debug_mode:
            print(f"Debug results for {model.label}\n{pd.DataFrame(scores)}")
        else:
            if not geo_md5 or (
                not cached and file_digest(registered_path, "md5") != geo_md5
            ):
                raise RuntimeError(f"Geometry changed while scoring {model.label}")
            geo_opt.write_metrics_to_yaml(
                model,
                scores,
                path,
                regenerated=not cached,
                analysis_input_md5=geo_md5,
            )
        return scores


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


def load_dft_analyses(
    symprec_values: Collection[float] = SYMPRECS, *, write_reference: bool = False
) -> tuple[str, dict[float, pd.DataFrame]]:
    """Load references only after checking all requested precisions and versions."""
    moyo_version = importlib.metadata.version("moyopy")

    reference_files: dict[float, DataFiles] = {}
    for symprec in symprec_values:
        data_file = DFT_REFERENCE_FILES.get(symprec)
        if data_file is None:
            raise ValueError(
                f"No registered DFT reference for {symprec=}, available: "
                f"{sorted(DFT_REFERENCE_FILES)}"
            )
        ref_suffix = f"-moyo={moyo_version}.csv.gz"
        if not write_reference and not data_file.rel_path.endswith(ref_suffix):
            raise ValueError(
                f"Installed moyopy {moyo_version} does not match the registered "
                f"DFT reference {data_file.rel_path}. Install the registered version, "
                "or pass --write-dft-reference and register the new file in "
                "data-files.yml"
            )
        reference_files[symprec] = data_file

    if write_reference:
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

    return moyo_version, dft_analysis_dict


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
        default=list(SYMPRECS),
        help="Precisions for debug or DFT runs. Production scores both.",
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
        "--overwrite", action="store_true", help="Recompute cached symmetry analyses."
    )
    args = parse_cli_args(raw_args, parser=parser)
    models = eval_models(args)

    # > 0 activates debug mode, analyzing only that many structures
    debug_mode: Final[int] = args.debug
    symprec_values = dict.fromkeys(args.symprec)
    if not debug_mode and not args.write_dft_reference:
        symprec_values.update(dict.fromkeys(SYMPRECS))
    moyo_version, dft_analysis_dict = load_dft_analyses(
        symprec_values, write_reference=args.write_dft_reference
    )
    if not debug_mode and set(dft_analysis_dict) != set(SYMPRECS):
        return 0  # one new reference cannot produce a complete model analysis

    n_workers = min(len(models), args.workers)
    print(f"Analyzing {len(models)} models using {n_workers} processes...")
    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        futures = [
            executor.submit(
                analyze_model,
                model=model,
                moyo_version=moyo_version,
                dft_analyses=dft_analysis_dict,
                debug_mode=debug_mode,
                pbar_pos=idx,
                overwrite=args.overwrite,
            )
            for idx, model in enumerate(models)
        ]
        for future in futures:
            future.result()

    print(f"All {len(models)} models processed!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
