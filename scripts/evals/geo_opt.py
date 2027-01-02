"""Score model geometry optimizations and write one paired Parquet file per model.

Both symmetry precisions share the material IDs and StructureMatcher distances.
Only a registered Parquet bound to the current geometry can skip structure matching.

Note: StructureMatcher is configured with stol=1.0 and scale=False for exact matching.
RMSD values are normalized (unitless) and NaN where no match was found. They are
scored by metrics.geo_opt.rmsd_auc, where unmatched and missing structures score 0.

Example usage:
    uv run scripts/evals/geo_opt.py --models mace_mp_0 m3gnet
    # only analyze first 10 structures (Parquet goes to a debug/ subdir, no YAML write)
    uv run scripts/evals/geo_opt.py --debug 10
    uv run scripts/evals/geo_opt.py --workers 4
"""

# %%
import gzip
import itertools
import json
import os
from collections.abc import Collection
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import pandas as pd
from pymatgen.core import Structure
from tqdm import tqdm

from matbench_discovery import artifact_path, file_digest, symmetry, wbm_symmetry
from matbench_discovery.cli import (
    eval_models,
    eval_parser,
    evaluate_models,
    parse_cli_args,
)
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
from matbench_discovery.relaxed_structures import (
    geo_index_ref,
    material_ids_sha256,
    read_geo_opt_index,
)
from matbench_discovery.remote.download import resolve_verified_file
from matbench_discovery.symmetry_files import (
    SYMPRECS,
    read_symmetry_file,
    write_symmetry_file,
)

CHUNK_SIZE = 500  # structures per task of a worker process


def load_model_structs(geo_opt_path: str, limit: int = 0) -> dict[str, Structure]:
    """Decode the first limit (0 = all) JSON Lines, preserving every structure float."""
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
                if limit and len(structs) == limit:
                    break
    except Exception as exc:
        exc.add_note(f"{geo_opt_path=}")
        raise
    return structs


def load_dft_structs(
    material_ids: Collection[str], chunk_size: int = 10_000
) -> dict[str, Structure]:
    """WBM DFT-relaxed structures of material_ids, read in chunks so memory holds
    the requested Structures instead of every WBM entry.
    """
    dft_structs: dict[str, Structure] = {}
    wbm_cse_path = DataFiles.wbm_computed_structure_entries.path
    with pd.read_json(
        wbm_cse_path, lines=True, orient="records", chunksize=chunk_size
    ) as reader:
        for df_chunk in reader:
            cses = df_chunk.set_index(Key.mat_id)[Key.computed_structure_entry]
            # not Index.isin, which rebuilds a hash table of the whole set per chunk
            dft_structs |= {
                mat_id: Structure.from_dict(cse[Key.structure])
                for mat_id, cse in cses.items()
                if mat_id in material_ids
            }
            if len(dft_structs) == len(material_ids):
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


def analyze_structures(
    structs: dict[str, Structure], dft_structs: dict[str, Structure]
) -> list[pd.DataFrame]:
    """Distances to DFT, then the symmetries at each of SYMPRECS."""
    return [
        symmetry.structure_distances(structs, dft_structs, pbar=False),
        *(symmetry.analyze_symmetry(structs, symprec=p, pbar=False) for p in SYMPRECS),
    ]


def analyze_model(
    model: Model,
    dft_analyses: dict[float, pd.DataFrame],
    *,
    debug_mode: int = 0,
    workers: int = 1,
    overwrite: bool = False,
    write_debug: bool = True,
) -> dict[float, dict[str, float]] | None:
    """Compute distances and symmetries once, in chunks spread over worker processes
    (the matcher is Python code, threads gain nothing), then score both precisions.
    Returns None if the model has no relaxed structures file.
    """
    with file_lock(f"{model.yaml_path}.geo-opt"):
        if not debug_mode:
            model.__dict__.pop("metadata", None)
        metrics = model.metrics.get("geo_opt") or {}
        pred = metrics.get("pred_file") or {}
        if not (name := file_ref_name(pred)):
            return None
        validate_artifact_path(name, model.artifact_dir)
        if not name.endswith("-geo-opt.jsonl.gz"):
            raise ValueError(f"Expected geo-opt artifact, got {name!r}")
        # Parquet rows pair with the indexed, ID-sorted geometry rows.
        if not debug_mode and geo_index_ref(metrics) is None:
            raise ValueError(
                f"Convert {model.label} geometry with scripts/ingest_model.py first"
            )

        # Converted structures live under indexed/<digest>/, their analysis at the
        # model root.
        filename = artifact_filename(
            os.path.basename(name)[:10],
            "geo_opt_analysis",
            moyo_version=wbm_symmetry.MOYO_VERSION,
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
            and model.metadata["lifecycle"] != "pending"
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
            structs = load_model_structs(local, debug_mode)
            # Parquet rows must pair with the geometry rows the archiver checks.
            ids_sha256 = material_ids_sha256(list(structs))
            if not debug_mode and (
                model.geo_opt_index_path is None
                or ids_sha256 != read_geo_opt_index(local)["ids_sha256"]
            ):
                raise ValueError(f"{local}: rows disagree with its geometry index")
            dft_structs = load_dft_structs(set(structs))
            if not dft_structs:
                raise ValueError(
                    f"No reference structure for IDs like {[*structs][:3]}"
                )
            rows = itertools.batched(structs.items(), CHUNK_SIZE, strict=False)
            chunks = [dict(chunk) for chunk in rows]
            references = [
                {key: dft_structs[key] for key in chunk.keys() & dft_structs.keys()}
                for chunk in chunks
            ]
            with ProcessPoolExecutor(workers) as pool:
                run = map if workers == 1 else pool.map
                results = run(analyze_structures, chunks, references)
                desc = f"Matching {model.label} to DFT"
                parts = list(tqdm(results, desc=desc, total=len(chunks)))
            columns = zip(*parts, strict=True)
            distances, *symmetries = [pd.concat(column) for column in columns]
            analyses = {
                prec: symmetry.pred_vs_ref_struct_symmetry(
                    predicted, dft_analyses[prec], distances
                )
                for prec, predicted in zip(SYMPRECS, symmetries, strict=True)
            }

        scores = {}
        for prec, frame in analyses.items():
            reference = dft_analyses[prec]
            if debug_mode:  # IDs in gaps of the WBM test set are not test structures.
                reference = reference.loc[reference.index.intersection(frame.index)]
            scores[prec] = geo_opt.calc_geo_opt_metrics(frame, reference)
        if not cached and (not debug_mode or write_debug):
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


def main(raw_args: list[str] | None = None) -> int:
    """Score the selected models' relaxed structures."""
    parser = eval_parser()
    geo_opt_group = parser.add_argument_group(
        "geo_opt", "Arguments for geometry optimization analysis"
    )
    geo_opt_group.add_argument(
        "--debug", type=int, default=0, help="If > 0, analyze only this many."
    )
    geo_opt_group.add_argument(
        "--workers", type=int, default=max(1, (os.process_cpu_count() or 1) - 1)
    )
    geo_opt_group.add_argument(
        "--overwrite", action="store_true", help="Recompute cached symmetry analyses."
    )
    args = parse_cli_args(raw_args, parser=parser)
    models = eval_models(args)
    dft_analysis_dict = wbm_symmetry.load_reference()

    def evaluate_one(model: Model) -> str | None:
        scores = analyze_model(
            model,
            dft_analysis_dict,
            debug_mode=args.debug,
            workers=args.workers,
            overwrite=args.overwrite,
        )
        return None if scores else "no relaxed structures file"

    return evaluate_models("geo-opt", models, evaluate_one)


if __name__ == "__main__":
    raise SystemExit(main())
