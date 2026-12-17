"""Upload model prediction files for different modeling tasks and different models to
Figshare articles via API.

Creates/updates one Figshare article per task holding energy predictions, ML-relaxed
structures and symmetry analysis files for all Matbench Discovery models. New relaxed
structure files are archived in the compact format of
matbench_discovery.relaxed_structures, whatever format they were submitted in.
"""

import json
import operator
import os
import posixpath
import shutil
import tempfile
import tomllib
from argparse import ArgumentParser
from collections.abc import Sequence
from copy import deepcopy
from dataclasses import dataclass
from functools import partial, reduce
from typing import Any, Literal

import yaml
from tqdm import tqdm

from matbench_discovery import (
    PKG_DIR,
    ROOT,
    artifact_path,
    atomic_output_path,
    file_digest,
)
from matbench_discovery.enums import Model
from matbench_discovery.model_yaml import (
    file_lock,
    iter_file_refs,
    paired_symmetry_name,
    round_trip_yaml,
    symprec_key,
    update_yaml_file,
    validate_artifact_path,
)
from matbench_discovery.relaxed_structures import (
    GEO_OPT_SCHEMA,
    compact_geo_opt_file,
    geo_index_path,
    read_geo_opt_index,
    verify_geo_opt_file,
)
from matbench_discovery.remote import figshare
from matbench_discovery.remote.download import resolve_verified_file
from matbench_discovery.symmetry_files import (
    SYMPRECS,
    read_symmetry_file,
    repack_symmetry_files,
)

with open(f"{ROOT}/pyproject.toml", mode="rb") as toml_file:
    pyproject = tomllib.load(toml_file)["project"]


def process_exclusion_prefixes(
    items: list[str], all_items: list[str], default_items: list[str] | None = None
) -> list[str]:
    """Apply ``!`` exclusions to the explicit items, else to default_items (all_items
    if None); names outside all_items error.
    """
    if unknown := {item.removeprefix("!") for item in items} - {*all_items}:
        raise SystemExit(f"unknown names {sorted(unknown)}")
    include_items = [item for item in items if not item.startswith("!")]
    excluded_items = {item[1:] for item in items if item.startswith("!")}
    if default_items is None:
        default_items = all_items
    # explicit inclusions win; otherwise start from the defaults minus the exclusions
    return [
        item for item in include_items or default_items if item not in excluded_items
    ]


def get_article_metadata(task_info: dict[str, Any]) -> dict[str, Any]:
    """Figshare create payload for a modeling task's article."""
    return figshare.dataset_item_metadata(
        title=f"Matbench Discovery - Model Predictions for {task_info['label']}",
        description=f"""
        This dataset contains model predictions from various models evaluated on the
        Matbench Discovery benchmark for the {task_info["label"].lower()} task.

        Task description: {task_info["description"]}

        For more information about the benchmark and models, visit:
        https://github.com/janosh/matbench-discovery.
        """.strip(),
        keywords=[*pyproject["keywords"], f"task-{task_info['label']}"],
    )


def resolve_artifact_path(model_dir: str, relative_file_path: str) -> str:
    """Resolve an artifact file confined to its model-owned directory.

    validate_artifact_path checks the path lexically (relative, inside the model's
    directory, canonical filename); the realpath check adds what only the filesystem
    can tell: a symlink inside the model directory pointing elsewhere.
    """
    validate_artifact_path(relative_file_path, model_dir)
    file_path = os.path.abspath(artifact_path(relative_file_path))
    real_model_dir = os.path.realpath(artifact_path(model_dir))
    if (
        os.path.commonpath((real_model_dir, os.path.realpath(file_path)))
        != real_model_dir
    ):
        raise ValueError(
            f"Artifact path escapes model directory {real_model_dir!r}: "
            f"{relative_file_path!r}"
        )
    if not os.path.isfile(file_path):
        raise FileNotFoundError(file_path)
    return file_path


def _geo_refs(section: dict[str, Any], file_type: str) -> dict[str, Any]:
    """Collect just the selected artifact refs so concurrent metric edits survive."""
    refs = {}
    if file_type in {"all", "pred"} and section.get("pred_file"):
        for key in ("pred_file", "index_file", "format_version"):
            if key in section:
                refs[key] = section[key]
    if file_type in {"all", "analysis"}:
        for prec in SYMPRECS:
            key = symprec_key(prec)
            if ref := (section.get(key) or {}).get("analysis_file"):
                refs[key] = ref
    return refs


@dataclass
class GeometryArchive:
    """Immutable files and the old/new refs of a single model."""

    prior: dict[str, Any]
    prepared: dict[str, Any]
    hashes: dict[str, str]
    file_type: str
    input_md5: str | None
    original_pred: dict[str, Any] | None
    original_binding: str | None

    @property
    def analysis_digest(self) -> str | None:
        """Bind the same scoring inputs to the compact file hash."""
        return self.prepared.get("pred_file", {}).get("md5") or self.input_md5

    def apply(self, section: dict[str, Any]) -> None:
        """Insert all companion refs together without replacing analysis scores."""
        for key, ref in self.prepared.items():
            if key.startswith("symprec="):
                section[key]["analysis_file"] = ref
            else:
                section[key] = ref
        if self.input_md5:
            section["analysis_input_md5"] = self.analysis_digest

    def check_refs(self, section: dict[str, Any], *, published: bool = False) -> None:
        """Recheck the file generation even when every remote hash matched."""
        expected = self.prepared if published else self.prior
        if _geo_refs(section, self.file_type) != expected:
            raise RuntimeError("Geometry file refs changed during the upload, rerun it")
        if self.input_md5:
            pred = expected.get("pred_file", self.original_pred)
            binding = self.analysis_digest if published else self.original_binding
            if (
                section.get("pred_file") != pred
                or section.get("analysis_input_md5") != binding
            ):
                raise RuntimeError("Symmetry input changed during the upload")
        if published:
            for key, ref in self.prepared.items():
                if key != "format_version" and figshare.get_file_hash_and_size(
                    artifact_path(ref["name"])
                ) != (ref["md5"], ref["size"]):
                    raise RuntimeError(
                        f"Published geometry disagrees with {ref['name']}"
                    )
        for path, digest in self.hashes.items():
            if file_digest(path) != digest:
                raise RuntimeError(f"Geometry file changed during the upload: {path}")


@dataclass(frozen=True)
class ReviewedFiles:
    """A local manifest and the directory it authenticates."""

    folder: str
    files: dict[str, Any]

    def path(self, name: str, expected: dict[str, Any]) -> str:
        """Read only the exact, reviewed file below the manifest directory."""
        path = os.path.realpath(f"{self.folder}/{name}")
        if (
            os.path.commonpath((os.path.realpath(self.folder), path))
            != os.path.realpath(self.folder)
            or expected["name"] != name
            or file_digest(path) != expected["sha256"]
        ):
            raise ValueError(f"{name}: migration output mismatch")
        return path


def _prepare_geometry(
    model: Model,
    section: dict[str, Any],
    *,
    file_type: str,
    dry_run: bool,
    article_files: dict[str, list[dict[str, Any]]],
    manifest: ReviewedFiles | None,
) -> GeometryArchive | None:
    """Stage exact, immutable conversions before the first upload for this model."""
    prior = _geo_refs(section, file_type)
    if not prior:
        return None
    prepared = deepcopy(prior)
    hashes: dict[str, str] = {}

    def local(ref: dict[str, Any]) -> str:
        name = ref["name"]
        try:
            path = resolve_artifact_path(model.artifact_dir, name)
        except FileNotFoundError:
            if dry_run:
                raise FileNotFoundError(
                    f"Geometry dry run requires a local copy of {name}"
                ) from None
            resolve_verified_file(
                artifact_path(name),
                url=ref.get("url"),
                label=model.name,
                md5=ref.get("md5"),
            )
            path = resolve_artifact_path(model.artifact_dir, name)
        if "md5" in ref and figshare.get_file_hash_and_size(path) != (
            ref["md5"],
            ref["size"],
        ):
            raise ValueError(
                f"{name}: local md5 or size differs from the declared file"
            )
        hashes[path] = file_digest(path)
        return path

    def stage(tmp: str, name: str) -> dict[str, Any]:
        digest = file_digest(tmp)
        md5, size = figshare.get_file_hash_and_size(tmp)
        if dry_run:
            print(f"Verified {name} ({size:,} bytes)")
        else:
            try:
                path = resolve_artifact_path(model.artifact_dir, name)
            except FileNotFoundError:  # confinement checked before creating anything
                path = artifact_path(name)
                with atomic_output_path(path, overwrite=False) as staged:
                    shutil.copyfile(tmp, staged)
            if file_digest(path) != digest:
                raise ValueError(f"Existing geometry artifact conflicts with {name}")
            hashes[path] = digest
        return dict(name=name, md5=md5, size=size, sha256=digest)

    def archived(ref: dict[str, Any]) -> bool:
        return bool(ref.get("md5")) and any(
            copy["computed_md5"] == ref["md5"]
            for copy in article_files.get(ref["name"], [])
        )

    if source_ref := prior.get("pred_file"):
        name = source_ref["name"]
        migration = manifest.files["geometry"][model.artifact_dir] if manifest else None
        indexed = any(key in prior for key in ("index_file", "format_version"))
        if archived(source_ref) and not indexed and not migration:
            raise ValueError(f"{name}: published original requires --geometry-manifest")
        source = local(source_ref)
        if indexed:
            if (
                prior.get("format_version") != GEO_OPT_SCHEMA
                or "index_file" not in prior
            ):
                raise ValueError("Missing or unsupported geo-opt index")
            if prior["index_file"]["name"] != geo_index_path(name):
                raise ValueError(f"Unexpected index for {name}")
            local(prior["index_file"])
            index = verify_geo_opt_file(
                source, historical=bool(migration) or archived(source_ref)
            )
        else:
            directory, basename = posixpath.split(name)
            # A retry after interruption uses the same durable, content-addressed paths.
            target = f"{directory}/indexed/{hashes[source]}/{basename}"
            prepared["format_version"] = GEO_OPT_SCHEMA
            with tempfile.TemporaryDirectory() as tmp_dir:
                if manifest and migration:
                    outputs = migration["outputs"]
                    compact = manifest.path(name, outputs["pred_file"])
                    manifest.path(geo_index_path(name), outputs["index_file"])
                    index = read_geo_opt_index(compact)
                else:
                    compact = f"{tmp_dir}/{basename}"
                    index = compact_geo_opt_file(source, compact)
                if (
                    index["source_sha256"] != hashes[source]
                    or file_digest(source) != hashes[source]
                ):
                    raise RuntimeError(f"{source} changed during conversion")
                prepared["pred_file"] = stage(compact, target)
                prepared["index_file"] = stage(
                    geo_index_path(compact), geo_index_path(target)
                )

        if migration:
            # Historical rows may lack fields that are mandatory for new submissions.
            if (
                index["source_sha256"] != migration["source"]["sha256"]
                or index["source_url"] != migration["source"]["url"]
            ):
                raise ValueError(f"{name}: migration source digest mismatch")
            if {key for key in prepared if key.endswith("_file")} != set(
                migration["outputs"]
            ):
                raise ValueError(f"{name}: migration file set mismatch")
            for key, expected in migration["outputs"].items():
                _check_migration_output(prepared[key], hashes, expected)

    input_md5 = None
    analyses = {
        prec: prior[symprec_key(prec)]
        for prec in SYMPRECS
        if symprec_key(prec) in prior
    }
    if analyses:
        if len(analyses) != 2:
            raise ValueError("Recompute both symmetry precisions before archiving")
        plan = manifest.files["symmetry"][model.artifact_dir] if manifest else None
        pred_ref = section.get("pred_file")
        if not pred_ref:
            raise ValueError("Missing geometry for symmetry analysis")
        input_md5 = pred_ref.get("md5") or file_digest(local(pred_ref), "md5")
        if file_type == "analysis" and os.path.isfile(artifact_path(pred_ref["name"])):
            local(pred_ref)  # pin the unselected prediction to the checked analysis
        if plan:
            geometry = (
                manifest.files["geometry"][model.artifact_dir] if manifest else None
            )
            if (
                not geometry
                or plan["ids_sha256"] != geometry["ids_sha256"]
                or input_md5
                not in {
                    geometry["source"]["md5"],
                    geometry["outputs"]["pred_file"]["md5"],
                }
            ):
                raise ValueError("Geometry and symmetry migration inputs disagree")
        elif section.get("analysis_input_md5") != input_md5:
            raise ValueError(
                "Recompute symmetry for the current geometry before archiving"
            )
        if not all(ref.get("md5") and ref.get("size") for ref in analyses.values()):
            raise ValueError("Missing scored symmetry checksum or size")
        first, second = analyses.values()
        if first["name"].endswith(".parquet"):
            if first != second:
                raise ValueError("Expected one shared symmetry Parquet reference")
            path = local(first)
            for prec in SYMPRECS:
                read_symmetry_file(path, prec)
            paired_ref = first
        else:
            if not plan and any(map(archived, analyses.values())):
                raise ValueError("Published symmetry CSVs require --geometry-manifest")
            paired = paired_symmetry_name(
                {prec: ref["name"] for prec, ref in analyses.items()}
            )
            paths = {prec: local(ref) for prec, ref in analyses.items()}
            if plan:
                for prec, path in paths.items():
                    source = plan["sources"][symprec_key(prec)]
                    if hashes[path] != source["sha256"] or any(
                        analyses[prec].get(key) != source[key]
                        for key in ("name", "url", "md5", "size")
                    ):
                        raise ValueError("Symmetry migration source mismatch")
            with tempfile.TemporaryDirectory() as tmp_dir:
                if manifest and plan:
                    dest = manifest.path(paired, plan["output"])
                else:
                    dest = f"{tmp_dir}/paired.parquet"
                    repack_symmetry_files(paths, dest)
                paired_ref = stage(dest, paired)
            for prec in SYMPRECS:
                prepared[symprec_key(prec)] = dict(paired_ref)
        if plan:
            _check_migration_output(paired_ref, hashes, plan["output"])

    for key, ref in prepared.items():
        if key != "format_version":
            ref.pop("sha256", None)  # only the manifest carries SHA-256
    return GeometryArchive(
        prior,
        prepared,
        hashes,
        file_type,
        input_md5,
        deepcopy(section.get("pred_file")),
        section.get("analysis_input_md5"),
    )


def _check_migration_output(
    ref: dict[str, Any], hashes: dict[str, str], expected: dict[str, Any]
) -> None:
    digest = ref.get("sha256") or hashes[artifact_path(ref["name"])]
    if digest != expected["sha256"] or any(
        ref[key] != expected[key] for key in ("size", "md5")
    ):
        raise ValueError(f"{ref['name']}: migration output mismatch")


def update_one_modeling_task_article(
    task: str,
    models: list[Model],
    *,
    modeling_tasks: dict[str, dict[str, str]],
    dry_run: bool = False,
    file_type: Literal["all", "analysis", "force", "phonon", "pred"] = "all",
    force_reupload: bool = False,
    interactive: bool = True,
    geometry_manifest: ReviewedFiles | None = None,
) -> None:
    """Update or create a Figshare article for a modeling task."""
    if (task_info := modeling_tasks.get(task)) is None:
        raise KeyError(
            f"Missing task metadata for {task!r}. "
            f"Available tasks: {list(modeling_tasks)}"
        )
    article_id = figshare.MODEL_PRED_ARTICLE_IDS[task]
    # a never-published article needs manual review before its first publish
    needs_first_publish = article_id is None

    if article_id is not None:
        article = figshare.require_article(article_id, dry_run=dry_run)
        print(f"\nFound existing article for {task=} with ID {article_id}")
        needs_first_publish = article["version"] == 0
    elif dry_run:
        print(f"\nWould create new article for {task=}")
        article_id = 0
    else:
        article_id = figshare.create_article(get_article_metadata(task_info))
        print(
            f"\n⚠️ Created new Figshare article for {task=} with {article_id=}"
            f"\nSet figshare.MODEL_PRED_ARTICLE_IDS[{task!r}] to this ID!"
        )

    article_url = f"{figshare.ARTICLE_URL_PREFIX}/{article_id}"
    print(f"Now updating article at {article_url}")

    # dry runs without an article use placeholder ID 0, which has no files to list
    article_files = figshare.article_files_by_name(article_id) if article_id else {}
    print(f"Found {len(article_files)} existing file names:")
    for idx, (file_name, copies) in enumerate(article_files.items(), start=1):
        print(f"{idx}. {file_name}: {[copy['id'] for copy in copies]}")
    # a forced re-upload replaces the copies archived before this run, not its own
    replaced_ids = (
        {copy["id"] for copies in article_files.values() for copy in copies}
        if force_reupload
        else set()
    )

    # model YAML -> (ref path, ref as uploaded, url/size/md5), written only after a
    # successful publish
    ref_updates: dict[
        str, list[tuple[tuple[str | int, ...], dict[str, Any], dict[str, Any]]]
    ] = {}
    referenced: set[str] = set()  # names of the models' refs, also ones filtered out
    ref_md5s: dict[str, str] = {}  # filename -> content its refs in this run declare
    geometries: dict[str, GeometryArchive] = {}
    # all keyed by filename; values are (url, model) except deleted_files -> file ids
    skipped_files: dict[str, tuple[str, Model]] = {}  # already uploaded, same hash
    updated_files: dict[str, tuple[str, Model]] = {}  # re-uploaded
    new_files: dict[str, tuple[str, Model]] = {}  # didn't exist before
    deleted_files: dict[str, list[int]] = {}
    selected: dict[int, figshare.FileIdentity] = {}
    superseded: dict[int, tuple[figshare.FileIdentity, figshare.FileIdentity]] = {}

    def delete_copies(filename: str, keep: dict[str, Any] | None = None) -> None:
        """Delete the draft's copies of filename except keep: a name identifies one
        file, so a replaced or duplicate copy never stays next to the current one.
        """
        for copy in article_files.pop(filename, []):
            if copy is keep:
                article_files[filename] = [keep]
            else:  # dry runs only report what they would delete
                if not dry_run and task != "geo_opt":
                    figshare.delete_file(article_id, copy["id"])
                deleted_files.setdefault(filename, []).append(copy["id"])

    for model in tqdm(models):
        with open(model.yaml_path, encoding="utf-8") as file:
            model_data = round_trip_yaml.load(file)

        metrics = model_data.get("metrics") or {}
        metric_data = metrics.get(task) or {}

        geometry = None
        if task == "geo_opt":
            geometry = _prepare_geometry(
                model,
                metric_data,
                dry_run=dry_run,
                file_type=file_type,
                manifest=geometry_manifest,
                article_files=article_files,
            )
            if geometry:
                geometries[model.yaml_path] = geometry
                if geometry_manifest:
                    for prec in SYMPRECS:
                        key = symprec_key(prec)
                        prior = geometry.prior.get(key)
                        if not prior or not prior["name"].endswith(".csv.gz"):
                            continue
                        paired = geometry.prepared[key]
                        prefix = f"{figshare.DOWNLOAD_URL_PREFIX}/"
                        file_id = prior["url"].removeprefix(prefix)
                        if file_id.isdecimal() and prior["url"].startswith(prefix):
                            superseded[int(file_id)] = (
                                (prior["name"], prior["md5"], prior["size"]),
                                (paired["name"], paired["md5"], paired["size"]),
                            )
                geometry.apply(metric_data)
                ref_updates[model.yaml_path] = []

        # Ingestion schema-validates model YAMLs before archival, so malformed FileRefs
        # intentionally fail fast here rather than being silently skipped.
        for key_parts, rel_file_path in iter_file_refs(metric_data):
            filename = posixpath.normpath(rel_file_path)  # its Figshare name
            referenced.add(filename)
            is_geometry = (
                geometry is not None
                and (len(key_parts) == 1 or key_parts[-1] == "analysis_file")
                and key_parts[0] in geometry.prepared
            )
            if (
                not is_geometry
                and file_type != "all"
                and key_parts[-1] != f"{file_type}_file"
            ):
                continue
            # archive exactly the declared content: a ref (with md5) already in a
            # project article is recorded as is, else fetched from its current URL
            # when missing locally (never skipped, which left it on the submitter's
            # account). A ref without md5 is new content
            ref = reduce(operator.getitem, key_parts, metric_data)
            prior_ref = dict(ref)
            declared_md5 = ref.get("md5")
            ref_id = str(ref.get("url", "")).rsplit("/", 1)[-1]
            # archived copies by content: the one the ref points to wins over other
            # same-content copies, then the newest (later entries overwrite earlier)
            # (copies Figshare hasn't hashed yet match nothing)
            by_md5 = {
                copy["computed_md5"]: copy
                for copy in sorted(
                    article_files.get(filename, []),
                    key=lambda copy: (str(copy["id"]) == ref_id, copy["id"]),
                )
                if copy["id"] not in replaced_ids and copy["computed_md5"]
            }
            if not (archived := declared_md5 and by_md5.get(declared_md5)):
                try:  # validates the path before anything is written to it
                    file_path = resolve_artifact_path(model.artifact_dir, rel_file_path)
                except FileNotFoundError:
                    if (
                        dry_run
                    ):  # generated companions live only in the dry run's temp directory
                        file_existed = filename in article_files
                        delete_copies(filename)
                        files = updated_files if file_existed else new_files
                        action = (
                            "upload verified conversion"
                            if is_geometry
                            else f"fetch {ref.get('url')}"
                        )
                        files[filename] = (action, model)
                        continue
                    resolve_verified_file(
                        artifact_path(rel_file_path),
                        url=ref.get("url"),
                        label=f"{model.name} {task}",
                        md5=declared_md5,
                    )
                    file_path = resolve_artifact_path(model.artifact_dir, rel_file_path)
                file_hash, file_size = figshare.get_file_hash_and_size(file_path)
                if declared_md5 not in {None, file_hash}:
                    raise ValueError(
                        f"{model.name} {rel_file_path}: local md5 {file_hash} != "
                        f"declared {declared_md5}; delete it to archive the declared "
                        "file, or drop md5 from the ref to publish the local one"
                    )
                archived = by_md5.get(file_hash)
            md5 = archived["computed_md5"] if archived else file_hash
            # a name holds one file, so a second ref to it can't archive other content
            if (prior_md5 := ref_md5s.setdefault(filename, md5)) != md5:
                raise ValueError(
                    f"{model.name} {rel_file_path}: md5 {md5} != {prior_md5} declared "
                    "by another ref to the same file"
                )
            if archived:
                file_url = f"{figshare.DOWNLOAD_URL_PREFIX}/{archived['id']}"
                # a second ref to a file this run uploaded reports it once
                if filename not in new_files.keys() | updated_files.keys():
                    skipped_files[filename] = (file_url, model)
                ref.update(url=file_url, size=archived["size"], md5=md5)
                delete_copies(filename, keep=archived)
            else:
                file_existed = filename in article_files
                if dry_run:
                    delete_copies(filename)
                    if filename not in updated_files:  # see second-ref note above
                        files = updated_files if file_existed else new_files
                        files[filename] = (f"upload {file_path}", model)
                    continue
                # upload first: a failed upload must not cost the replaced copies
                file_id = figshare.upload_file(
                    article_id, file_path, filename, md5=md5, size=file_size
                )
                delete_copies(filename)
                article_files[filename] = [
                    {"id": file_id, "computed_md5": md5, "size": file_size}
                ]
                file_url = f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}"
                files = updated_files if file_existed else new_files
                files[filename] = (file_url, model)
                ref.update(url=file_url, size=file_size, md5=md5)
            if task == "geo_opt" and not dry_run:
                selected[int(file_url.rsplit("/", 1)[-1])] = (
                    filename,
                    ref["md5"],
                    ref["size"],
                )
            if is_geometry:
                continue  # all geometry references are written together below
            if dict(ref) != prior_ref:
                changes = {key: ref[key] for key in ("url", "size", "md5")}
                ref_updates.setdefault(model.yaml_path, []).append(
                    (key_parts, prior_ref, changes)
                )

    # offered once all refs are known, so a file a ref points to is never deleted
    if (
        similar_files := {
            similar_name
            for filename in new_files.keys() | updated_files.keys()
            for similar_name in figshare.find_similar_files(filename, article_files)
        }
        - referenced
    ):
        print("\nSimilarly named files no ref of these models points to (renamed?):")
        for idx, similar_name in enumerate(sorted(similar_files), start=1):
            print(f"{idx}. {similar_name}")
        if dry_run or not interactive:
            print("Skipping their deletion (dry run or non-interactive mode)")
        elif input("Delete these files? [y/N] ").lower() == "y":
            for similar_name in similar_files:
                delete_copies(similar_name)

    new_models = {model.name for _, model in new_files.values()}
    updated_models = {model.name for _, model in updated_files.values()}

    print(f"Newly added: {len(new_files)} [{', '.join(new_models)}]")
    print(f"Updated: {len(updated_files)} [{', '.join(updated_models)}]")
    print(f"Skipped (already exists with same hash): {len(skipped_files)}")
    print(f"Deleted: {sum(map(len, deleted_files.values()))} copies")
    for idx, (filename, file_ids) in enumerate(deleted_files.items(), start=1):
        print(f"{idx}. {filename}: {file_ids}")
    for heading, files in (
        ("Newly added files", new_files),
        ("Updated files", updated_files),
        ("Skipped files (already exist with same hash)", skipped_files),
    ):
        if files:
            print(f"\n{heading}:")
            for idx, (filename, (url, model)) in enumerate(files.items(), start=1):
                print(f"{idx}. {model.name} {filename}: {url}")

    if dry_run:
        return
    if needs_first_publish:
        print(
            f"\n⚠️ Review unpublished article {article_url}, publish it manually, "
            "then rerun to write its file URLs to the model YAMLs."
        )
        return
    for yaml_path, archive in geometries.items():
        with file_lock(yaml_path), open(yaml_path, encoding="utf-8") as file:
            archive.check_refs(round_trip_yaml.load(file)["metrics"][task])
    if task == "geo_opt":
        replaced = {file_id for ids in deleted_files.values() for file_id in ids}
        figshare.publish_reviewed_files(
            article_id, selected, replaced, superseded=superseded
        )
    else:
        figshare.publish_if_changed(
            article_id,
            {copy["id"] for copies in article_files.values() for copy in copies},
        )

    def apply_updates(section: dict[str, Any], yaml_path: str) -> dict[str, Any]:
        """Set each changed ref's url/size/md5 in the task section as on disk now."""
        if archive := geometries.get(yaml_path):
            archive.check_refs(section)
            archive.apply(section)
        for key_parts, prior_ref, changes in ref_updates[yaml_path]:
            ref = reduce(operator.getitem, key_parts, section)
            if dict(ref) == prior_ref:
                ref.update(changes)
            else:  # re-registered meanwhile: the uploaded file isn't this ref's
                changed_refs.append(
                    f"{yaml_path} {task}.{'.'.join(map(str, key_parts))}"
                )
        return section

    changed_refs: list[str] = []
    # locked and re-read, so edits made to the YAMLs during the upload survive
    for yaml_path in ref_updates:
        update_yaml_file(
            yaml_path, f"metrics.{task}", partial(apply_updates, yaml_path=yaml_path)
        )
    if changed_refs:
        raise RuntimeError(
            f"These file refs changed during the upload, rerun it: {changed_refs}"
        )
    for yaml_path, archive in geometries.items():
        with file_lock(yaml_path), open(yaml_path, encoding="utf-8") as file:
            archive.check_refs(
                round_trip_yaml.load(file)["metrics"][task], published=True
            )


def main(raw_args: Sequence[str] | None = None) -> int:
    """Upload selected model prediction artifacts to Figshare."""
    with open(f"{PKG_DIR}/modeling-tasks.yml", encoding="utf-8") as file:
        modeling_tasks = yaml.safe_load(file)
    # 'cps' is a dynamic metric with changing weights, nothing to archive
    modeling_tasks.pop("cps", None)

    # own parser: '!'-prefixed exclusions aren't model names, so --models are strings
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--models",
        nargs="+",
        default=[],
        help="Models to update. Defaults to active models. Prefix with '!' to exclude "
        "from them.",
    )
    parser.add_argument(
        "-n",
        "--dry-run",
        action="store_true",
        help="Print what would be uploaded, deleted and written without doing it.",
    )
    parser.add_argument(
        "--tasks",
        nargs="+",
        default=list(modeling_tasks),
        help="Space-separated list of modeling tasks to update. Defaults to all tasks. "
        "Prefix with '!' to exclude. Note: exclamation mark needs to be "
        "backslash-escaped in shell.",
    )
    parser.add_argument(
        "--file-type",
        choices=["all", "analysis", "force", "phonon", "pred"],
        default="all",
        help="Type of files to upload: analysis, force, phonon, pred or all (default)",
    )
    parser.add_argument(
        "--force-reupload",
        action="store_true",
        help="Force reupload of files even if they already exist with the same hash",
    )
    parser.add_argument(
        "--no-interactive",
        action="store_true",
        help="Disable interactive prompts for file deletion (files will be skipped)",
    )
    parser.add_argument(
        "--geometry-manifest",
        help="Check published inputs and new outputs against a reviewed manifest.",
    )
    args = parser.parse_args(raw_args)
    geometry_manifest = None
    if args.geometry_manifest:
        with open(args.geometry_manifest, encoding="utf-8") as file:
            geometry_manifest = ReviewedFiles(
                os.path.dirname(os.path.abspath(file.name)), json.load(file)
            )

    args.tasks = process_exclusion_prefixes(args.tasks, list(modeling_tasks))
    processed_models = process_exclusion_prefixes(
        args.models,
        [model.name for model in Model],
        [model.name for model in Model.active()],
    )
    args.models = [Model[model_name] for model_name in processed_models]

    if dry_run := args.dry_run:
        print("\nDry run mode - no files will be uploaded")
    print(
        f"Updating {len(args.models)} models: "
        f"{', '.join(model.name for model in args.models)}"
    )
    print(f"Updating {len(args.tasks)} tasks: {', '.join(args.tasks)}")
    print(f"File type filter: {args.file_type}")
    if args.force_reupload:
        print("Force reupload: True - will reupload files even if they already exist")

    for task in args.tasks:
        try:
            update_one_modeling_task_article(
                task,
                args.models,
                modeling_tasks=modeling_tasks,
                dry_run=dry_run,
                file_type=args.file_type,
                force_reupload=args.force_reupload,
                interactive=not args.no_interactive,
                geometry_manifest=geometry_manifest,
            )
        except Exception as exc:  # name the failing task, then re-raise
            exc.add_note(f"Upload failed for {task=}")
            raise

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
