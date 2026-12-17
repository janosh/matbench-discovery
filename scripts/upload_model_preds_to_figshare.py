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
from dataclasses import dataclass, field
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
    geo_index_ref,
    is_historical_geometry,
    read_geo_opt_index,
    verify_geo_opt_file,
)
from matbench_discovery.remote import figshare
from matbench_discovery.remote.download import resolve_verified_file
from matbench_discovery.symmetry_files import (
    SYMPRECS,
    read_symmetry_file,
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


def _local_file(
    model: Model, ref: dict[str, Any], *, dry_run: bool
) -> tuple[str, str, int]:
    """Resolve and verify the declared file, fetching only if missing."""
    name = ref["name"]
    try:
        path = resolve_artifact_path(model.artifact_dir, name)
    except FileNotFoundError:
        if dry_run:
            raise
        resolve_verified_file(
            artifact_path(name),
            url=ref.get("url"),
            label=model.name,
            md5=ref.get("md5"),
        )
        path = resolve_artifact_path(model.artifact_dir, name)
    md5, size = figshare.get_file_hash_and_size(path)
    if ref.get("md5", md5) != md5 or ref.get("size", size) != size:
        raise ValueError(f"{name}: local md5 or size differs from the declared file")
    return path, md5, size


ANALYSES = tuple(map(symprec_key, SYMPRECS))


def _geo_refs(section: dict[str, Any]) -> dict[str, Any]:
    """Take a snapshot of the files and their binding, excluding unrelated metrics."""
    keys = ("pred_file", "index_file", "format_version", "analysis_input_md5")
    refs = {key: section[key] for key in keys if key in section}
    for key in ANALYSES:
        if ref := (section.get(key) or {}).get("analysis_file"):
            refs[key] = ref
    return refs


@dataclass(frozen=True)
class ReviewedFiles:
    """A local manifest and the directory it authenticates."""

    folder: str
    files: dict[str, Any]

    def path(self, spec: dict[str, Any]) -> str:
        """Only install files from inside the reviewed directory."""
        root = os.path.realpath(self.folder)
        path = os.path.realpath(f"{root}/{spec['name']}")
        if os.path.commonpath((root, path)) != root:
            raise ValueError(f"{path}: outside migration directory")
        return path


def _indexed_name(name: str, digest: str) -> str:
    """Keep the original file and reuse the same immutable output on a retry."""
    directory, basename = posixpath.split(name)
    return f"{directory}/indexed/{digest}/{basename}"


@dataclass
class GeometryArchive:
    """One atomic YAML change, guarded by both the original refs and local bytes."""

    model: Model
    dry_run: bool
    prior: dict[str, Any]
    lifecycle: str | None
    prepared: dict[str, Any] = field(default_factory=dict)
    hashes: dict[str, str] = field(default_factory=dict)  # keyed by POSIX artifact name

    def _local(self, ref: dict[str, Any]) -> str:
        """Pin the exact local bytes to recheck before publication."""
        path, _, _ = _local_file(self.model, ref, dry_run=self.dry_run)
        self.hashes[ref["name"]] = file_digest(path)
        return path

    def _stage(
        self, path: str, dest_name: str, spec: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        md5, size = figshare.get_file_hash_and_size(path)
        digest = file_digest(path)
        if spec and (md5, size, digest) != (spec["md5"], spec["size"], spec["sha256"]):
            raise ValueError(f"{dest_name}: migration output mismatch")
        if not self.dry_run:
            try:
                dest = resolve_artifact_path(self.model.artifact_dir, dest_name)
            except FileNotFoundError:  # confinement checked before creating anything
                dest = artifact_path(dest_name)
                with atomic_output_path(dest, overwrite=False) as tmp:
                    shutil.copyfile(path, tmp)
            if file_digest(dest) != digest:
                raise ValueError(
                    f"Existing geometry artifact conflicts with {dest_name}"
                )
            self.hashes[dest_name] = digest
        return dict(name=dest_name, md5=md5, size=size)

    def migrate(self, manifest: ReviewedFiles) -> None:
        """Install the three reviewed files together or verify a completed retry."""
        model_dir = self.model.artifact_dir
        geo = manifest.files["geometry"][model_dir]
        sym = manifest.files["symmetry"][model_dir]
        if geo["ids_sha256"] != sym["ids_sha256"]:
            raise ValueError("Geometry and symmetry migration inputs disagree")

        original = geo["source"]
        name = original["name"]
        target = _indexed_name(name, original["sha256"])
        sources = sym["sources"]
        if set(sources) != set(ANALYSES):
            raise ValueError("Incomplete migration sources")
        paired = paired_symmetry_name(
            {prec: sources[symprec_key(prec)]["name"] for prec in SYMPRECS}
        )
        outputs = {**geo["outputs"], ANALYSES[0]: sym["output"]}
        names = {
            "pred_file": name,
            "index_file": geo_index_path(name),
            ANALYSES[0]: paired,
        }
        if {key: spec["name"] for key, spec in outputs.items()} != names:
            raise ValueError(f"{name}: unexpected migration path")

        # A retry checks the installed generation instead of requiring old inputs.
        indexed = "index_file" in self.prior
        destinations = names | {
            "pred_file": target,
            "index_file": geo_index_path(target),
        }
        expected = outputs if indexed else {"pred_file": original, **sources}
        for key, spec in expected.items():
            ref = self.prior[key]
            self._local(ref)
            filename = destinations[key] if indexed else spec["name"]
            if (
                figshare.file_identity(ref) != (filename, spec["md5"], spec["size"])
                or self.hashes[filename] != spec["sha256"]
                or (not indexed and ref.get("url") != spec["url"])
            ):
                raise ValueError(f"{key}: migration source or output mismatch")
        for key, spec in outputs.items():
            self.prepared[key] = (
                dict(self.prior[key])
                if indexed
                else self._stage(manifest.path(spec), destinations[key], spec)
            )

        # A cold retry must resolve the index before trying to open it.
        stream = (
            artifact_path(target) if indexed else manifest.path(outputs["pred_file"])
        )
        index = read_geo_opt_index(stream)
        if (
            index["source_sha256"] != original["sha256"]
            or index["source_url"] != original["url"]
            or index["ids_sha256"] != geo["ids_sha256"]
        ):
            raise ValueError(f"{name}: migration source digest mismatch")
        if indexed and (
            self.prior[ANALYSES[0]] != self.prior[ANALYSES[1]]
            or self.prior.get("analysis_input_md5") != self.prior["pred_file"]["md5"]
        ):
            raise ValueError("Expected one shared symmetry Parquet reference")
        self.prepared[ANALYSES[1]] = dict(self.prepared[ANALYSES[0]])
        self.prepared["format_version"] = GEO_OPT_SCHEMA
        self.prepared["analysis_input_md5"] = self.prepared["pred_file"]["md5"]

    def predictions(self, copies: list[dict[str, Any]]) -> None:
        """Verify indexed files or compact a new verbose submission once."""
        pred = self.prior["pred_file"]
        name = pred["name"]
        archived = bool(pred.get("md5")) and any(
            copy["computed_md5"] == pred["md5"] for copy in copies
        )
        if "index_file" in self.prior:
            self._local(self.prior["index_file"])
            path = self._local(pred)
            historical = archived and is_historical_geometry(
                self.prior, path, lifecycle=self.lifecycle
            )
            verify_geo_opt_file(path, historical=historical)
            for key in ("pred_file", "index_file"):
                self.prepared[key] = dict(self.prior[key])
            return
        if archived:
            raise ValueError(f"{name}: published original requires --geometry-manifest")
        source = self._local(pred)
        target = _indexed_name(name, self.hashes[name])
        with tempfile.TemporaryDirectory() as tmp_dir:
            compact = f"{tmp_dir}/{posixpath.basename(name)}"
            index = compact_geo_opt_file(source, compact)
            if (
                index["source_sha256"] != self.hashes[name]
                or file_digest(source) != self.hashes[name]
            ):
                raise RuntimeError(f"{source} changed during conversion")
            self.prepared["format_version"] = GEO_OPT_SCHEMA
            self.prepared["pred_file"] = self._stage(compact, target)
            self.prepared["index_file"] = self._stage(
                geo_index_path(compact), geo_index_path(target)
            )

    def analyses(self) -> None:
        """Only archive the shared Parquet generated from this prediction."""
        pred = self.prior["pred_file"]
        if "pred_file" not in self.prepared and os.path.isfile(
            artifact_path(pred["name"])
        ):
            self._local(pred)
        input_md5 = pred.get("md5") or file_digest(self._local(pred), "md5")
        if self.prior.get("analysis_input_md5") != input_md5:
            raise ValueError(
                "Recompute symmetry for the current geometry before archiving"
            )
        first, second = (self.prior[key] for key in ANALYSES)
        if first != second or not first["name"].endswith(".parquet"):
            raise ValueError("Expected one shared symmetry Parquet reference")
        if not first.get("md5") or not first.get("size"):
            raise ValueError("Missing scored symmetry checksum or size")
        path = self._local(first)
        for prec in SYMPRECS:
            read_symmetry_file(path, prec)
        self.prepared.update({key: dict(first) for key in ANALYSES})

    def prepare(
        self,
        file_type: str,
        copies: list[dict[str, Any]],
        manifest: ReviewedFiles | None,
    ) -> None:
        """Only reviewed migrations may replace the published CSV pair."""
        pred = self.prior["pred_file"]
        geo_index_ref(self.prior)
        analyses = self.prior.keys() & set(ANALYSES)
        analyze = file_type in {"all", "analysis"} and bool(analyses)
        if analyze and len(analyses) != len(ANALYSES):
            raise ValueError("Recompute both symmetry precisions before archiving")
        if manifest:
            if (
                self.lifecycle not in {"active", "superseded"}
                or file_type != "all"
                or not analyses
            ):
                raise ValueError("Incomplete geometry migration")
            self.migrate(manifest)
            return
        if file_type in {"all", "pred"}:
            self.predictions(copies)
        if analyze:
            self.analyses()
        # A conversion changes the prediction bytes. Keep any valid score binding.
        if "pred_file" in self.prepared and (
            analyze
            or (pred.get("md5") and self.prior.get("analysis_input_md5") == pred["md5"])
        ):
            self.prepared["analysis_input_md5"] = self.prepared["pred_file"]["md5"]

    def apply(self, section: dict[str, Any]) -> None:
        """Insert companion refs together without replacing analysis scores."""
        for key, ref in self.prepared.items():
            if key in ANALYSES:
                section[key]["analysis_file"] = ref
            else:
                section[key] = ref

    def check_refs(self, section: dict[str, Any], *, published: bool = False) -> None:
        """Reject a new file generation even if the remote hashes still match."""
        expected = self.prior | self.prepared if published else self.prior
        if _geo_refs(section) != expected:
            raise RuntimeError("Geometry file refs changed during the upload, rerun it")
        for name, digest in self.hashes.items():
            if file_digest(artifact_path(name)) != digest:
                raise RuntimeError(f"Geometry file changed during the upload: {name}")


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
        if task == "geo_opt" and (prior := _geo_refs(metric_data)):
            if not (pred := prior.get("pred_file")):
                raise ValueError("Missing geometry for symmetry analysis")
            geometry = GeometryArchive(
                model, dry_run, prior, model_data.get("lifecycle")
            )
            geometry.prepare(
                file_type, article_files.get(pred["name"], []), geometry_manifest
            )
            if geometry.prepared:
                geometries[model.yaml_path] = geometry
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
            ref = reduce(operator.getitem, key_parts, metric_data)
            prior_ref = dict(ref)
            md5 = ref.get("md5", "")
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
            files = updated_files if filename in article_files else new_files
            archived = by_md5.get(md5)
            if not archived:
                try:
                    file_path, md5, size = _local_file(model, ref, dry_run=dry_run)
                except FileNotFoundError:
                    if not dry_run:
                        raise
                    action = (
                        "upload verified conversion"
                        if is_geometry
                        else f"fetch {ref.get('url')}"
                    )
                    files[filename] = (action, model)
                    delete_copies(filename)
                    continue
                archived = by_md5.get(md5)
            if (prior_md5 := ref_md5s.setdefault(filename, md5)) != md5:
                raise ValueError(
                    f"{model.name} {filename}: md5 {md5} != {prior_md5} "
                    "declared by another ref to the same file"
                )
            if archived:
                file_id, size = archived["id"], archived["size"]
                if is_geometry and ref.get("size", size) != size:
                    raise ValueError(
                        f"{filename}: archived size differs from local file"
                    )
                delete_copies(filename, keep=archived)
                if filename not in new_files and filename not in updated_files:
                    files = skipped_files
            elif dry_run:
                delete_copies(filename)
                if filename not in updated_files:
                    files[filename] = (f"upload {file_path}", model)
                continue
            else:
                file_id = figshare.upload_file(
                    article_id, file_path, filename, md5=md5, size=size
                )
                delete_copies(filename)
                article_files[filename] = [
                    dict(id=file_id, computed_md5=md5, size=size)
                ]
            file_url = f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}"
            if filename not in new_files and filename not in updated_files:
                files[filename] = (file_url, model)
            ref.update(url=file_url, size=size, md5=md5)
            if task == "geo_opt":
                selected[file_id] = figshare.file_identity(ref)
            if not is_geometry and ref != prior_ref:
                changes = dict(url=file_url, size=size, md5=md5)
                ref_updates.setdefault(model.yaml_path, []).append(
                    (key_parts, prior_ref, changes)
                )

    # offered once all refs are known, so a file a ref points to is never deleted
    if task != "geo_opt" and (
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

    for heading, files in (
        ("Newly added", new_files),
        ("Updated", updated_files),
        ("Skipped (already exists with same hash)", skipped_files),
    ):
        print(f"{heading}: {len(files)}")
        for filename, (url, model) in files.items():
            print(f"  {model.name} {filename}: {url}")
    print(f"Deleted: {sum(map(len, deleted_files.values()))} copies")
    for filename, file_ids in deleted_files.items():
        print(f"  {filename}: {file_ids}")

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
        superseded = (
            (archive.prior[key], archive.prepared[key])
            for archive in geometries.values()
            for key in ANALYSES
            if archive.prior[key]["name"].endswith(".csv.gz")
        )
        figshare.publish_reviewed_files(
            article_id,
            selected,
            replaced,
            superseded=superseded if geometry_manifest else None,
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

    if geometry_manifest:
        if args.tasks not in (None, ["geo_opt"]) or args.file_type != "all":
            parser.error("--geometry-manifest requires the complete geo_opt task")
        args.tasks = ["geo_opt"]
        eligible = [
            model
            for model in Model
            if model.artifact_dir in geometry_manifest.files["geometry"]
        ]
        names = process_exclusion_prefixes(
            args.models, [model.name for model in eligible]
        )
    else:
        args.tasks = process_exclusion_prefixes(args.tasks or [], list(modeling_tasks))
        names = process_exclusion_prefixes(
            args.models,
            [model.name for model in Model],
            [model.name for model in Model.active()],
        )
    args.models = [Model[name] for name in names]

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
