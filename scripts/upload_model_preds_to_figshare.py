"""Upload model prediction files for different modeling tasks and different models to
Figshare articles via API.

Creates/updates one Figshare article per task holding energy predictions, ML-relaxed
structures and symmetry analysis files for all Matbench Discovery models. Relaxed
structures are archived in the indexed format of matbench_discovery.relaxed_structures,
which scripts/ingest_model.py converts submissions to.
"""

import operator
import os
import posixpath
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
    file_digest,
)
from matbench_discovery.enums import Model
from matbench_discovery.model_yaml import (
    file_lock,
    iter_file_refs,
    round_trip_yaml,
    symprec_key,
    update_yaml_file,
    validate_artifact_path,
)
from matbench_discovery.relaxed_structures import (
    geo_index_ref,
    material_ids_sha256,
    read_geo_opt_index,
    verify_geo_opt_file,
)
from matbench_discovery.remote import figshare
from matbench_discovery.remote.download import resolve_verified_file
from matbench_discovery.symmetry_files import SYMPRECS, verify_symmetry_file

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


@dataclass
class GeometryArchive:
    """One atomic YAML change, guarded by both the original refs and local bytes."""

    model: Model
    dry_run: bool
    prior: dict[str, Any]
    prepared: dict[str, Any] = field(default_factory=dict)
    hashes: dict[str, str] = field(default_factory=dict)  # keyed by POSIX artifact name

    def _local(self, ref: dict[str, Any]) -> tuple[str, dict[str, Any]]:
        """Pin verified bytes without changing the prior YAML reference."""
        path, md5, size = _local_file(self.model, ref, dry_run=self.dry_run)
        self.hashes[ref["name"]] = file_digest(path)
        return path, dict(ref, md5=md5, size=size)

    def analyses(self, input_md5: str, ids_sha256: str) -> None:
        """Only archive the shared Parquet generated from this prediction, with rows
        in the order of its geometry index.
        """
        if self.prior.get("analysis_input_md5") != input_md5:
            raise ValueError(
                "Recompute symmetry for the current geometry before archiving"
            )
        first, second = (self.prior[key] for key in ANALYSES)
        if first != second or not first["name"].endswith(".parquet"):
            raise ValueError("Expected one shared symmetry Parquet reference")
        if not first.get("md5") or not first.get("size"):
            raise ValueError("Missing scored symmetry checksum or size")
        path, _ = self._local(first)
        if material_ids_sha256(verify_symmetry_file(path)) != ids_sha256:
            raise ValueError(
                "Symmetry rows differ from the geometry order, rescore with "
                "scripts/evals/geo_opt.py --overwrite"
            )
        self.prepared.update({key: dict(first) for key in ANALYSES})

    def prepare(self, file_type: str) -> None:
        """Check indexed predictions and the analyses scored from them."""
        if geo_index_ref(self.prior) is None:
            raise ValueError(
                f"Convert {self.model.label} geometry with scripts/ingest_model.py "
                "before archiving"
            )
        pred = self.prior["pred_file"]
        analyses = self.prior.keys() & set(ANALYSES)
        analyze = file_type in {"all", "analysis"} and bool(analyses)
        if analyze and len(analyses) != len(ANALYSES):
            raise ValueError("Recompute both symmetry precisions before archiving")
        _, index = self._local(self.prior["index_file"])
        if file_type in {"all", "pred"}:
            path, pred = self._local(pred)
            ids_sha256 = verify_geo_opt_file(path)["ids_sha256"]
            self.prepared.update(pred_file=pred, index_file=index)
        else:  # analysis-only uploads need the index, not the prediction stream
            stream = artifact_path(pred["name"])
            ids_sha256 = read_geo_opt_index(stream, size=pred.get("size"))["ids_sha256"]
            if analyze and (not pred.get("md5") or os.path.isfile(stream)):
                _, pred = self._local(pred)
        if analyze:
            self.analyses(pred["md5"], ids_sha256)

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
    file_type: Literal["all", "analysis", "force", "phonon", "pred", "rollout"] = "all",
    force_reupload: bool = False,
    interactive: bool = True,
    draft: bool = False,
) -> None:
    """Update or create a Figshare article for a modeling task. With draft, uploads
    stay unpublished: their URLs go live once a run without it publishes the article.
    """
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
        label = task_info["label"]
        article_id = figshare.create_article(
            title=f"Matbench Discovery - Model Predictions for {label}",
            description="This dataset contains model predictions from various models "
            f"evaluated on the Matbench Discovery benchmark for the {label.lower()} "
            f"task.\n\nTask description: {task_info['description']}\n\nFor more "
            "information about the benchmark and models, visit: "
            "https://github.com/janosh/matbench-discovery.",
            keywords=[*pyproject["keywords"], f"task-{label}"],
        )
        print(
            f"\n⚠️ Created new Figshare article for {task=} with {article_id=}"
            f"\nSet figshare.MODEL_PRED_ARTICLE_IDS[{task!r}] to this ID!"
        )

    article_url = f"{figshare.ARTICLE_URL_PREFIX}/{article_id}"
    print(f"Now updating article at {article_url}")

    # dry runs without an article use placeholder ID 0, which has no files to list
    article_files = figshare.article_files_by_name(article_id) if article_id else {}
    print(f"Found {len(article_files)} existing file names:")
    rollouts_id = figshare.MD_ROLLOUTS_ARTICLE_ID
    archived_rollouts = (
        figshare.article_files_by_name(rollouts_id, published=True)
        if task == "md"
        else {}
    )
    # a forced re-upload replaces the copies archived before this run, not its own
    replaced_ids = (
        {copy["id"] for copies in article_files.values() for copy in copies}
        if force_reupload
        else set()
    )

    # model YAML -> (ref path, ref as uploaded, url/size/md5), written only after a
    # successful publish (or draft upload)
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

    # geo_opt replaces published files only on publishing, unpublished ones right away
    published = (
        figshare.article_files_by_name(article_id, published=True)
        if draft and task == "geo_opt"
        else {}
    )
    published_ids = {copy["id"] for copies in published.values() for copy in copies}

    def delete_copies(filename: str, keep: dict[str, Any] | None = None) -> None:
        """Delete the draft's copies of filename except keep: a name identifies one
        file, so a replaced or duplicate copy never stays next to the current one.
        """
        for copy in article_files.pop(filename, []):
            if copy is keep:
                article_files[filename] = [keep]
            else:  # dry runs only report what they would delete
                if not dry_run and (
                    task != "geo_opt" or (draft and copy["id"] not in published_ids)
                ):
                    figshare.delete_file(article_id, copy["id"])
                deleted_files.setdefault(filename, []).append(copy["id"])

    for model in tqdm(models):
        with open(model.yaml_path, encoding="utf-8") as file:
            model_data = round_trip_yaml.load(file)

        metrics = model_data.get("metrics") or {}
        metric_data = metrics.get(task) or {}

        geometry = None
        if (
            task == "geo_opt"
            and file_type in {"all", "analysis", "pred"}
            and (prior := _geo_refs(metric_data))
        ):
            if "pred_file" not in prior:
                raise ValueError("Missing geometry for symmetry analysis")
            geometry = GeometryArchive(model, dry_run, prior)
            geometry.prepare(file_type)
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
            ref_id = str(ref.get("url", "")).rsplit("/", 1)[-1]
            # archived copies by content: the one the ref points to wins over other
            # same-content copies, then the newest (later entries overwrite earlier)
            # (copies Figshare hasn't hashed yet match nothing)
            by_md5 = {
                copy["computed_md5"]: copy
                for copy in sorted(
                    article_files.get(filename, [])
                    + archived_rollouts.get(filename, []),
                    key=lambda copy: (str(copy["id"]) == ref_id, copy["id"]),
                )
                if copy["id"] not in replaced_ids and copy["computed_md5"]
            }
            files = updated_files if filename in article_files else new_files
            if archived := by_md5.get(ref.get("md5")):
                md5, size = archived["computed_md5"], archived["size"]
            else:
                try:
                    _, md5, size = _local_file(model, ref, dry_run=dry_run)
                except FileNotFoundError:
                    if not dry_run:
                        raise
                    files[filename] = (f"fetch {ref.get('url')}", model)
                    delete_copies(filename)
                    continue
                archived = by_md5.get(md5)
            if (prior_md5 := ref_md5s.setdefault(filename, md5)) != md5:
                raise ValueError(
                    f"{model.name} {filename}: md5 {md5} != {prior_md5} "
                    "declared by another ref to the same file"
                )
            if archived:
                file_id = archived["id"]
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
                    files[filename] = (f"upload {artifact_path(filename)}", model)
                continue
            else:
                file_id = figshare.upload_file(
                    article_id, artifact_path(filename), filename, md5=md5, size=size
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
                selected[file_id] = (filename, md5, size)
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
    if draft:
        print(f"Left all changes in the draft of {article_url}, not published")
    elif task == "geo_opt":
        replaced = {file_id for ids in deleted_files.values() for file_id in ids}
        figshare.publish_reviewed_files(article_id, selected, replaced)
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
                # re-added in order, as the evals write a new url before the size
                for key in changes:
                    ref.pop(key, None)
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
        "--draft",
        action="store_true",
        help="Upload and write the file URLs, but leave the articles unpublished. Run "
        "again without it, with every drafted model, to publish one version per "
        "article. Until then, any other run without it on the same article publishes "
        "the draft, too.",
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
        choices=["all", "analysis", "force", "phonon", "pred", "rollout"],
        default="all",
        help="Type of files to upload: analysis, force, phonon, pred, rollout or all",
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
    args = parser.parse_args(raw_args)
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
                draft=args.draft,
            )
        except Exception as exc:  # name the failing task, then re-raise
            exc.add_note(f"Upload failed for {task=}")
            raise

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
