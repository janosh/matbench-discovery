"""Upload model prediction files for different modeling tasks and different models to
Figshare articles via API.

Creates/updates one Figshare article per task holding energy predictions, ML-relaxed
structures and symmetry analysis files for all Matbench Discovery models.
"""

import operator
import os
import posixpath
import tomllib
from collections.abc import Sequence
from functools import reduce
from typing import Any, Literal

import yaml
from tqdm import tqdm

from matbench_discovery import PKG_DIR, ROOT
from matbench_discovery.cli import cli_parser, models_arg, parse_cli_args
from matbench_discovery.data import (
    iter_file_refs,
    round_trip_yaml,
    validate_artifact_path,
)
from matbench_discovery.enums import Model, resolve_verified_file
from matbench_discovery.remote import figshare

with open(f"{ROOT}/pyproject.toml", mode="rb") as toml_file:
    pyproject = tomllib.load(toml_file)["project"]


def process_exclusion_prefixes(items: list[str], all_items: list[str]) -> list[str]:
    """Apply ``!`` exclusions to explicit items or all items; unknown names error."""
    if unknown := {item.removeprefix("!") for item in items} - {*all_items}:
        cli_parser.error(f"unknown names {sorted(unknown)}")
    include_items = [item for item in items if not item.startswith("!")]
    excluded_items = {item[1:] for item in items if item.startswith("!")}
    # explicit inclusions win; otherwise start from all items minus the exclusions
    return [item for item in include_items or all_items if item not in excluded_items]


def get_article_metadata(task_info: dict[str, Any]) -> dict[str, Sequence[object]]:
    """Get metadata for creating a new Figshare article for a modeling task."""
    return {
        "title": f"Matbench Discovery - Model Predictions for {task_info['label']}",
        "description": f"""
        This dataset contains model predictions from various models evaluated on the
        Matbench Discovery benchmark for the {task_info["label"].lower()} task.

        Task description: {task_info["description"]}

        For more information about the benchmark and models, visit:
        https://github.com/janosh/matbench-discovery.
        """.strip(),
        "defined_type": "dataset",
        "tags": [*pyproject["keywords"], f"task-{task_info['label']}"],
        "categories": list(figshare.CATEGORIES),
    }


def resolve_artifact_path(
    model_yaml_path: str,
    relative_file_path: str,
    root_dir: str = ROOT,
) -> str:
    """Resolve an artifact file confined to its model-owned directory.

    validate_artifact_path checks the path lexically (relative, inside the model's
    directory, canonical filename); the realpath check adds what only the filesystem
    can tell: a symlink inside the model directory pointing elsewhere.
    """
    yaml_rel = os.path.relpath(model_yaml_path, root_dir).replace(os.sep, "/")
    model_dir = os.path.splitext(yaml_rel)[0]
    validate_artifact_path(relative_file_path, model_dir)
    file_path = os.path.abspath(f"{root_dir}/{relative_file_path}")
    real_model_dir = os.path.realpath(f"{root_dir}/{model_dir}")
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


def update_one_modeling_task_article(
    task: str,
    models: list[Model],
    *,
    modeling_tasks: dict[str, dict[str, str]],
    dry_run: bool = False,
    file_type: Literal["all", "analysis", "force", "phonon", "pred"] = "all",
    force_reupload: bool = False,
    interactive: bool = True,
) -> None:
    """Update or create a Figshare article for a modeling task."""
    if (task_info := modeling_tasks.get(task)) is None:
        raise KeyError(
            f"Missing task metadata for {task!r}. "
            f"Available tasks: {list(modeling_tasks)}"
        )
    # uploads go to the task's newest article; older ones (full: Figshare caps an
    # article's versions) are only searched for files that are already archived
    article_ids = figshare.MODEL_PRED_ARTICLE_IDS[task]
    article_id = article_ids[-1] if article_ids else None
    article_is_new = False

    if article_id is not None and (article := figshare.get_article(article_id)):
        print(f"\nFound existing article for {task=} with ID {article_id}")
        # fail before any upload: files added to a full article can never publish
        if (n_versions := article["version"]) >= figshare.MAX_ARTICLE_VERSIONS:
            raise RuntimeError(
                f"Article {article_id} for {task=} is at Figshare's cap of "
                f"{n_versions} versions: append a '(part N)' continuation to "
                f"figshare.MODEL_PRED_ARTICLE_IDS[{task!r}]"
            )
    elif article_id is not None:
        print(f"\nArticle {article_id} for {task=} not found")
        article_id = None

    if article_id is None:
        if dry_run:
            print(f"\nWould create new article for {task=}")
            article_id = 0
        else:
            article_id = figshare.create_article(get_article_metadata(task_info))
            article_is_new = True
            print(
                f"\n⚠️ Created new Figshare article for {task=} with {article_id=}"
                f"\nAppend this ID to figshare.MODEL_PRED_ARTICLE_IDS[{task!r}]!"
            )

    article_url = f"{figshare.ARTICLE_URL_PREFIX}/{article_id}"
    print(f"Now updating article at {article_url}")

    if dry_run:
        print("\nDry run mode - no files will be uploaded")

    # dry runs without an article use placeholder ID 0, which has no files to list
    article_files = figshare.get_existing_files(article_id) if article_id else {}
    # a file archived in any of the task's articles counts as uploaded (newest wins);
    # an older article is full, so only its published files are archived: uploads
    # left in its draft can never be published
    existing_files = {
        name: data
        for older_id in article_ids[:-1]
        for name, data in figshare.get_existing_files(older_id, published=True).items()
    } | article_files
    print(f"Found {len(existing_files)} existing files:")
    for idx, (file_name, file_data) in enumerate(existing_files.items(), start=1):
        print(f"{idx}. {file_name}: {file_data.get('id')}")

    yaml_writes: list[tuple[str, Any]] = []  # dumped only after a successful publish
    # all keyed by filename; values are (url, model) except deleted_files -> file id
    skipped_files: dict[str, tuple[str, Model]] = {}  # already uploaded, same hash
    updated_files: dict[str, tuple[str, Model]] = {}  # re-uploaded
    new_files: dict[str, tuple[str, Model]] = {}  # didn't exist before
    deleted_files: dict[str, int] = {}

    for model in tqdm(models):
        if not os.path.isfile(model.yaml_path):
            print(
                f"Warning: missing model metadata file {model.yaml_path}, skipping..."
            )
            continue

        with open(model.yaml_path, encoding="utf-8") as file:
            model_data = round_trip_yaml.load(file)

        metrics = model_data.get("metrics") or {}
        metric_data = metrics.get(task) or {}

        # Ingestion schema-validates model YAMLs before archival, so malformed FileRefs
        # intentionally fail fast here rather than being silently skipped.
        for key_parts, rel_file_path in iter_file_refs(metric_data):
            if file_type != "all" and key_parts[-1] != f"{file_type}_file":
                continue
            # archive exactly the declared content: a ref (with md5) already in a
            # project article is recorded as is, else fetched from its current URL
            # when missing locally (never skipped, which left it on the submitter's
            # account). A ref without md5 is new content (e.g. a derived sidecar)
            ref = reduce(operator.getitem, key_parts, metric_data)
            declared_md5 = ref.get("md5")
            filename = posixpath.normpath(rel_file_path)  # its Figshare name
            archived = {} if force_reupload else existing_files.get(filename, {})
            file_hash = file_size = None
            if not declared_md5 or archived.get("computed_md5") != declared_md5:
                try:  # validates the path before anything is written to it
                    file_path = resolve_artifact_path(model.yaml_path, rel_file_path)
                except FileNotFoundError:
                    if dry_run:
                        continue
                    resolve_verified_file(
                        f"{ROOT}/{rel_file_path}",
                        url=ref.get("url"),
                        label=f"{model.name} {task}",
                        md5=declared_md5,
                    )
                    file_path = resolve_artifact_path(model.yaml_path, rel_file_path)
                # the hash feeds the archived check (bypassed when forcing) and the
                # upload (skipped on dry runs): a forced dry run needs neither
                if not (dry_run and force_reupload):
                    file_hash, file_size = figshare.get_file_hash_and_size(file_path)
                if declared_md5 and file_hash not in (None, declared_md5):
                    raise ValueError(
                        f"{model.name} {rel_file_path}: local md5 {file_hash} != "
                        f"declared {declared_md5}; delete it to archive the declared "
                        "file, or drop md5 from the ref to publish the local one"
                    )
            md5 = declared_md5 or file_hash
            if md5 and archived.get("computed_md5") == md5:
                file_url = f"{figshare.DOWNLOAD_URL_PREFIX}/{archived['id']}"
                skipped_files[filename] = (file_url, model)
                ref.update(url=file_url, size=archived["size"], md5=md5)
                continue
            if dry_run:
                continue

            # only the newest article is ours to edit: older ones can't publish
            if similar_files := figshare.find_similar_files(filename, article_files):
                print(f"\nFound similar files for {filename}:")
                for idx, (similar_name, similar_id) in enumerate(
                    similar_files, start=1
                ):
                    print(f"{idx}. {similar_name} (ID: {similar_id})")

                if not interactive:
                    print("Skipping deletion of similar files (non-interactive mode)")
                elif (
                    input("Delete these files before uploading? [y/N] ").lower() == "y"
                ):
                    for similar_name, similar_id in similar_files:
                        figshare.delete_file(article_id, similar_id)
                        deleted_files[similar_name] = similar_id
                        # keep local view in sync to classify uploads correctly
                        existing_files.pop(similar_name, None)
                        article_files.pop(similar_name, None)
                        print(f"Deleted similar file: {similar_name}")

            file_existed = filename in existing_files
            file_id, _was_uploaded = figshare.upload_file_if_needed(
                article_id,
                file_path,
                file_name=filename,
                force_reupload=force_reupload,
                # a forced re-upload may only delete from the newest article
                existing_files=article_files,
                file_hash=file_hash,
            )
            file_url = f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}"
            (updated_files if file_existed else new_files)[filename] = (file_url, model)
            ref.update(url=file_url, size=file_size, md5=file_hash)

        if not dry_run:  # persisted only once the URLs are published (see below)
            yaml_writes.append((model.yaml_path, model_data))

    new_models = {model.name for _, model in new_files.values()}
    updated_models = {model.name for _, model in updated_files.values()}

    print(f"Newly added: {len(new_files)} [{', '.join(new_models)}]")
    print(f"Updated: {len(updated_files)} [{', '.join(updated_models)}]")
    print(f"Skipped (already exists with same hash): {len(skipped_files)}")
    print(f"Deleted: {len(deleted_files)}")
    for idx, (filename, file_id) in enumerate(deleted_files.items(), start=1):
        print(f"{idx}. {filename}: {file_id}")
    for heading, files in (
        ("Newly added files", new_files),
        ("Updated files", updated_files),
        ("Skipped files (already exist with same hash)", skipped_files),
    ):
        if files:
            print(f"\n{heading}:")
            for idx, (filename, (url, model)) in enumerate(files.items(), start=1):
                print(f"{idx}. {model.name} {filename}: {url}")

    # file IDs, not names: a draft re-upload keeps its name but gets a new ID. This
    # also publishes uploads or deletions a failed earlier run left in the draft
    if article_is_new:  # needs manual review before its first publish
        print(f"\n⚠️ Review new article {article_url} and publish it manually.")
    elif not dry_run and {file["id"] for file in article_files.values()} != {
        file["id"]
        for file in figshare.get_existing_files(article_id, published=True).values()
    }:
        print(f"\nDraft differs from the published version. Publishing {article_url}")
        figshare.publish_article(article_id)
    for yaml_path, model_data in yaml_writes:
        with open(yaml_path, mode="w", encoding="utf-8") as file:
            round_trip_yaml.dump(model_data, file)


def main(raw_args: Sequence[str] | None = None) -> int:
    """Upload selected model prediction artifacts to Figshare."""
    with open(f"{PKG_DIR}/modeling-tasks.yml", encoding="utf-8") as file:
        modeling_tasks = yaml.safe_load(file)
    # 'cps' is a dynamic metric with changing weights, nothing to archive
    modeling_tasks.pop("cps", None)

    figshare_group = cli_parser.add_argument_group(
        "figshare", "Arguments for Figshare upload functionality"
    )
    figshare_group.add_argument(
        "--tasks",
        nargs="+",
        type=str,
        default=list(modeling_tasks),
        help="Space-separated list of modeling tasks to update. Defaults to all tasks. "
        "Prefix with '!' to exclude. Note: exclamation mark needs to be "
        "backslash-escaped in shell.",
    )
    figshare_group.add_argument(
        "--file-type",
        choices=["all", "analysis", "force", "phonon", "pred"],
        default="all",
        help="Type of files to upload: analysis, force, phonon, pred or all (default)",
    )
    figshare_group.add_argument(
        "--force-reupload",
        action="store_true",
        help="Force reupload of files even if they already exist with the same hash",
    )
    figshare_group.add_argument(
        "--no-interactive",
        action="store_true",
        default=False,
        help="Disable interactive prompts for file deletion (files will be skipped)",
    )

    models_arg.type = str
    models_arg.choices = None
    models_arg.default = [model.name for model in Model.active()]
    args = parse_cli_args(raw_args)

    args.tasks = process_exclusion_prefixes(args.tasks, list(modeling_tasks))
    processed_models = process_exclusion_prefixes(
        args.models, [model.name for model in Model]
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
            )
        except Exception as exc:  # name the failing task, then re-raise
            exc.add_note(f"Upload failed for {task=}")
            raise

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
