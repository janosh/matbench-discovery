"""Update Matbench Discovery Data Files Figshare article via API."""

import argparse
import json
import os
from collections.abc import Mapping, Sequence
from typing import Any

from tqdm import tqdm

from matbench_discovery import (
    DEFAULT_CACHE_DIR,
    PKG_DIR,
    SITE_FIG_DATA,
    atomic_output_path,
    file_digest,
)
from matbench_discovery.enums import DataFiles
from matbench_discovery.model_yaml import file_lock, round_trip_yaml
from matbench_discovery.remote import figshare

# in bytes, larger files must be uploaded manually to avoid timeouts
MAX_FILE_SIZE = 500 * 1024**2
# A routine cache sync must never replace a benchmark input with different bytes.
PINNED_REFERENCES = (
    DataFiles.wbm_initial_atoms,
    DataFiles.wbm_relaxed_atoms,
    DataFiles.dynamat_v1_0_md_trajectories,
)


def upload_missing(
    article_id: int, files: Mapping[str, tuple[str, str, int]], *, dry_run: bool
) -> tuple[dict[int, figshare.FileIdentity], set[int]]:
    """Upload each file whose content the article lacks under its Figshare name.

    Args:
        article_id (int): ID of the Figshare article to upload to.
        files (Mapping[str, tuple[str, str, int]]): Figshare names mapped to local
            path, MD5 and size in bytes. The path is only read for missing files.
        dry_run (bool): Only print planned uploads.

    Returns:
        tuple[dict[int, figshare.FileIdentity], set[int]]: Arguments for
            publish_reviewed_files: files by remote ID, without ones too large to
            upload (or missing in a dry run), and the IDs of the copies they replace.
    """
    copies_by_name = figshare.article_files_by_name(article_id)
    print(f"Found {len(copies_by_name)} existing file names on Figshare")
    remote_ids = {
        (name, copy["computed_md5"]): copy["id"]
        for name, copies in copies_by_name.items()
        for copy in reversed(copies)  # the first of several equal copies wins
    }
    # Check every upload before changing anything on the article.
    for name, (path, *identity) in files.items():
        if (name, identity[0]) not in remote_ids and (
            figshare.get_file_hash_and_size(path) != tuple(identity)
        ):
            raise ValueError(f"{path} differs from its recorded MD5 or size")

    selected: dict[int, figshare.FileIdentity] = {}
    replaced: set[int] = set()
    for name, (path, md5, size) in tqdm(files.items()):
        if (file_id := remote_ids.get((name, md5))) is None:
            if size > MAX_FILE_SIZE:
                print(
                    f"\n⚠️  Skipping {name} ({size / 1024**2:.1f} MB), over the "
                    f"{MAX_FILE_SIZE / 1024**2:.0f} MB limit. Upload it manually at "
                    f"https://figshare.com/account/articles/{article_id} and rerun"
                )
                continue
            action = "[dry-run] Would upload" if dry_run else "Uploading"
            print(f"\n{action} {path} as {name!r}")
            if dry_run:
                continue
            file_id = figshare.upload_file(article_id, path, name, md5=md5, size=size)
        selected[file_id] = (name, md5, size)
        # Figshare accepts uploads next to a same-name file
        copies = copies_by_name.get(name, [])
        replaced.update(copy["id"] for copy in copies if copy["id"] != file_id)
    return selected, replaced


def main(
    yaml_path: str,
    article_id: int,
    files: Sequence[DataFiles] | None = None,
    *,
    dry_run: bool = False,
) -> None:
    """Keep Data Files Figshare article in sync with data-files.yml file.

    Args:
        yaml_path (str): Path to the YAML file containing the data files.
        article_id (int): ID of the Figshare article to update.
        files (list[DataFiles] | None): Which DataFiles to upload (must exist
            locally). Defaults to all local ones, none of which may then differ from
            their registered checksum.
        dry_run (bool): Only print planned uploads, publishes and YAML writes. Reads
            the remote file listing but changes nothing.
    """
    registry_digest = file_digest(yaml_path)
    with open(yaml_path, encoding="utf-8") as file:
        registry = round_trip_yaml.load(file)

    # Validate every file before touching Figshare so a bad request changes nothing.
    local = {  # a dict dedupes repeated --files
        item: path
        for item in (DataFiles if files is None else files)
        if os.path.isfile(path := f"{DEFAULT_CACHE_DIR}/{item.rel_path}")
    }
    if files is not None and (
        missing := [item.name for item in files if item not in local]
    ):
        raise FileNotFoundError(f"Requested --files missing locally: {missing}")
    if undescribed := [
        item.name for item in local if not registry[item.name].get("description")
    ]:
        raise ValueError(
            f"Add a description for {undescribed} in {yaml_path} before uploading"
        )
    # Figshare names are cache-dir-relative paths (e.g. wbm/x.csv.gz), not basenames
    uploads = {
        item.rel_path: (path, *figshare.get_file_hash_and_size(path))
        for item, path in local.items()
    }

    # A cached copy can predate the registered file, so only --files may replace one.
    if files is None and (
        stale := [
            item.name
            for item in local
            if (md5 := registry[item.name].get("md5"))
            and uploads[item.rel_path][1] != md5
        ]
    ):
        raise ValueError(
            f"Local {stale} differ from their registered checksums. Delete outdated "
            "copies, or name a file with --files to replace its registered version"
        )

    def check_inputs() -> None:
        """Guard the registry and pinned inputs through publication."""
        if file_digest(yaml_path) != registry_digest:
            raise RuntimeError(f"Registry changed during upload: {yaml_path}")
        for item in local.keys() & set(PINNED_REFERENCES):
            if file_digest(local[item], "md5") != registry[item.name].get("md5"):
                raise ValueError(f"{item.name} differs from its registered checksum")

    check_inputs()
    figshare.require_article(article_id, dry_run=dry_run)
    article_url = f"{figshare.ARTICLE_URL_PREFIX}/{article_id}"
    print(f"\nFound existing article {article_url}")
    selected, replaced = upload_missing(article_id, uploads, dry_run=dry_run)
    if dry_run:
        print(f"[dry-run] Would publish {article_url} if its draft changed")
        print(f"[dry-run] Would update {yaml_path}")
        return

    with file_lock(yaml_path):
        check_inputs()
        figshare.publish_reviewed_files(article_id, selected, replaced)
        check_inputs()
        # files skipped as too large keep their registered (md5, url) pair
        entries = {item.rel_path: registry[item.name] for item in local}
        for file_id, (name, md5, _size) in selected.items():
            url = f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}"
            entries[name].update(md5=md5, url=url)
        with (
            atomic_output_path(yaml_path) as temp,
            open(temp, "w", encoding="utf-8") as file,
        ):
            round_trip_yaml.dump(registry, file)


def upload_md_reference_clips(
    manifest_path: str, article_id: int, *, dry_run: bool = False
) -> None:
    """Upload the MD reference clips that scripts/site_payloads/data_page.py wrote to
    the Data Files article, publish it, and record each clip's URL in the manifest.
    Clips whose md5 a remote copy already has reuse that copy.
    """
    with open(manifest_path, encoding="utf-8") as file:
        manifest: dict[str, dict[str, Any]] = json.load(file)
    figshare.require_article(article_id, dry_run=dry_run)
    clips = {
        entry["path"]: (
            f"{DEFAULT_CACHE_DIR}/{entry['path']}",
            entry["md5"],
            entry["size"],
        )
        for entry in manifest.values()
    }
    selected, replaced = upload_missing(article_id, clips, dry_run=dry_run)
    if dry_run:
        print(f"[dry-run] Would publish {article_id=} and update {manifest_path}")
        return
    file_ids = {name: file_id for file_id, (name, *_) in selected.items()}
    for entry in manifest.values():
        # the site fetches clips in the browser, so they need the ndownloader host
        entry["url"] = f"{figshare.NDOWNLOADER_URL_PREFIX}/{file_ids[entry['path']]}"
    figshare.publish_reviewed_files(article_id, selected, replaced)
    with (
        atomic_output_path(manifest_path) as temp,
        open(temp, mode="w", encoding="utf-8") as file,
    ):
        json.dump(manifest, file, indent=2)
        file.write("\n")


def build_parser() -> argparse.ArgumentParser:
    """Build the CLI parser (strict, so typos like --dryrun fail instead of
    silently uploading and publishing).
    """
    parser = argparse.ArgumentParser(
        description="Upload data files to Figshare", allow_abbrev=False
    )
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--files",
        type=DataFiles,
        nargs="+",
        help="DataFiles to upload (must exist locally). Defaults to all local files.",
    )
    parser.add_argument(
        "-n",
        "--dry-run",
        action="store_true",
        help="Print planned uploads/publishes without changing Figshare or the YAML",
    )
    selection.add_argument(
        "--md-clips",
        action="store_true",
        help="Upload the MD reference clips in site/src/figs/md-reference-clips.json "
        "instead of data-files.yml entries",
    )
    return parser


if __name__ == "__main__":
    args = build_parser().parse_args()
    if args.md_clips:
        upload_md_reference_clips(
            f"{SITE_FIG_DATA}/md-reference-clips.json",
            figshare.DATA_FILES_ARTICLE_ID,
            dry_run=args.dry_run,
        )
    else:
        main(
            f"{PKG_DIR}/data-files.yml",
            figshare.DATA_FILES_ARTICLE_ID,
            files=args.files,
            dry_run=args.dry_run,
        )
