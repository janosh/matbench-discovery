"""Helper functions for uploading files to Figshare via their API."""

import difflib
import json
import operator
import os
import re
import time
from collections.abc import Iterable, Mapping, Sequence
from typing import Any, Final

import requests
from tqdm import tqdm

from matbench_discovery import ROOT, file_digest
from matbench_discovery.remote import download

ENV_PATH: Final[str] = f"{ROOT}/site/.env"
# V3 API: "articles" are "items" and item metadata is nested under "fields"
BASE_URL: Final[str] = "https://api.figshare.com/v3"
CLI_TIMEOUT: Final = 30

ARTICLE_URL_PREFIX: Final = "https://figshare.com/articles/dataset"
DOWNLOAD_URL_PREFIX: Final = "https://figshare.com/files"
# serves the file itself to cross-origin and scripted requests, where figshare.com/files
# can answer with a bot check page
NDOWNLOADER_URL_PREFIX: Final = "https://ndownloader.figshare.com/files"
# Figshare article of the benchmark data files. The upload script creates one when
# the ID is None and prints its ID: paste it in here.
DATA_FILES_ARTICLE_ID: Final[int | None] = 22715158
# Figshare caps how many versions an article can publish (support raised it from 50
# in Dec 2026), so bulk maintenance archives all models in one run: one publish per
# article (see scripts/ingest_model.py)
MAX_ARTICLE_VERSIONS: Final = 100
# Model prediction article per modeling task. None makes the upload script create
# the task's article and print its ID.
MODEL_PRED_ARTICLE_IDS: Final[dict[str, int | None]] = {
    "discovery": 28187990,
    "geo_opt": 28642406,
    "phonons": 28347251,
    "diatomics": 28437344,
    "md": 32815880,
}

# category IDs (same in V2 and V3) at https://api.figshare.com/v3/categories
CATEGORIES: Final[dict[int, str]] = {
    25162: "Structure and dynamics of materials",
    25144: "Inorganic materials (incl. nanomaterials)",
    25186: "Cheminformatics and Quantitative Structure-Activity Relationships",
}


def load_figshare_token() -> str:
    """Return the Figshare API token from $FIGSHARE_TOKEN or a figshare_token= line
    in site/.env, read per request so importing this module never needs one.
    """
    token = os.getenv("FIGSHARE_TOKEN", "")
    if not token and os.path.isfile(ENV_PATH):
        with open(ENV_PATH, encoding="utf-8") as file:
            match = re.search(r"^figshare_token=(.*)$", file.read(), flags=re.MULTILINE)
        token = match[1] if match else ""
    if token := token.strip():
        return token
    raise ValueError(
        "No Figshare API token: set FIGSHARE_TOKEN or add a figshare_token=<token> "
        f"line to {ENV_PATH}"
    )


def make_request(
    method: str,
    url: str,
    *,
    data: Mapping[str, object] | bytes | None = None,
    binary: bool = False,
    retry: bool = False,
) -> Any:  # noqa: ANN401
    """Make a token-authorized HTTP request to the Figshare API.

    Args:
        method (str): HTTP method (GET, POST, PUT, DELETE).
        url (str): URL to send the request to.
        data (Mapping | bytes, optional): JSON payload or binary body to send with
            the request. Defaults to None.
        binary (bool, optional): Whether the data is binary. Defaults to False.
        retry (bool, optional): Retry transient errors of a POST too (GET, PUT and
            DELETE always retry). Only for POSTs safe to repeat. Defaults to False.

    Returns:
        Any: Parsed JSON response (dict or list), or raw bytes if not valid JSON.

    Raises:
        HTTPError: If the request fails. Error will contain the response body.
    """
    headers = {"Authorization": f"token {load_figshare_token()}"}
    payload = data if binary or data is None else json.dumps(data)
    # Figshare intermittently 5xxs. Idempotent methods are safe to repeat, POSTs only
    # on opt-in: one creating an article/file may already have succeeded server-side
    retry = retry or method in {"GET", "PUT", "DELETE"}
    for delay in (*download.HTTP_RETRY_DELAYS, None):
        try:
            response = requests.request(
                method, url, headers=headers, data=payload, timeout=CLI_TIMEOUT
            )
            response.raise_for_status()
            break
        except requests.RequestException as exc:
            if isinstance(exc, requests.HTTPError) and exc.response is not None:
                exc.add_note(f"body={exc.response.content.decode(errors='replace')}")
            if delay is None or not retry or not download.is_transient(exc):
                exc.add_note(f"{method} {url}")
                raise
            time.sleep(delay)
    try:
        return json.loads(response.content)
    except ValueError:
        return response.content


def dataset_item_metadata(
    title: str,
    description: str,
    keywords: Sequence[str],
    references: Sequence[str] = (),
) -> dict[str, Any]:
    """V3 create payload of a dataset item. Metadata goes under ``fields``, whose
    unknown names Figshare rejects, e.g. V2's ``tags`` (now ``keywords``) and
    ``references`` (now ``related_materials``).
    """
    fields: dict[str, Any] = {
        "title": title,
        "description": description,
        "keywords": list(keywords),
        "categories": [{"id": category_id} for category_id in CATEGORIES],
    }
    if references:
        fields["related_materials"] = [
            {"identifier": url, "identifier_type": "URL", "relation": "References"}
            for url in references
        ]
    return {"item_type_name": "dataset", "fields": fields}


def create_article(metadata: Mapping[str, Any]) -> int:
    """Create a Figshare item (V3 API: metadata nested under ``fields``) and return
    its ID.
    """
    result = make_request("POST", f"{BASE_URL}/account/items", data=metadata)
    print(f"Created article: {result['location']} titled {metadata['fields']['title']}")
    return result["entity_id"]


def get_file_hash_and_size(file_name: str) -> tuple[str, int]:
    """Get the MD5 hash (Figshare's integrity check) and size in bytes of a file."""
    return file_digest(file_name, "md5"), os.path.getsize(file_name)


def upload_file(
    article_id: int, file_path: str, file_name: str, *, md5: str, size: int
) -> int:
    """Upload a file to Figshare and return the file ID.

    Args:
        article_id (int): ID of the article to upload to.
        file_path (str): Path to the file to upload.
        file_name (str): Name as it will appear in Figshare, e.g. a model artifact's
            ``models/...`` name (see matbench_discovery.artifact_name).
        md5: Expected checksum of the file selected for publication.
        size: Expected file size in bytes.

    Returns:
        int: The ID of the uploaded file.
    """
    if get_file_hash_and_size(file_path) != (md5, size):
        raise ValueError(f"{file_path} changed since it was selected for upload")
    data = dict(name=file_name, md5=md5, size=size)
    endpoint = f"{BASE_URL}/account/items/{article_id}/files"
    result = make_request("POST", endpoint, data=data)
    file_info = make_request("GET", result["location"])

    parts_info = make_request("GET", file_info["upload_url"])
    with (
        open(file_path, mode="rb") as file,
        tqdm(
            total=size,
            unit="B",
            unit_scale=True,
            unit_divisor=1024,
            position=1,
            desc=f"Uploading {file_name}",
            leave=False,
        ) as pbar,
    ):
        for part in parts_info["parts"]:
            part_url = f"{file_info['upload_url']}/{part['partNo']}"
            file.seek(part["startOffset"])
            chunk_len = part["endOffset"] - part["startOffset"] + 1
            chunk = file.read(chunk_len)
            make_request("PUT", part_url, data=chunk, binary=True)
            pbar.update(len(chunk))

    # Complete upload
    # retried: a 502 here would otherwise leave a half-registered file behind
    make_request("POST", f"{endpoint}/{file_info['id']}", retry=True)
    verify_upload(article_id, file_info["id"], md5)
    return file_info["id"]


def verify_upload(
    article_id: int, file_id: int, expected_md5: str, *, attempts: int = 45
) -> None:
    """Raise unless Figshare's own checksum matches the local file (completing a
    multipart upload does not confirm what landed).

    Figshare hashes asynchronously (once 14 min for a 264 kB file), so poll with
    backoff capped at 30 s (~21 min over 45 attempts): giving up early wastes the
    upload, since a rerun cannot match the unhashed copy by checksum and replaces it.
    """
    endpoint = f"{BASE_URL}/account/items/{article_id}/files/{file_id}"
    for attempt in range(attempts):
        if remote_md5 := make_request("GET", endpoint).get("computed_md5"):
            if remote_md5 != expected_md5:
                raise ValueError(
                    f"Figshare stored {remote_md5=} for {file_id=}, expected "
                    f"{expected_md5}; the upload was corrupted"
                )
            return
        if attempt < attempts - 1:  # no pointless wait after the final check
            time.sleep(min(2**attempt, 30))
    raise ValueError(
        f"Figshare reported no checksum for {file_id=} after {attempts=}: wait for "
        "it to finish hashing instead of rerunning (which uploads it again)"
    )


def get_article(article_id: int) -> dict[str, Any] | None:
    """Metadata of a Figshare article on the account, drafts included; None if not
    found. Its ``version`` counts published versions (0 for a never-published draft).
    """
    article_url = f"{BASE_URL}/account/items/{article_id}"
    try:
        return make_request("GET", article_url)
    except requests.HTTPError as exc:
        if exc.response is not None and exc.response.status_code == 404:
            return None
        exc.add_note(f"{article_url=}")
        raise


def require_article(article_id: int, *, dry_run: bool = False) -> dict[str, Any]:
    """Metadata of a configured article that can still publish.

    Raises:
        LookupError: If the article is missing, i.e. a wrong token or account
            (creating one instead would publish a duplicate article).
        RuntimeError: If the article is at Figshare's version cap, before any upload
            (files added to a full article can never publish). Dry runs only warn.
    """
    if not (article := get_article(article_id)):
        raise LookupError(f"Figshare {article_id=} not found on this account")
    if (n_versions := article["version"]) >= MAX_ARTICLE_VERSIONS:
        msg = (
            f"Article {article_id} is at Figshare's cap of {n_versions} versions: ask "
            "Figshare support to raise it, then figshare.MAX_ARTICLE_VERSIONS"
        )
        if not dry_run:
            raise RuntimeError(msg)
        print(f"⚠️ {msg}")
    return article


file_identity = operator.itemgetter("name", "md5", "size")
type FileIdentity = tuple[str, str, int]  # name, server MD5, size in bytes


def publish_reviewed_files(
    article_id: int,
    selected: dict[int, FileIdentity],
    replaced: set[int],
    *,
    superseded: Iterable[tuple[dict[str, Any], dict[str, Any]]] | None = None,
) -> None:
    """Publish exactly the selected artifacts and verify the resulting version.

    The draft is shared between runs. Refuse changes outside this selection before
    deleting even one stale copy. An exact retry is safe, including after publication.
    """

    def inventory(*, published: bool = False) -> dict[int, FileIdentity]:
        listing = article_files_by_name(article_id, published=published)
        return {
            item["id"]: (name, item["computed_md5"], item["size"])
            for name, copies in listing.items()
            for item in copies
        }

    public = inventory(published=True)
    if replaced - public.keys() or replaced & selected.keys():
        raise RuntimeError("Refusing to delete unreviewed draft files")
    if any(public[key] != selected[key] for key in public.keys() & selected.keys()):
        raise RuntimeError("Published file not verified against selected content")
    draft = inventory()
    # A failed publish may already have removed a same-name predecessor.
    verified = {
        spec
        for key, spec in selected.items()
        if key not in public and draft.get(key) == spec
    }
    if superseded is None:
        new_names = {spec[0] for spec in verified}
        allowed = {key for key, spec in public.items() if spec[0] in new_names}
    else:
        # A reviewed migration may replace only the exact published sources, even
        # on retry after an interrupted deletion. Names alone are ambiguous.
        allowed = set()
        for source, output in superseded:
            match = re.fullmatch(r"https://figshare\.com/files/(\d+)", source["url"])
            if (
                match
                and public.get(key := int(match[1])) == file_identity(source)
                and file_identity(output) in verified
            ):
                allowed.add(key)
        if replaced - allowed:
            raise RuntimeError("Refusing to delete unreviewed draft files")
    expected = {
        key: spec for key, spec in public.items() if key in draft or key not in allowed
    } | selected
    if draft != expected:
        raise RuntimeError(
            "Unexpected draft changes. Review pending files before publishing"
        )
    for file_id in sorted(replaced):
        delete_file(article_id, file_id)
        del expected[file_id]
    if expected != public:
        if inventory() != expected or inventory(published=True) != public:
            raise RuntimeError("Draft or public files changed before publication")
        publish_article(article_id)
    if inventory(published=True) != expected:
        raise RuntimeError("Published file set not verified against selected content")


def publish_if_changed(article_id: int, draft_file_ids: set[int]) -> bool:
    """Publish the article if its draft holds other file IDs than the published
    version. IDs, not names: a re-upload keeps its name but gets a new ID. This also
    publishes uploads or deletions a failed earlier run left in the draft.
    """
    published = article_files_by_name(article_id, published=True)
    published_ids = {copy["id"] for copies in published.values() for copy in copies}
    if draft_file_ids == published_ids:
        return False
    print(f"\nDraft differs from the published version. Publishing {article_id=}")
    publish_article(article_id)
    return True


def list_article_files(
    article_id: int, *, published: bool = False
) -> list[dict[str, Any]]:
    """Get a list of files in a Figshare article.

    Args:
        article_id (int): ID of the article to list files from.
        published (bool): List the article's published version instead of its
            draft, which also holds uploads not public yet.

    Returns:
        list[dict[str, Any]]: List of file information dictionaries. Each dictionary
            contains keys like 'name', 'id', 'size', 'computed_md5', etc.
            Empty if the listed version doesn't exist (404), e.g. the published
            version of a never-published article.

    Raises:
        requests.HTTPError: If the request fails for any reason other than 404.
    """
    page_size = 1000
    files: list[dict[str, Any]] = []
    page = 1
    while True:
        try:
            page_files = make_request(
                "GET",
                f"{BASE_URL}/{'' if published else 'account/'}items/{article_id}"
                f"/files?page_size={page_size}&page={page}",
            )
        except requests.HTTPError as exc:
            if (
                not files
                and exc.response is not None
                and exc.response.status_code == 404
            ):
                return []
            raise
        if not isinstance(page_files, list):
            raise TypeError(
                f"expected list of file dicts, got {type(page_files).__name__}"
            )
        files.extend(page_files)
        if len(page_files) < page_size:
            return files
        page += 1


def article_files_by_name(
    article_id: int, *, published: bool = False
) -> dict[str, list[dict[str, Any]]]:
    """Files in the article (its published version if ``published``) by name, each
    a list of file details (id, computed_md5, size, ...): Figshare accepts uploads
    next to a same-name file, so a name can have several copies.
    """
    files: dict[str, list[dict[str, Any]]] = {}
    for file in list_article_files(article_id, published=published):
        details = {key: value for key, value in file.items() if key != "name"}
        files.setdefault(file["name"], []).append(details)
    return files


def find_similar_files(filename: str, existing_names: Iterable[str]) -> list[str]:
    """Find similarly named files (not ``filename`` itself) using string similarity.

    Files must have the same directory, a similarity ratio of at least 0.7,
    and matching artifact roles or task types if present.
    """
    parts = filename.split("/")
    if len(parts) < 4 or parts[0] != "models":
        return []

    base_filename = parts[-1]
    task_type = _extract_task_type(base_filename)

    similar_files: list[str] = []
    for existing_name in existing_names:
        existing_parts = existing_name.split("/")

        if existing_name == filename or existing_parts[:-1] != parts[:-1]:
            continue

        existing_basename = existing_parts[-1]
        existing_task_type = _extract_task_type(existing_basename)

        if task_type and existing_task_type and task_type != existing_task_type:
            continue

        similarity = difflib.SequenceMatcher(
            None, base_filename, existing_basename
        ).ratio()
        if similarity >= 0.7:
            similar_files.append(existing_name)

    return similar_files


def _extract_task_type(filename: str) -> str:
    """Identify dated artifact suffixes (including settings) or task-name tokens."""
    if re.match(r"^\d{4}-\d{2}-\d{2}-", filename):
        return filename[11:]
    task_types = ["kappa", "phonon", "discovery", "geo"]
    parts = filename.split("-")
    return next(
        (task for part in parts for task in task_types if part.startswith(task)), ""
    )


def delete_file(article_id: int, file_id: int) -> None:
    """Delete a file from a Figshare article, raising on API errors."""
    make_request("DELETE", f"{BASE_URL}/account/items/{article_id}/files/{file_id}")
    print(f"Successfully deleted file with ID {file_id} from article {article_id}")


def publish_article(article_id: int) -> None:
    """Publish a Figshare article, raising on API errors."""
    make_request("POST", f"{BASE_URL}/account/items/{article_id}/publish")
    print(f"Published article {article_id} at {ARTICLE_URL_PREFIX}/{article_id}")
