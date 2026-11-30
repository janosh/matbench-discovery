"""Helper functions for uploading files to Figshare via their API."""

import difflib
import json
import os
import re
import time
from collections.abc import Mapping, Sequence
from typing import Any, Final

import requests
from tqdm import tqdm

from matbench_discovery import ROOT, file_digest, repo_relative_path
from matbench_discovery.remote import fetch

ENV_PATH: Final[str] = f"{ROOT}/site/.env"
BASE_URL: Final[str] = "https://api.figshare.com/v2"
CLI_TIMEOUT: Final = 30

ARTICLE_URL_PREFIX: Final = "https://figshare.com/articles/dataset"
DOWNLOAD_URL_PREFIX: Final = "https://figshare.com/files"
# Figshare article of the benchmark data files. The upload script creates one when
# the ID is None and prints its ID: paste it in here.
DATA_FILES_ARTICLE_ID: Final[int | None] = 22715158
# Figshare caps how many versions an article can publish
MAX_ARTICLE_VERSIONS: Final = 50
# Model prediction articles per modeling task, oldest first. Once one has
# MAX_ARTICLE_VERSIONS, archiving continues in a new article (same metadata, title
# suffixed "(part N)") appended here; new uploads go to the last one and earlier ones
# stay listed so their files are still recognized. An empty tuple makes the upload
# script create the task's first article and print its ID.
MODEL_PRED_ARTICLE_IDS: Final[dict[str, tuple[int, ...]]] = {
    "discovery": (28187990, 35155666),
    "geo_opt": (28642406, 35154364),
    "phonons": (28347251, 35154367),
    "diatomics": (28437344,),
    "md": (32815880,),
}

# category IDs can be found at https://api.figshare.com/v2/categories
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
    timeout: float = CLI_TIMEOUT,
    retry: bool = False,
) -> Any:  # noqa: ANN401
    """Make a token-authorized HTTP request to the Figshare API.

    Args:
        method (str): HTTP method (GET, POST, PUT, DELETE).
        url (str): URL to send the request to.
        data (Mapping | bytes, optional): JSON payload or binary body to send with
            the request. Defaults to None.
        binary (bool, optional): Whether the data is binary. Defaults to False.
        timeout (float, optional): Timeout in seconds. Defaults to CLI_TIMEOUT = 30.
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
    retry = retry or method in ("GET", "PUT", "DELETE")
    for delay in (*fetch.HTTP_RETRY_DELAYS, None):
        try:
            response = requests.request(
                method, url, headers=headers, data=payload, timeout=timeout
            )
            response.raise_for_status()
            break
        except requests.RequestException as exc:
            if isinstance(exc, requests.HTTPError) and exc.response is not None:
                exc.add_note(f"body={exc.response.content.decode()}")
            if delay is None or not retry or not fetch.is_transient(exc):
                exc.add_note(f"{method} {url}")
                raise
            time.sleep(delay)
    try:
        return json.loads(response.content)
    except ValueError:
        return response.content


def create_article(
    metadata: Mapping[str, Sequence[object]], *, verbose: bool = True
) -> int:
    """Create a new Figshare article with given metadata and return the article ID.

    Args:
        metadata (dict): Article metadata including title, description, etc.
        verbose (bool, optional): Whether to print the article URL and title.
            Defaults to True.

    Returns:
        int: The ID of the created article.
    """
    url = f"{BASE_URL}/account/articles"
    result = make_request("POST", url, data=metadata)
    if verbose:
        print(f"Created article: {result['location']} with title {metadata['title']}\n")
    return make_request("GET", result["location"])["id"]


def get_file_hash_and_size(file_name: str) -> tuple[str, int]:
    """Get the MD5 hash (Figshare's integrity check) and size in bytes of a file."""
    return file_digest(file_name, "md5"), os.path.getsize(file_name)


def _repo_relative_name(file_path: str) -> str:
    """Repo-relative POSIX file name, or normalized original path outside ROOT."""
    try:
        return repo_relative_path(file_path, root=ROOT)
    except ValueError:
        return file_path.replace(os.sep, "/")


def upload_file(article_id: int, file_path: str, file_name: str = "") -> int:
    """Upload a file to Figshare and return the file ID.

    Args:
        article_id (int): ID of the article to upload to.
        file_path (str): Path to the file to upload.
        file_name (str, optional): Name as it will appear in Figshare. Defaults to the
            file path relative to repo's root dir (as a POSIX path).

    Returns:
        int: The ID of the uploaded file.
    """
    md5, size = get_file_hash_and_size(file_path)
    file_name = file_name or _repo_relative_name(file_path)
    data = dict(name=file_name, md5=md5, size=size)
    endpoint = f"{BASE_URL}/account/articles/{article_id}/files"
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
    backoff capped at 30 s (~21 min over 45 attempts): giving up early makes a rerun
    upload a duplicate, since the unhashed copy cannot be matched by checksum.
    """
    endpoint = f"{BASE_URL}/account/articles/{article_id}/files/{file_id}"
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
        "it to finish hashing instead of rerunning (which uploads a duplicate)"
    )


def get_article(article_id: int | str) -> dict[str, Any] | None:
    """Metadata (incl. ``version``, the number of published versions) of a Figshare
    article on the account, drafts included, by ID or API URL; None if not found.
    """
    article_url = (
        f"{BASE_URL}/account/articles/{article_id}"
        if isinstance(article_id, int)
        else article_id
    )
    try:
        return make_request("GET", article_url)
    except requests.HTTPError as exc:
        if exc.response is not None and exc.response.status_code == 404:
            return None
        exc.add_note(f"{article_url=}")
        raise


def article_exists(article_id: int | str) -> bool:
    """Whether a Figshare article (ID or API URL) exists and is accessible."""
    return get_article(article_id) is not None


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
            Empty list if article doesn't exist.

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
                f"{BASE_URL}/{'' if published else 'account/'}articles/{article_id}"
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


def get_existing_files(
    article_id: int, *, published: bool = False
) -> dict[str, dict[str, Any]]:
    """Get a mapping of filenames to dict with file details (usually id and md5 hash)
    for files already in the article (its published version if ``published``).
    """
    return {
        file["name"]: {key: value for key, value in file.items() if key != "name"}
        for file in list_article_files(article_id, published=published)
    }


def file_exists_with_same_hash(
    article_id: int,
    file_name: str,
    file_hash: str,
    *,
    existing_files: dict[str, dict[str, Any]] | None = None,
) -> tuple[bool, int | None]:
    """Check if a file with the same name and hash already exists in the article.

    Args:
        article_id (int): ID of the article to check.
        file_name (str): Name of the file to check.
        file_hash (str): MD5 hash of the file to check.
        existing_files: Optional cached article inventory.

    Returns:
        tuple[bool, int | None]: A tuple containing:
            - bool: True if a file with the same name and hash exists, False otherwise.
            - int | None: The file ID if it exists, None otherwise.
    """
    if existing_files is None:
        existing_files = get_existing_files(article_id)
    existing_file = existing_files.get(file_name, {})
    if existing_file.get("computed_md5") == file_hash:
        return True, existing_file.get("id")
    return False, None


def find_similar_files(
    filename: str,
    existing_files: dict[str, dict[str, Any]],
    similarity_threshold: float = 0.7,
) -> list[tuple[str, int]]:
    """Find similar files using string similarity.

    Files must have the same directory, exceed the similarity threshold,
    and have matching artifact roles or task types if present.

    Args:
        filename: File being uploaded
        existing_files: Existing files dictionary
        similarity_threshold: Min similarity ratio (0-1), default 0.7

    Returns:
        List of (name, id) tuples for similar files
    """
    parts = filename.split("/")
    if len(parts) < 4 or parts[0] != "models":
        return []

    base_filename = parts[-1]
    task_type = _extract_task_type(base_filename)

    similar_files: list[tuple[str, int]] = []
    for existing_name, file_data in existing_files.items():
        existing_parts = existing_name.split("/")

        if existing_parts[:-1] != parts[:-1]:
            continue

        existing_basename = existing_parts[-1]
        existing_task_type = _extract_task_type(existing_basename)

        if task_type and existing_task_type and task_type != existing_task_type:
            continue

        similarity = difflib.SequenceMatcher(
            None, base_filename, existing_basename
        ).ratio()
        if similarity >= similarity_threshold:
            similar_files.append((existing_name, file_data["id"]))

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
    make_request("DELETE", f"{BASE_URL}/account/articles/{article_id}/files/{file_id}")
    print(f"Successfully deleted file with ID {file_id} from article {article_id}")


def upload_file_if_needed(
    article_id: int,
    file_path: str,
    file_name: str = "",
    *,
    force_reupload: bool = False,
    existing_files: dict[str, dict[str, Any]] | None = None,
    file_hash: str | None = None,
) -> tuple[int, bool]:
    """Upload a file to Figshare if it doesn't already exist with the same hash.

    Args:
        article_id (int): ID of the article to upload to.
        file_path (str): Path to the file to upload.
        file_name (str, optional): Name as it will appear in Figshare. Defaults to the
            file path relative to repo's root dir (as a POSIX path).
        force_reupload (bool, optional): If True, delete and reupload the file even if
            it already exists with the same hash. Defaults to False.
        existing_files: Optional cached article inventory.
        file_hash: Optional precomputed MD5 hash.

    Returns:
        tuple[int, bool]: A tuple containing:
            - int: The file ID.
            - bool: True if the file was uploaded, False if it already existed.
    """
    file_name = file_name or _repo_relative_name(file_path)
    if file_hash is None:
        file_hash, _ = get_file_hash_and_size(file_path)

    exists, file_id = file_exists_with_same_hash(
        article_id, file_name, file_hash, existing_files=existing_files
    )

    if exists and file_id is not None:
        if not force_reupload:
            print(f"File {file_name} already exists with same hash, skipping upload")
            return file_id, False
        print(f"{file_name=} exists but force_reupload=True, deleting and reuploading")
        delete_file(article_id, file_id)  # raises rather than keeping a stale file

    file_id = upload_file(article_id, file_path, file_name)
    if existing_files is not None:
        existing_files[file_name] = {"id": file_id, "computed_md5": file_hash}
    return file_id, True


def publish_article(article_id: int) -> None:
    """Publish a Figshare article, raising on API errors."""
    make_request("POST", f"{BASE_URL}/account/articles/{article_id}/publish")
    print(f"Published article {article_id} at {ARTICLE_URL_PREFIX}/{article_id}")
