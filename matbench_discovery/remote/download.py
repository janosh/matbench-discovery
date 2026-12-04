"""File downloads, and cached files verified against their declared MD5."""

import hashlib
import os
import tempfile
import time
from urllib.parse import urlsplit

import requests

from matbench_discovery import file_digest

# Figshare intermittently serves 5xx and drops connections; downloads and API calls
# retry those after these delays (s). 4xx errors (missing file, no access) fail at once.
HTTP_RETRY_DELAYS: tuple[float, ...] = (1, 2, 4, 8)


def is_transient(exc: requests.RequestException) -> bool:
    """Return whether a request error is worth retrying: 5xx or dropped connection."""
    if isinstance(exc, requests.HTTPError):
        return exc.response is not None and exc.response.status_code >= 500
    # ConnectionError includes ConnectTimeout. ReadTimeout is deliberately not retried:
    # a 600 s read timeout x 4 retries would stall a stuck download for 40 min.
    return isinstance(
        exc, requests.ConnectionError | requests.exceptions.ChunkedEncodingError
    )


def download_file(file_path: str, url: str, md5: str | None = None) -> None:
    """Atomically download a file, raising HTTP, checksum, and filesystem errors.

    Args:
        file_path: Local path to write the downloaded file to.
        url: URL to download from. HuggingFace URLs get a bearer token from
            HF_TOKEN, HUGGING_FACE_HUB_TOKEN or `hf auth login` for gated checkpoints.
        md5: Optional expected MD5 checksum. On mismatch, the download is discarded
            and any previously cached file_path is left unchanged.
    """
    file_dir = os.path.dirname(file_path)
    if file_dir:
        os.makedirs(file_dir, exist_ok=True)
    # Convert any Figshare URL variant to the API download endpoint to avoid WAF
    # Handles: figshare.com/files/ID, figshare.com/ndownloader/files/ID,
    # and ndownloader.figshare.com/files/ID
    parsed = urlsplit(url)
    hostname = parsed.hostname or ""
    if (
        hostname == "figshare.com" or hostname.endswith(".figshare.com")
    ) and "/files/" in parsed.path:
        file_id = parsed.path.rsplit("/files/", maxsplit=1)[-1]
        url = f"https://api.figshare.com/v3/file/download/{file_id}"

    is_huggingface = parsed.scheme == "https" and (
        hostname == "huggingface.co" or hostname.endswith(".huggingface.co")
    )
    request_headers: dict[str, str] = {}
    if is_huggingface:
        # HF_TOKEN, else the token `hf auth login` saved under HF_HOME
        token = os.getenv("HF_TOKEN") or os.getenv("HUGGING_FACE_HUB_TOKEN")
        hf_home = os.getenv("HF_HOME", os.path.expanduser("~/.cache/huggingface"))
        if not token and os.path.isfile(token_path := f"{hf_home}/token"):
            with open(token_path, encoding="utf-8") as file:
                token = file.read().strip()
        if token:
            request_headers["Authorization"] = f"Bearer {token}"
    file_descriptor, tmp_file_path = tempfile.mkstemp(
        dir=file_dir or ".", prefix=f".{os.path.basename(file_path)}.", suffix=".part"
    )
    os.close(file_descriptor)
    download_finished = False
    try:
        for attempt, delay in enumerate((*HTTP_RETRY_DELAYS, None), start=1):
            # Stream large files to avoid loading entire file into memory
            file_hash = hashlib.md5()  # noqa: S324
            try:
                with (
                    requests.get(
                        url, timeout=600, stream=True, headers=request_headers or None
                    ) as response,
                    open(tmp_file_path, mode="wb") as file,
                ):
                    response.raise_for_status()
                    for chunk in response.iter_content(chunk_size=8192):
                        file.write(chunk)
                        file_hash.update(chunk)
                break
            except requests.RequestException as exc:
                if delay is None or not is_transient(exc):
                    if attempt > 1:
                        exc.add_note(f"Failed after {attempt} attempts")
                    raise
                print(f"Retrying {url} in {delay}s after attempt {attempt}: {exc}")
                time.sleep(delay)

        if md5 and (actual_md5 := file_hash.hexdigest()) != md5:
            raise ValueError(
                f"MD5 mismatch for {url=}: expected {md5}, got {actual_md5}. "
                f"{file_path=} left unchanged."
            )

        # set flag before replace: if only the rename fails, the fully-downloaded
        # .part file is deliberately kept so it doesn't have to be re-fetched
        download_finished = True
        os.replace(tmp_file_path, file_path)
    except Exception as exc:
        exc.add_note(f"Downloading {url=} to {file_path=}")
        if (
            isinstance(exc, requests.HTTPError)
            and exc.response is not None
            and exc.response.status_code in {401, 403}
            and is_huggingface
        ):
            exc.add_note(
                "For gated HuggingFace repos, accept the model license and set "
                "HF_TOKEN or run `hf auth login`. Check the token's repo access."
            )
        if download_finished:
            exc.add_note(f"Completed download retained at {tmp_file_path!r}")
        else:
            try:
                os.remove(tmp_file_path)
            except FileNotFoundError:
                pass
            except OSError as cleanup_error:
                exc.add_note(
                    f"Failed to remove partial download {tmp_file_path=}: "
                    f"{cleanup_error}"
                )
        raise


# (path, inode, size, mtime_ns, md5) of files whose MD5 already verified in this
# process
_verified_files: set[tuple[str, int, int, int, str]] = set()


def _file_version(abs_path: str, md5: str) -> tuple[str, int, int, int, str]:
    """Key a file version by inode, size and mtime. Replacing a file (download,
    atomic write) gives a new inode; the one change this misses is a same-size
    in-place rewrite within one mtime tick (coarse on Windows and older Linux).
    """
    file_stat = os.stat(abs_path)
    return (abs_path, file_stat.st_ino, file_stat.st_size, file_stat.st_mtime_ns, md5)


def _md5_matches(abs_path: str, md5: str) -> bool:
    """Whether a file's MD5 matches, hashing each file version (see _file_version)
    only once per process.
    """
    version = _file_version(abs_path, md5)
    if version in _verified_files:
        return True
    if file_digest(abs_path, "md5") != md5:
        return False
    _verified_files.add(version)
    return True


def resolve_verified_file(
    abs_path: str, *, url: str | None, label: str, md5: str | None
) -> str:
    """Return abs_path once it holds a file whose declared MD5 (if any) verifies,
    downloading a missing or checksum-stale file from url (if any).

    Raises:
        FileNotFoundError: If the file is missing and there is no URL to fetch it.
        ValueError: If the cached file fails its MD5 check and there is no URL to
            repair it, or a fresh download fails it (cached file left unchanged).
    """
    if os.path.isfile(abs_path):
        if md5 is None or _md5_matches(abs_path, md5):
            return abs_path
        if url is None:
            raise ValueError(
                f"Stale cached file for {label!r} at {abs_path}: "
                f"expected MD5 {md5}, got {file_digest(abs_path, 'md5')}"
            )
        print(f"Cached file {abs_path!r} fails its MD5 check, expected {md5}")
    elif url is None:
        raise FileNotFoundError(f"No {label!r} at {abs_path} and no URL to fetch it")

    print(f"Downloading {label!r} from {url!r} to {abs_path!r}")
    download_file(abs_path, url, md5=md5)
    if md5 is not None:  # verified while streaming, so the next call needs no re-hash
        _verified_files.add(_file_version(abs_path, md5))
    return abs_path
