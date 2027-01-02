"""File downloads, and cached files verified against their declared MD5."""

import contextlib
import hashlib
import os
import time
from urllib.parse import urlsplit

import requests
from urllib3.exceptions import ReadTimeoutError

from matbench_discovery import file_digest, mkstemp_for

# Figshare intermittently serves 403 and 5xx and drops connections; downloads and API
# calls retry those and rate limits (429) after these delays (s). Other 4xx errors
# (missing file, no access) fail at once.
HTTP_RETRY_DELAYS: tuple[float, ...] = (1, 2, 4, 8)


def is_figshare(url: str) -> bool:
    """Return whether a URL is on figshare.com or one of its subdomains."""
    return f".{urlsplit(url).hostname}".endswith(".figshare.com")


def is_transient(exc: requests.RequestException) -> bool:
    """Return whether a request error is worth retrying: 5xx, 429, dropped connection
    or a 403 from Figshare, whose bot protection also blocks public files at times.
    Its API reports real 403s like invalid tokens as JSON.
    """
    if isinstance(exc, requests.HTTPError):
        if exc.response is None:
            return False
        status = exc.response.status_code
        if status == 403:
            content_type = exc.response.headers.get("Content-Type", "")
            return is_figshare(exc.response.url) and "json" not in content_type
        return status >= 500 or status == 429
    # ConnectionError includes ConnectTimeout. Read timeouts are deliberately not
    # retried: 5 x 600 s would stall a stuck download for 50 min. Once the body has
    # started, requests raises them as a ConnectionError around urllib3's own error.
    return isinstance(
        exc, requests.ConnectionError | requests.exceptions.ChunkedEncodingError
    ) and not any(isinstance(arg, ReadTimeoutError) for arg in exc.args)


def direct_download_url(url: str) -> str:
    """Use Figshare's file API for full and range requests to avoid HTML challenges."""
    parsed = urlsplit(url)
    if is_figshare(url) and "/files/" in parsed.path:
        file_id = parsed.path.rsplit("/files/", maxsplit=1)[-1]
        return f"https://api.figshare.com/v3/file/download/{file_id}"
    return url


def download_file(file_path: str, url: str, md5: str | None = None) -> None:
    """Atomically download a file, raising HTTP, checksum, and filesystem errors.

    Args:
        file_path: Local path to write the downloaded file to.
        url: URL to download from. HuggingFace URLs get a bearer token from
            HF_TOKEN, HUGGING_FACE_HUB_TOKEN or `hf auth login` for gated checkpoints.
        md5: Optional expected MD5 checksum. On mismatch, the download is discarded
            and any previously cached file_path is left unchanged.
    """
    url = direct_download_url(url)
    parsed = urlsplit(url)
    hostname = parsed.hostname or ""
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
    tmp_file_path = mkstemp_for(file_path, ".part")
    download_finished = False
    attempt = 0
    try:
        while True:
            attempt += 1
            # Stream large files to avoid loading entire file into memory
            file_hash = hashlib.md5(usedforsecurity=False)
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
                if attempt > len(HTTP_RETRY_DELAYS) or not is_transient(exc):
                    if attempt > 1:
                        exc.add_note(f"Failed after {attempt} attempts")
                    raise
                delay = HTTP_RETRY_DELAYS[attempt - 1]
                print(f"Retrying {url} in {delay}s after attempt {attempt}: {exc}")
                time.sleep(delay)

        if md5 is not None:
            if (actual_md5 := file_hash.hexdigest()) != md5:
                raise ValueError(
                    f"MD5 mismatch for {url=}: expected {md5}, got {actual_md5}. "
                    f"{file_path=} left unchanged."
                )
            # cache the inode just verified, never a concurrent writer's replacement
            _cached_md5[file_path] = _file_version(tmp_file_path), md5
        download_finished = True  # retain the complete .part if rename fails
        os.replace(tmp_file_path, file_path)
    except BaseException as exc:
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


_cached_md5: dict[str, tuple[tuple[int, ...], str]] = {}  # path -> (version, md5)


def _file_version(path: str) -> tuple[int, ...]:
    """Detect replacements and edits, except same-size writes in one mtime tick."""
    stat = os.stat(path)
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns


def _file_md5(path: str) -> str:
    """Hash each path's latest file version once, retrying mid-hash replacements."""
    for _ in range(3):
        version = _file_version(path)
        if (cached := _cached_md5.get(path)) and cached[0] == version:
            return cached[1]
        digest = file_digest(path, "md5")
        if _file_version(path) == version:
            _cached_md5[path] = (version, digest)
            return digest
    raise ValueError(f"{path} keeps changing during checksum verification")


def resolve_verified_file(
    abs_path: str, *, url: str | None, label: str, md5: str | None
) -> str:
    """Return abs_path once it holds a file whose declared MD5 (if any) verifies,
    downloading a missing or checksum-stale file from url (if any). A stale file is
    kept under another name: checkouts share the cache, so it may be a result of another
    one that isn't uploaded yet.

    Raises:
        FileNotFoundError: If the file is missing and there is no URL to fetch it.
        ValueError: If the cached file fails its MD5 check and there is no URL to
            repair it, or a fresh download fails it (cached file left unchanged).
    """
    if os.path.isfile(abs_path):
        if md5 is None or (actual_md5 := _file_md5(abs_path)) == md5:
            return abs_path
        if url is None:
            raise ValueError(
                f"Stale cached file for {label!r} at {abs_path}: "
                f"expected MD5 {md5}, got {actual_md5}"
            )
        kept = f"{abs_path}.{actual_md5[:8]}"
        with contextlib.suppress(FileExistsError):
            os.link(abs_path, kept)  # unlike a copy, never overwrites
        print(f"Cached file fails its MD5 check, expected {md5}: kept as {kept!r}")
    elif url is None:
        raise FileNotFoundError(f"No {label!r} at {abs_path} and no URL to fetch it")

    print(f"Downloading {label!r} from {url!r} to {abs_path!r}")
    download_file(abs_path, url, md5=md5)
    if md5 is not None and _file_md5(abs_path) != md5:
        raise ValueError(f"{abs_path} changed during download of {label!r}")
    return abs_path
