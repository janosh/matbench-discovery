"""Tests for remote file download helpers."""

import hashlib
import os
from collections.abc import Callable, Iterator
from contextlib import nullcontext
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
import requests
from urllib3 import HTTPSConnectionPool
from urllib3.exceptions import ReadTimeoutError

from matbench_discovery.remote import download
from matbench_discovery.remote.download import download_file, resolve_verified_file
from tests.utils import make_mock_response


def md5_hex(content: bytes) -> str:
    """MD5 checksum Figshare would report for the content."""
    return hashlib.md5(content, usedforsecurity=False).hexdigest()


@pytest.mark.parametrize(
    ("input_url", "expected_url"),
    [
        # Standard figshare.com/files/ format
        (
            "https://figshare.com/files/12345",
            "https://api.figshare.com/v3/file/download/12345",
        ),
        # ndownloader path variant
        (
            "https://figshare.com/ndownloader/files/99999",
            "https://api.figshare.com/v3/file/download/99999",
        ),
        # ndownloader subdomain variant
        (
            "https://ndownloader.figshare.com/files/55555",
            "https://api.figshare.com/v3/file/download/55555",
        ),
        # Query params stripped
        (
            "https://ndownloader.figshare.com/files/55555?access_token=abc",
            "https://api.figshare.com/v3/file/download/55555",
        ),
        # Non-figshare URL unchanged
        ("https://example.com/files/test.gz", "https://example.com/files/test.gz"),
        (
            "https://example.com/figshare.com/files/123",
            "https://example.com/figshare.com/files/123",
        ),
        (
            "https://figshare.com.example.org/files/123",
            "https://figshare.com.example.org/files/123",
        ),
        (
            "https://figshare.com@other.example/files/123",
            "https://figshare.com@other.example/files/123",
        ),
    ],
)
def test_figshare_url_conversion(
    input_url: str,
    expected_url: str,
    tmp_path: Path,
) -> None:
    """Test that Figshare URL variants are converted to the API download endpoint."""
    dest = tmp_path / "out.gz"
    test_content = b"mock data"
    with patch(
        "requests.get", return_value=make_mock_response(test_content)
    ) as mock_get:
        download_file(str(dest), input_url)
        assert mock_get.call_args[0][0] == expected_url


def test_download_file(tmp_path: Path) -> None:
    """Downloads verify checksums, keep the cached file's mode (not mkstemp's 0600) and
    reject malformed URLs without a .part file.
    """
    url = "https://example.com/test.txt"
    test_content = b"test content"
    dest_path = tmp_path / "test.txt"
    dest_path.write_bytes(b"stale")
    dest_path.chmod(0o664)
    old_mode = dest_path.stat().st_mode  # Windows only has a read-only bit

    with patch("requests.get", return_value=make_mock_response(test_content)):
        download_file(str(dest_path), url, md5=md5_hex(test_content))
        assert dest_path.read_bytes() == test_content
        assert dest_path.stat().st_mode == old_mode
        assert not list(tmp_path.glob(".*.part"))

    with pytest.raises(ValueError, match="Invalid IPv6 URL"):
        download_file(str(dest_path), "https://[invalid")
    assert not list(tmp_path.glob(".*.part"))


def test_download_file_current_directory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Filenames without a folder download to the current directory."""
    monkeypatch.chdir(tmp_path)
    with patch("requests.get", return_value=make_mock_response(b"test content")):
        download_file("test.txt", "https://example.com/test.txt")
    assert (tmp_path / "test.txt").read_bytes() == b"test content"


HF_URL = "https://huggingface.co/org/repo/resolve/main/file.csv.gz"
HF_BEARER = {"Authorization": "Bearer hf_test"}


@pytest.mark.parametrize(
    ("url", "auth_source", "status_code", "expected_headers", "hf_note"),
    [
        # token from either env var, sent to huggingface.co and its subdomains
        (HF_URL, "HF_TOKEN", 401, HF_BEARER, True),
        (HF_URL, "HUGGING_FACE_HUB_TOKEN", 404, HF_BEARER, False),
        # else the token `hf auth login` saved under HF_HOME
        (HF_URL, "HF_HOME", 200, HF_BEARER, False),
        ("https://cdn-lfs.huggingface.co/f", "HF_TOKEN", 200, HF_BEARER, False),
        # gated-repo note on 401/403 from HF hosts even without a token
        (HF_URL, None, 403, None, True),
        # look-alike hosts and plain HTTP never receive the token or the note
        ("https://huggingface.co.x.org/f", "HF_TOKEN", 403, None, False),
        ("https://x.org/huggingface.co/f", "HF_TOKEN", 200, None, False),
        ("https://x.org/f?s=huggingface.co", "HF_TOKEN", 200, None, False),
        ("https://huggingface.co@x.org/f", "HF_TOKEN", 401, None, False),
        ("http://huggingface.co/f", "HUGGING_FACE_HUB_TOKEN", 403, None, False),
    ],
)
def test_download_file_huggingface_auth(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    url: str,
    auth_source: str | None,
    status_code: int,
    expected_headers: dict[str, str] | None,
    hf_note: bool,
) -> None:
    """Only HTTPS HuggingFace hosts get env bearer tokens and gated-repo notes."""
    dest_path = tmp_path / "file.csv.gz"
    monkeypatch.delenv("HF_TOKEN", raising=False)
    monkeypatch.delenv("HUGGING_FACE_HUB_TOKEN", raising=False)
    monkeypatch.setenv("HF_HOME", str(tmp_path))  # never the developer's login
    if auth_source == "HF_HOME":
        (tmp_path / "token").write_text("hf_test\n")
    elif auth_source:
        monkeypatch.setenv(auth_source, "hf_test")

    with (
        patch(
            "requests.get", return_value=make_mock_response(b"test", status_code)
        ) as mock_get,
        (
            pytest.raises(requests.HTTPError) if status_code != 200 else nullcontext()
        ) as error,
    ):
        download_file(str(dest_path), url)

    if error is None:
        assert dest_path.read_bytes() == b"test"
    else:
        assert ("HF_TOKEN" in " ".join(error.value.__notes__)) is hf_note
        assert not dest_path.is_file()
    assert mock_get.call_args.kwargs["headers"] == expected_headers


def test_download_file_keeps_completed_part_file_on_replace_error(
    tmp_path: Path,
) -> None:
    """Completed downloads should survive final replace failures."""
    url = "https://example.com/test.txt"
    dest_path = tmp_path / "test.txt"
    dest_path.write_bytes(b"old content")

    with (
        patch("requests.get", return_value=make_mock_response(b"new content")),
        patch("os.replace", side_effect=PermissionError("replace denied")),
        pytest.raises(PermissionError, match="replace denied") as error,
    ):
        download_file(str(dest_path), url)
    assert dest_path.read_bytes() == b"old content"
    part_paths = list(tmp_path.glob(".*.part"))
    assert len(part_paths) == 1
    assert part_paths[0].read_bytes() == b"new content"
    assert repr(str(part_paths[0])) in " ".join(error.value.__notes__)


def broken_stream(
    *chunks: bytes, error: Callable[[str], BaseException] = requests.ConnectionError
) -> requests.Response:
    """Mock response whose stream yields chunks, then drops the connection."""
    response = make_mock_response(b"")

    def broken_iter_content(**_kwargs: object) -> Iterator[bytes]:
        yield from chunks
        raise error("stream failed")

    vars(response)["iter_content"] = broken_iter_content
    return response


def read_timeout(message: str) -> requests.ConnectionError:
    """What requests raises if the server goes silent in the middle of a file."""
    pool = HTTPSConnectionPool("example.com")
    return requests.ConnectionError(ReadTimeoutError(pool, "/test.txt", message))


@pytest.mark.parametrize(
    ("response", "md5", "n_calls", "error_cls", "error_match"),
    [
        (make_mock_response(b"Not found", 404), None, 1, requests.HTTPError, "404"),
        (make_mock_response(b"new"), "", 1, ValueError, "MD5 mismatch.*expected ,"),
        (make_mock_response(b"new"), "0" * 32, 1, ValueError, "MD5.*expected 0{32}"),
        (broken_stream(), None, 5, requests.ConnectionError, "stream failed"),
        (broken_stream(error=KeyboardInterrupt), None, 1, KeyboardInterrupt, "stream"),
        (broken_stream(b"partial"), None, 5, requests.ConnectionError, "stream"),
        # each attempt would block for 600 s
        (
            broken_stream(b"partial", error=read_timeout),
            None,
            1,
            requests.ConnectionError,
            "stream failed",
        ),
    ],
    ids=["404", "blank-md5", "wrong-md5", "empty", "ctrl-c", "partial", "stalled"],
)
@pytest.mark.parametrize("remove_error", [None, PermissionError("cannot remove file")])
def test_failed_download_keeps_cache_without_part(
    tmp_path: Path,
    *,
    response: MagicMock,
    md5: str | None,
    n_calls: int,
    remove_error: OSError | None,
    error_cls: type[BaseException],
    error_match: str,
) -> None:
    """Failed downloads keep the cached file and clean up their .part file."""
    url = "https://example.com/test.txt"
    dest_path = tmp_path / "test.txt"
    dest_path.write_bytes(b"old content")
    remove_ctx = (
        patch("os.remove", side_effect=remove_error) if remove_error else nullcontext()
    )
    with (
        patch("requests.get", return_value=response) as mock_get,
        remove_ctx,
        pytest.raises(error_cls, match=error_match) as error,
    ):
        download_file(str(dest_path), url, md5=md5)
    assert mock_get.call_count == n_calls
    notes = " ".join(error.value.__notes__)
    assert url in notes
    assert dest_path.read_bytes() == b"old content"
    n_part_files = len(list(tmp_path.glob(".*.part")))
    if remove_error:  # cleanup failures are reported, never masked
        assert "Failed to remove partial download" in notes
        assert "cannot remove file" in notes
        assert n_part_files == 1
    else:
        assert n_part_files == 0


def test_overlapping_downloads_use_independent_temporary_files(tmp_path: Path) -> None:
    """Interleaved downloads cannot truncate or replace each other's temporary file."""
    destination = tmp_path / "model.ckpt"
    response = make_mock_response(b"")

    def interleaved_content(**_kwargs: object) -> Iterator[bytes]:
        """Complete a second download while the first is still streaming."""
        yield b"first "
        download_file(str(destination), "https://example.com/second")
        assert destination.read_bytes() == b"second download"
        yield b"download"

    vars(response)["iter_content"] = interleaved_content
    with patch(
        "requests.get", side_effect=[response, make_mock_response(b"second download")]
    ):
        download_file(str(destination), "https://example.com/first")
    assert destination.read_bytes() == b"first download"
    assert list(tmp_path.iterdir()) == [destination]


@pytest.mark.parametrize(
    ("md5", "expected_content", "should_download"),
    [
        (None, b"cached", False),
        (md5_hex(b"cached"), b"cached", False),
        (md5_hex(b"fresh"), b"fresh", True),
        (None, None, True),
    ],
    ids=["unchecked", "checksum_match", "checksum_mismatch", "missing"],
)
def test_resolve_verified_file_validates_existing_file(
    tmp_path: Path,
    md5: str | None,
    expected_content: bytes | None,
    should_download: bool,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Missing files download; existing ones are reused only on a checksum match."""
    url = "https://example.com/file.txt"
    abs_path = f"{tmp_path}/test/file.txt"
    os.makedirs(os.path.dirname(abs_path), exist_ok=True)
    if expected_content is not None:
        Path(abs_path).write_bytes(b"cached")

    with patch("requests.get", return_value=make_mock_response(b"fresh")) as mock_get:
        resolved = resolve_verified_file(abs_path, url=url, label="test", md5=md5)
    assert resolved == abs_path
    assert Path(abs_path).read_bytes() == (expected_content or b"fresh")
    assert mock_get.called is should_download
    assert (f"Downloading 'test' from {url!r}" in capsys.readouterr().out) is (
        should_download
    )
    # without a URL, a missing file can't be fetched
    with pytest.raises(FileNotFoundError, match=r"No 'test' at .* no URL"):
        resolve_verified_file(f"{abs_path}.missing", url=None, label="test", md5=md5)


@pytest.mark.parametrize("repair_succeeds", [True, False])
def test_resolve_verified_file_rechecks_stale_cache(
    tmp_path: Path, repair_succeeds: bool
) -> None:
    """Stale files return only after a verified repair, hashed once per version."""
    abs_path = f"{tmp_path}/artifact.csv"
    Path(abs_path).write_bytes(b"stale")
    expected_md5, actual_md5 = md5_hex(b"fresh"), md5_hex(b"stale")
    served = make_mock_response(b"fresh" if repair_succeeds else b"stale")

    def resolve(url: str | None = "https://example.com/artifact.csv") -> str:
        """Resolve the test artifact with its expected checksum."""
        with patch("requests.get", return_value=served):
            return resolve_verified_file(
                abs_path, url=url, label="artifact", md5=expected_md5
            )

    if repair_succeeds:
        # hashes only the stale file: the download verified the new version while
        # streaming, so it is not hashed again in this process ...
        with patch.object(
            download, "file_digest", wraps=download.file_digest
        ) as digest:
            assert resolve() == abs_path
        digest.assert_called_once()
        assert Path(abs_path).read_bytes() == b"fresh"
        # the stale file is kept, as it may be another checkout's only copy
        assert Path(f"{abs_path}.{actual_md5[:8]}").read_bytes() == b"stale"
        # ... but a changed file (size/mtime) is verified again, so gets repaired
        Path(abs_path).write_bytes(b"stale!")
        assert resolve() == abs_path
        assert Path(abs_path).read_bytes() == b"fresh"
    else:
        # a download that fails verification leaves the cached file unchanged
        with pytest.raises(ValueError, match=f"MD5 mismatch.*expected {expected_md5}"):
            resolve()
        assert Path(abs_path).read_bytes() == b"stale"
    # without a URL, a stale file can't be repaired. Replace the file like a real
    # rewrite (new inode): a same-size in-place write within one mtime tick (coarse
    # on Windows/older Linux) would still hit the verified-version cache
    Path(f"{abs_path}.tmp").write_bytes(b"stale")
    os.replace(f"{abs_path}.tmp", abs_path)
    with (
        patch.object(download, "file_digest", wraps=download.file_digest) as digest,
        pytest.raises(
            ValueError, match=f"expected MD5 {expected_md5}, got {actual_md5}"
        ),
    ):
        resolve(url=None)
    digest.assert_called_once()


@pytest.mark.parametrize(
    ("cached", "writer_bytes", "n_writes", "error_match"),
    [
        (True, b"fresh", 1, None),  # identical bytes replaced mid-hash: retry passes
        (True, b"stale", 1, None),  # retry hashes the stale bytes, download heals
        (True, b"fresh", 3, "keeps changing"),
        (False, b"stale", 1, "changed during download"),
    ],
)
def test_resolve_detects_concurrent_replacement(
    tmp_path: Path,
    cached: bool,
    writer_bytes: bytes,
    n_writes: int,
    error_match: str | None,
) -> None:
    """A competing writer cannot inherit the checksum of the file it replaced."""
    path = str(tmp_path / "model")
    if cached:
        Path(path).write_bytes(b"fresh")
    replace, digest = os.replace, download.file_digest
    writes = iter(range(n_writes))

    def compete(dest: str) -> None:
        if next(writes, None) is not None:
            (tmp_path / "other").write_bytes(writer_bytes)
            replace(tmp_path / "other", dest)

    def publish(src: str, dest: str) -> None:
        replace(src, dest)
        compete(dest)

    def verify(src: str, algorithm: str) -> str:
        result = digest(src, algorithm)
        compete(src)
        return result

    with (
        patch("requests.get", return_value=make_mock_response(b"fresh")) as mock_get,
        patch.object(download, "file_digest", side_effect=verify)
        if cached
        else patch("os.replace", side_effect=publish),
        pytest.raises(ValueError, match=error_match) if error_match else nullcontext(),
    ):
        resolve_verified_file(
            path, url="https://example.com", label="model", md5=md5_hex(b"fresh")
        )
    assert mock_get.called is (writer_bytes == b"stale")
    assert Path(path).read_bytes() == (b"fresh" if cached else writer_bytes)


@pytest.mark.parametrize(
    ("url", "statuses", "n_calls", "error_match"),
    [
        ("https://example.com/x", (500, 503, 200), 3, None),  # transient 5xx recover
        # persistent 5xx fail after all retries
        ("https://example.com/x", (502,) * 5, 5, "502 Server Error"),
        ("https://example.com/x", (404,), 1, "404 Client Error"),  # 4xx fails at once
        ("https://example.com/x", (429, 200), 2, None),  # rate limits recover
        # Figshare's bot protection sometimes blocks public files, other hosts mean it
        ("https://ndownloader.figshare.com/files/1", (403, 200), 2, None),
        ("https://figshare.com/files/1", (403,) * 5, 5, "403 Client Error"),
        ("https://notfigshare.com/files/1", (403,), 1, "403 Client Error"),
    ],
)
def test_download_file_retries_transient_errors(
    url: str,
    statuses: tuple[int, ...],
    n_calls: int,
    error_match: str | None,
    tmp_path: Path,
) -> None:
    """Transient errors are retried with backoff; other 4xx and exhausted ones raise."""
    dest_path = tmp_path / "test.txt"
    responses = [make_mock_response(b"payload", status) for status in statuses]
    for response in responses:
        response.url = url
    with patch("requests.get", side_effect=responses) as mock_get:
        if error_match is None:
            download_file(str(dest_path), url)
            assert dest_path.read_bytes() == b"payload"
        else:
            with pytest.raises(requests.HTTPError, match=error_match) as error:
                download_file(str(dest_path), url)
            assert not dest_path.exists()
            if n_calls > 1:
                assert f"Failed after {n_calls} attempts" in error.value.__notes__
    assert mock_get.call_count == n_calls
