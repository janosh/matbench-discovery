"""Unit tests for Figshare API helper functions."""

import hashlib
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from types import ModuleType
from typing import Any
from unittest.mock import MagicMock, patch

import pytest
import requests
from ruamel.yaml import YAML

import scripts.upload_data_files_to_figshare as upload_data
import scripts.upload_model_preds_to_figshare as upload_models
from matbench_discovery.enums import Model
from matbench_discovery.remote import figshare
from tests.utils import make_mock_response

ARTICLE_URL = f"{figshare.ARTICLE_URL_PREFIX}/12345"
KAPPA_FILE = "models/model1/ver1/file-kappa-103.json.gz"


@pytest.fixture(autouse=True)
def figshare_token(monkeypatch: pytest.MonkeyPatch) -> None:
    """Give make_request a dummy token so no test depends on a local site/.env."""
    monkeypatch.setenv("FIGSHARE_TOKEN", "test-token")


@pytest.mark.parametrize(
    ("env_token", "env_file", "expected"),
    [
        ("from-env", "figshare_token=from-file\n", "from-env"),
        ("", "OTHER=1\r\nfigshare_token=crlf-token\r\nNEXT=2\r\n", "crlf-token"),
        ("", "figshare_token=\n", None),
        ("", "", None),
    ],
)
def test_load_figshare_token(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    env_token: str,
    env_file: str,
    expected: str | None,
) -> None:
    """Token comes from the env var, else a figshare_token= line; missing raises."""
    monkeypatch.setenv("FIGSHARE_TOKEN", env_token)
    (env_path := tmp_path / ".env").write_bytes(env_file.encode())
    monkeypatch.setattr(figshare, "ENV_PATH", str(env_path))
    with nullcontext() if expected else pytest.raises(ValueError, match="<token>"):
        assert figshare.load_figshare_token() == expected


@pytest.mark.parametrize(
    "uploader", [upload_data, upload_models], ids=["data", "models"]
)
def test_upload_preserves_unicode_yaml(
    uploader: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Archive updates preserve UTF-8 metadata under a Windows default encoding."""
    yaml_path = tmp_path / "metadata.yml"
    original = "description: κ — Å — 声子\nmetrics: {}\n"
    yaml_path.write_text(original, encoding="utf-8")
    monkeypatch.setattr(
        uploader, "open", partial(open, encoding="cp1252"), raising=False
    )
    monkeypatch.setattr(uploader, "round_trip_yaml", YAML())
    monkeypatch.setattr(figshare, "get_article", lambda _id: {"version": 1})
    monkeypatch.setattr(figshare, "article_files_by_name", lambda _id, **_kw: {})
    monkeypatch.setattr(figshare, "list_article_files", lambda _id, **_kw: [])
    monkeypatch.setattr(figshare, "make_request", MagicMock(side_effect=AssertionError))
    if uploader is upload_data:
        assert (
            uploader.main(str(yaml_path), 123, {"keywords": [], "urls": {}}, files=[])
            == 0
        )
    else:
        monkeypatch.setattr(Model, "yaml_path", property(lambda _model: str(yaml_path)))
        uploader.update_one_modeling_task_article(
            "phonons", [Model["mace_mp_0"]], modeling_tasks={"phonons": {}}
        )
    assert yaml_path.read_text(encoding="utf-8") == original


def test_dry_run_without_article_makes_no_api_calls(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture
) -> None:
    """A dry run for a task without an article never queries Figshare for files."""
    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "phonons", None)
    for api_fn in ("article_files_by_name", "list_article_files", "create_article"):
        monkeypatch.setattr(figshare, api_fn, MagicMock(side_effect=AssertionError))
    monkeypatch.setattr(figshare, "make_request", MagicMock(side_effect=AssertionError))
    upload_models.update_one_modeling_task_article(
        "phonons", [], modeling_tasks={"phonons": {}}, dry_run=True
    )
    assert "Would create new article for task='phonons'" in capsys.readouterr().out


@pytest.mark.parametrize(
    "content,expected,binary",
    [
        (b'{"key": "value"}', {"key": "value"}, False),  # JSON
        (b"binary_data", b"binary_data", True),  # Binary
        (b"{invalid-json}", b"{invalid-json}", False),  # Invalid JSON
    ],
)
def test_make_request(
    content: bytes, expected: dict[str, str] | bytes, binary: bool
) -> None:
    """Test make_request with various response types."""
    mock_response = MagicMock(content=content)

    with patch("requests.request", return_value=mock_response):
        assert figshare.make_request("GET", "test_url", binary=binary) == expected


@pytest.mark.parametrize(
    "error_content,status_code",
    [
        (b'{"error": "Invalid token"}', 401),
        (b"", 500),
        (b"\xff", 502),
    ],
)
def test_make_request_errors(error_content: bytes, status_code: int) -> None:
    """Test make_request error handling with various HTTP error codes."""
    mock_response = MagicMock(content=error_content, status_code=status_code)
    mock_response.raise_for_status.side_effect = requests.HTTPError(
        response=mock_response
    )

    err_msg = f"body={error_content.decode(errors='replace')}"
    with (
        patch("requests.request", return_value=mock_response),
        pytest.raises(requests.HTTPError, match=err_msg),
    ):
        figshare.make_request("GET", "test_url")


@pytest.mark.parametrize(
    ("method", "kwargs", "statuses", "n_calls", "error_match"),
    [
        ("GET", {}, (502, 200), 2, None),  # transient 5xx recovers
        ("PUT", {}, (503,) * 5, 5, "503 Server Error"),  # fails after all retries
        ("DELETE", {}, (401,), 1, "401 Client Error"),  # 4xx fails at once
        ("GET", {}, (403,), 1, "403 Client Error"),  # invalid token, reported as JSON
        # a creating POST may have succeeded server-side: never repeat it unasked
        ("POST", {}, (502, 200), 1, "502 Server Error"),
        ("POST", {"retry": True}, (502, 200), 2, None),  # e.g. completing an upload
    ],
)
def test_make_request_retries_transient_errors(
    method: str,
    kwargs: dict[str, Any],
    statuses: tuple[int, ...],
    n_calls: int,
    error_match: str | None,
) -> None:
    """Transient 5xx responses of idempotent or opted-in requests are retried."""
    responses = [make_mock_response(b'{"id": 1}', status) for status in statuses]
    for response in responses:
        response.url = "https://api.figshare.com/v3/account"
        response.headers["Content-Type"] = "application/json"
    with (
        patch("requests.request", side_effect=responses) as mock_request,
        pytest.raises(requests.HTTPError, match=error_match)
        if error_match
        else nullcontext(),
    ):
        assert figshare.make_request(method, "url", **kwargs) == {"id": 1}
    assert mock_request.call_count == n_calls


@pytest.mark.parametrize(
    ("status_code", "expected"), [(200, True), (404, False), (500, None)]
)
def test_get_article(status_code: int, expected: bool | None) -> None:
    """404 means missing, other HTTP errors raise with the article URL."""
    mock_response = MagicMock(content=b'{"id": 12345, "version": 7}')
    if status_code != 200:
        mock_response.raise_for_status.side_effect = requests.HTTPError(
            response=MagicMock(status_code=status_code)
        )

    with patch("requests.request", return_value=mock_response):
        if expected is not None:
            article = {"id": 12345, "version": 7} if expected else None
            assert figshare.get_article(12345) == article
            return
        err_msg = "article_url='https://api.figshare.com/v3/account/items/12345'"
        with pytest.raises(requests.HTTPError, match=err_msg):
            figshare.get_article(12345)


@pytest.mark.parametrize(
    ("references", "related_materials"),
    [
        ((), None),
        (
            ["https://a.org", "https://b.org"],
            [
                {"identifier": url, "identifier_type": "URL", "relation": "References"}
                for url in ("https://a.org", "https://b.org")
            ],
        ),
    ],
    ids=["no-references", "references"],
)
def test_create_article(
    capsys: pytest.CaptureFixture,
    references: list[str],
    related_materials: list[dict[str, str]] | None,
) -> None:
    """Creation POSTs the V3 payload (metadata under fields, no V2 defined_type,
    tags or references keys) and returns the new item's entity_id.
    """
    metadata = figshare.dataset_item_metadata(
        "Test", "Desc", ("tag1", "tag2"), references=references
    )
    fields = {
        "title": "Test",
        "description": "Desc",
        "keywords": ["tag1", "tag2"],
        "categories": [{"id": 25162}, {"id": 25144}, {"id": 25186}],
    }
    if related_materials:
        fields["related_materials"] = related_materials
    assert metadata == {"item_type_name": "dataset", "fields": fields}

    with patch(
        "matbench_discovery.remote.figshare.make_request",
        return_value={"entity_id": 12345, "location": "loc", "warnings": []},
    ) as request:
        assert figshare.create_article(metadata) == 12345

    request.assert_called_once_with(
        "POST", "https://api.figshare.com/v3/account/items", data=metadata
    )
    assert capsys.readouterr().out == "Created article: loc titled Test\n"


@pytest.mark.parametrize(
    "test_data,expected_size,expected_md5",
    [
        (b"", 0, "d41d8cd98f00b204e9800998ecf8427e"),  # Empty
        (b"hello world", 11, "5eb63bbbe01eeed093cb22bb8f5acdc3"),  # Regular
    ],
)
def test_get_file_hash_and_size_variants(
    test_data: bytes,
    expected_size: int,
    expected_md5: str,
    tmp_path: Path,
) -> None:
    """Test file hash and size calculation with different file contents."""
    test_file = tmp_path / "test_file"
    test_file.write_bytes(test_data)

    md5, size = figshare.get_file_hash_and_size(str(test_file))
    assert size == expected_size
    assert md5 == expected_md5


SINGLE_PART = [{"partNo": 1, "startOffset": 0, "endOffset": 9}]


@pytest.mark.parametrize(
    "file_parts,file_name,content",
    [
        (SINGLE_PART, "models/arch/model/2025-01-01-discovery.csv.gz", b"test data!"),
        (  # custom name and multiple parts
            [
                {"partNo": 1, "startOffset": 0, "endOffset": 4},
                {"partNo": 2, "startOffset": 5, "endOffset": 9},
            ],
            "renamed.dat",
            b"test data!",
        ),
        (SINGLE_PART, "edited.dat", b"test data?"),  # same-size edit
        (SINGLE_PART, "resized.dat", b"short"),
    ],
)
def test_upload_file_to_figshare_variants(
    content: bytes,
    file_parts: list[dict[str, int]],
    file_name: str,
    tmp_path: Path,
) -> None:
    """Upload only the bytes selected for publication, rejecting any later edit."""
    path = tmp_path / "upload_test_file"
    path.write_bytes(b"test data!")
    md5, size = figshare.get_file_hash_and_size(str(path))
    path.write_bytes(content)
    uploaded = bytearray()

    def request(method: str, url: str, **kwargs: object) -> dict:
        if method == "PUT":
            chunk = kwargs["data"]
            assert isinstance(chunk, bytes)
            uploaded.extend(chunk)
        elif method == "GET" and url == "upload_url":
            return {"parts": file_parts}
        return {
            "location": "file_location",
            "id": 67890,
            "upload_url": "upload_url",
            "status": "available",
            "computed_md5": hashlib.md5(uploaded, usedforsecurity=False).hexdigest(),
        }

    upload = partial(
        figshare.upload_file, 12345, str(path), file_name, md5=md5, size=size
    )
    with patch.object(figshare, "make_request", side_effect=request) as api:
        if content != b"test data!":  # same-size edits too, not just resizes
            with pytest.raises(ValueError, match="changed since it was selected"):
                upload()
            api.assert_not_called()
            return
        assert upload() == 67890
    assert api.call_args_list[0].kwargs["data"] == dict(
        name=file_name, md5=md5, size=size
    )
    assert uploaded == content


STORED = {"computed_md5": "abc123", "status": "available"}


@pytest.mark.parametrize(
    ("remote_responses", "expected_error"),
    [
        ([STORED], None),
        # hashing finishes first, then the move out of temporary storage
        ([{}, STORED | {"status": "moving_to_final"}, STORED], None),
        ([STORED | {"status": "ic_success"}], "processing"),
        ([{"computed_md5": "corrupt"}], "Figshare stored"),
        ([{}, {}, {}], "processing"),
    ],
)
def test_verify_upload(
    remote_responses: list[dict[str, str]], expected_error: str | None
) -> None:
    """Only final storage with a matching checksum completes verification."""
    with (
        patch(
            "matbench_discovery.remote.figshare.make_request",
            side_effect=remote_responses,
        ),
        patch("matbench_discovery.remote.figshare.time.sleep") as sleep,
    ):
        if expected_error:
            with pytest.raises(ValueError, match=expected_error):
                figshare.verify_upload(1, 2, "abc123", attempts=len(remote_responses))
        else:
            figshare.verify_upload(1, 2, "abc123", attempts=len(remote_responses))
    # backoff only between polls, never after the final one
    assert sleep.call_count == len(remote_responses) - 1
    # exponential backoff, capped so slow Figshare hashing gets minutes, not seconds
    assert [call.args[0] for call in sleep.call_args_list] == [
        min(2**attempt, 30) for attempt in range(sleep.call_count)
    ]


DUMMY_FILES = [
    {"name": "file1.txt", "id": 1, "md5": "abc123", "size": 100, "status": "ok"},
    {"name": "file2.txt", "id": 2, "md5": "def456", "size": 200, "status": "ok"},
]


@pytest.mark.parametrize(
    "pages",
    [
        [[]],
        [DUMMY_FILES],
        [[{"name": f"file-{idx}.txt", "id": idx} for idx in range(1000)], DUMMY_FILES],
    ],
    ids=["empty", "single-page", "paginated"],
)
@pytest.mark.parametrize(
    ("published", "path"), [(False, "account/items"), (True, "items")]
)
def test_list_article_files(
    pages: list[list[dict[str, Any]]], published: bool, path: str
) -> None:
    """Collect all files and request consecutive pages until a short page arrives,
    from the draft (account) or the public published version.
    """
    with patch(
        "matbench_discovery.remote.figshare.make_request",
        side_effect=pages,
    ) as request:
        assert figshare.list_article_files(12345, published=published) == [
            file for page in pages for file in page
        ]

    base_url = f"https://api.figshare.com/v3/{path}/12345/files?page_size=1000"
    assert [mock_call.args for mock_call in request.call_args_list] == [
        ("GET", f"{base_url}&page={page}") for page in range(1, len(pages) + 1)
    ]


def test_list_article_files_errors(capsys: pytest.CaptureFixture) -> None:
    """Test list_article_files HTTP error handling."""
    mock_response = MagicMock()
    mock_response.raise_for_status.side_effect = requests.HTTPError(
        response=MagicMock(status_code=404)
    )

    with patch("requests.request", return_value=mock_response):
        # should return empty list for 404 errors
        assert figshare.list_article_files(12345) == []
        assert figshare.article_files_by_name(12345) == {}

    stdout, stderr = capsys.readouterr()
    assert not stdout
    assert not stderr

    mock_response.raise_for_status.side_effect = requests.HTTPError(
        response=MagicMock(status_code=500)
    )
    with (
        patch("requests.request", return_value=mock_response),
        pytest.raises(requests.HTTPError, match="\nbody="),
    ):
        figshare.list_article_files(12345)


@pytest.mark.parametrize(
    "files,expected",
    [
        ([], {}),  # Empty list case
        (  # a repeated name keeps every copy
            [
                {"name": "file1.txt", "id": 1, "computed_md5": "abc123"},
                {"name": "test.txt", "id": 2, "computed_md5": "def456"},
                {"name": "test.txt", "id": 3, "computed_md5": "ghi789"},
            ],
            {
                "file1.txt": [{"id": 1, "computed_md5": "abc123"}],
                "test.txt": [
                    {"id": 2, "computed_md5": "def456"},
                    {"id": 3, "computed_md5": "ghi789"},
                ],
            },
        ),
    ],
)
def test_article_files_by_name(
    files: list[dict[str, Any]], expected: dict[str, list[dict[str, Any]]]
) -> None:
    """article_files_by_name groups files by name without mutating the input."""
    original_files = [file.copy() for file in files]
    with patch("matbench_discovery.remote.figshare.make_request", return_value=files):
        assert figshare.article_files_by_name(12345) == expected
    assert files == original_files


@pytest.mark.parametrize(
    "filename,existing_names,expected_similar",
    [
        (KAPPA_FILE, [], []),  # no candidates
        # a match needs same family, same subfolder, same task and high similarity
        (KAPPA_FILE, ["models/model2/ver1/f-kappa-103.json.gz"], []),
        (KAPPA_FILE, ["models/model1/ver1/f-phonon-50.json.gz"], []),
        (KAPPA_FILE, ["models/model1/ver2/f-kappa-103.json.gz"], []),
        (KAPPA_FILE, [KAPPA_FILE.replace("ver1/", "ver1/nested/")], []),
        (KAPPA_FILE, [KAPPA_FILE], []),  # never the file's own name
        (
            "models/model1/ver1/file-kappa-103-v1.json.gz",
            ["models/model1/ver1/file-kappa-103-v2.json.gz"],
            ["models/model1/ver1/file-kappa-103-v2.json.gz"],
        ),
        (  # every qualifying candidate is returned
            KAPPA_FILE,
            [
                "models/model1/ver1/file1-kappa-103.json.gz",
                "models/model1/ver1/file2-kappa-103.json.gz",
                "models/model2/ver1/file-kappa-103.json.gz",
            ],
            [
                "models/model1/ver1/file1-kappa-103.json.gz",
                "models/model1/ver1/file2-kappa-103.json.gz",
            ],
        ),
        # same folder and task, but below the 0.7 similarity ratio
        (KAPPA_FILE, ["models/model1/ver1/sample-kappa-103.h5"], []),
    ],
)
def test_find_similar_files(
    filename: str, existing_names: list[str], expected_similar: list[str]
) -> None:
    """Test find_similar_files with various scenarios."""
    assert figshare.find_similar_files(filename, existing_names) == expected_similar


@pytest.mark.parametrize("suffix_idx", range(6))
def test_similar_files_keep_artifact_roles_and_directories(suffix_idx: int) -> None:
    """Match dates without conflating complementary artifacts, settings or folders."""
    suffixes = [
        "phonons-kappa-103.json.gz",
        "phonons-kappa-103-forces.h5",
        "phonons-kappa-103-phonons.json.gz",
        "phonons-kappa-103-run-info.json",
        "geo-opt.jsonl.gz",
        "geo-opt-index.json.gz",
    ]
    directory = "models/mace/mace-mp-0/harmonic"
    candidates = [
        f"{folder}/2026-09-05-{suffix}"
        for folder in (directory, f"{directory}/other")
        for suffix in suffixes
    ]
    suffix = suffixes[suffix_idx]
    assert figshare.find_similar_files(
        f"{directory}/2026-09-06-{suffix}", candidates
    ) == [f"{directory}/2026-09-05-{suffix}"]


def test_reviewed_retry_after_delete(monkeypatch: pytest.MonkeyPatch) -> None:
    """An interrupted replacement explains only its own missing former draft ID."""
    old = {"id": 123, "size": 128, "computed_md5": "1" * 32}
    new = {"id": 321, "size": 234, "computed_md5": "2" * 32, "status": "available"}
    name = "reference.h5"
    selected = {321: (name, "2" * 32, 234)}
    public = {name: [old]}
    draft = {name: [old, new, dict(old, id=999)]}

    def delete(_id: int, file_id: int) -> None:
        assert file_id == 123
        draft[name] = [new]

    publish = MagicMock(side_effect=RuntimeError("remote failure"))
    monkeypatch.setattr(
        figshare,
        "article_files_by_name",
        lambda _id, published=False: public if published else draft,
    )
    monkeypatch.setattr(figshare, "delete_file", delete)
    monkeypatch.setattr(figshare, "publish_article", publish)
    # A same-name, same-digest copy can neither be deleted nor published.
    with pytest.raises(RuntimeError, match="unreviewed"):
        figshare.publish_reviewed_files(9, selected, {123, 999})
    with pytest.raises(RuntimeError, match="Unexpected draft"):
        figshare.publish_reviewed_files(9, selected, {123})
    assert draft[name].pop()["id"] == 999
    new["status"] = "moving_to_final"
    with pytest.raises(RuntimeError, match="still processing"):
        figshare.publish_reviewed_files(9, selected, {123})
    assert draft[name] == [old, new]
    new["status"] = "available"
    with pytest.raises(RuntimeError, match="remote failure"):
        figshare.publish_reviewed_files(9, selected, {123})
    assert draft == {name: [new]}
    assert public == {name: [old]}

    draft["unrelated.h5"] = draft.pop(name)
    with pytest.raises(RuntimeError, match="Unexpected draft"):
        figshare.publish_reviewed_files(
            9, {321: ("unrelated.h5", "2" * 32, 234)}, set()
        )
    publish.assert_called_once_with(9)
    assert public == {name: [old]}
    draft[name] = draft.pop("unrelated.h5")
    publish.side_effect = lambda _id: public.update(draft)
    figshare.publish_reviewed_files(9, selected, set())
    assert public == {name: [new]}
