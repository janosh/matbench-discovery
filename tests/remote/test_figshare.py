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

pytestmark = pytest.mark.usefixtures("figshare_token")


@pytest.fixture
def figshare_token(monkeypatch: pytest.MonkeyPatch) -> None:
    """Give make_request a dummy token so no test depends on a real one."""
    monkeypatch.setenv("FIGSHARE_TOKEN", "test-token")


@pytest.mark.parametrize(
    ("env_token", "expected"),
    [("from-env", "from-env"), ("from-env\r\n", "from-env"), (" ", None), ("", None)],
)
def test_load_figshare_token(
    monkeypatch: pytest.MonkeyPatch, env_token: str, expected: str | None
) -> None:
    """Token comes from the env var, stripped of whitespace; missing raises."""
    monkeypatch.setenv("FIGSHARE_TOKEN", env_token)
    with (
        nullcontext() if expected else pytest.raises(ValueError, match="FIGSHARE_TOKEN")
    ):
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
        uploader.main(str(yaml_path), 123, files=[])
    else:
        monkeypatch.setattr(Model, "yaml_path", property(lambda _model: str(yaml_path)))
        uploader.update_one_modeling_task_article(
            "phonons", [Model["mace_mp_0"]], modeling_tasks={"phonons": {}}
        )
    assert yaml_path.read_text(encoding="utf-8") == original


@pytest.mark.parametrize("dry_run", [True, False])
def test_task_without_article(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    *,
    dry_run: bool,
) -> None:
    """A task without an article gets an unpublished one, dry runs request nothing."""
    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "phonons", None)
    request = MagicMock(side_effect=[{"entity_id": 12345, "location": "loc"}, []])
    monkeypatch.setattr(figshare, "make_request", request)
    task_info = {"label": "Phonons", "description": "Predict phonons."}
    upload_models.update_one_modeling_task_article(
        "phonons", [], modeling_tasks={"phonons": task_info}, dry_run=dry_run
    )
    stdout = capsys.readouterr().out
    if dry_run:
        assert "Would create new article for task='phonons'" in stdout
        assert not request.called
        return
    assert "MODEL_PRED_ARTICLE_IDS['phonons'] to this ID" in stdout
    items_url = "https://api.figshare.com/v3/account/items"
    creation, listing = request.call_args_list  # nothing uploaded or published
    assert listing.args == (
        "GET",
        f"{items_url}/12345/files?page_size=1000&page=1",
    )
    assert creation.args == ("POST", items_url)
    # V3 payload: metadata under fields, no V2 defined_type or tags keys
    payload = creation.kwargs["data"]
    assert payload.keys() == {"item_type_name", "fields"}
    assert payload["item_type_name"] == "dataset"
    fields = payload["fields"]
    assert fields.keys() == {"title", "description", "keywords", "categories"}
    assert fields["title"] == "Matbench Discovery - Model Predictions for Phonons"
    assert "Predict phonons." in fields["description"]
    assert fields["keywords"][-1] == "task-Phonons"
    assert fields["categories"] == [{"id": 25162}, {"id": 25144}, {"id": 25186}]


@pytest.mark.parametrize(
    ("data", "sent", "timeout", "content", "expected"),
    [
        (None, None, 30, b'{"key": "value"}', {"key": "value"}),
        ({"a": 1}, '{"a": 1}', 30, b"{invalid-json}", b"{invalid-json}"),
        # bytes go out as is, with time for a slow connection to send them
        (b"file part", b"file part", 600, b"", b""),
    ],
)
def test_make_request(
    data: dict[str, int] | bytes | None,
    sent: str | bytes | None,
    timeout: int,
    content: bytes,
    expected: dict[str, str] | bytes,
) -> None:
    """Payloads are JSON unless bytes; responses are parsed if they hold valid JSON."""
    with patch(
        "requests.request", return_value=make_mock_response(content)
    ) as mock_request:
        assert figshare.make_request("PUT", "test_url", data=data) == expected
    mock_request.assert_called_once_with(
        "PUT",
        "test_url",
        headers={"Authorization": "token test-token"},
        data=sent,
        timeout=timeout,
    )


@pytest.mark.parametrize(
    ("error_content", "status_code"),
    [
        (b'{"error": "Invalid token"}', 401),
        (b"", 500),
        (b"\xff", 502),
    ],
)
def test_make_request_errors(error_content: bytes, status_code: int) -> None:
    """Test make_request error handling with various HTTP error codes."""
    response = make_mock_response(error_content, status_code)
    with (
        patch("requests.request", return_value=response),
        pytest.raises(requests.HTTPError) as error,
    ):
        figshare.make_request("GET", "test_url")
    body = error_content.decode(errors="replace")
    assert set(error.value.__notes__) == {f"body={body}", "GET test_url"}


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
        ("GET", {}, (requests.ReadTimeout("stalled"), 200), 2, None),
        # a file part stays locked after a timeout
        ("PUT", {"data": b""}, (requests.ReadTimeout("stalled"), 200), 1, "stalled"),
    ],
)
def test_make_request_retries_transient_errors(
    method: str,
    kwargs: dict[str, Any],
    statuses: tuple[int | Exception, ...],
    n_calls: int,
    error_match: str | None,
) -> None:
    """Transient errors of idempotent or opted-in requests are retried."""
    responses: list[requests.Response | Exception] = []
    for status in statuses:
        if isinstance(status, int):
            response = make_mock_response(b'{"id": 1}', status)
            response.url = "https://api.figshare.com/v3/account"
            response.headers["Content-Type"] = "application/json"
            responses.append(response)
        else:
            responses.append(status)
    with (
        patch("requests.request", side_effect=responses) as mock_request,
        pytest.raises(requests.RequestException, match=error_match)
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
    response = make_mock_response(b'{"id": 12345, "version": 7}', status_code)
    with patch("requests.request", return_value=response):
        if expected is not None:
            article = {"id": 12345, "version": 7} if expected else None
            assert figshare.get_article(12345) == article
            return
        err_msg = "article_url='https://api.figshare.com/v3/account/items/12345'"
        with pytest.raises(requests.HTTPError, match=err_msg):
            figshare.get_article(12345)


@pytest.mark.parametrize(
    ("content", "expected"),
    [
        (b"", ("d41d8cd98f00b204e9800998ecf8427e", 0)),
        (b"hello world", ("5eb63bbbe01eeed093cb22bb8f5acdc3", 11)),
    ],
)
def test_get_file_hash_and_size(
    content: bytes, expected: tuple[str, int], tmp_path: Path
) -> None:
    """Files are identified by MD5 and size in bytes."""
    (path := tmp_path / "test_file").write_bytes(content)
    assert figshare.get_file_hash_and_size(str(path)) == expected


SINGLE_PART = [{"partNo": 1, "startOffset": 0, "endOffset": 9}]


@pytest.mark.parametrize(
    ("file_parts", "file_name", "content"),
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

    def request(method: str, url: str, **kwargs: object) -> dict[str, Any]:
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
        ([STORED | {"status": "ic_success"}] * 45, "processing"),
        ([{"computed_md5": "corrupt"}], "Figshare stored"),
        ([{}] * 45, "processing"),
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
        patch.object(figshare, "time") as time,
        pytest.raises(ValueError, match=expected_error)
        if expected_error
        else nullcontext(),
    ):
        figshare.verify_upload(1, 2, "abc123")
    # capped exponential backoff between polls, never after the final one
    assert [call.args[0] for call in time.sleep.call_args_list] == [
        min(2**attempt, 30) for attempt in range(len(remote_responses) - 1)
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


@pytest.mark.parametrize(
    ("published", "status_code"), [(True, 404), (True, 500), (False, 404)]
)
def test_list_article_files_errors(*, published: bool, status_code: int) -> None:
    """Only a 404 of the published version (never-published article) lists no files."""
    empty = published and status_code == 404
    with (
        patch("requests.request", return_value=make_mock_response(b"", status_code)),
        nullcontext() if empty else pytest.raises(requests.HTTPError, match="\nbody="),
    ):
        assert figshare.list_article_files(12345, published=published) == []


def test_article_files_by_name() -> None:
    """Files are grouped by name, keeping every copy of a repeated name."""
    files = [
        {"name": "file1.txt", "id": 1, "computed_md5": "abc123"},
        {"name": "test.txt", "id": 2, "computed_md5": "def456"},
        {"name": "test.txt", "id": 3, "computed_md5": "ghi789"},
    ]
    with patch.object(figshare, "make_request", side_effect=[files, []]):
        assert figshare.article_files_by_name(12345) == {
            "file1.txt": [{"id": 1, "computed_md5": "abc123"}],
            "test.txt": [
                {"id": 2, "computed_md5": "def456"},
                {"id": 3, "computed_md5": "ghi789"},
            ],
        }
        assert figshare.article_files_by_name(12345) == {}


ROLES = [
    "phonons-kappa-103.json.gz",
    "phonons-kappa-103-forces.h5",
    "phonons-kappa-103-phonons.json.gz",
    "phonons-kappa-103-run-info.json",
    "geo-opt.jsonl.gz",
    "geo-opt-index.json.gz",
]


@pytest.mark.parametrize("role", ROLES)
def test_find_similar_files(role: str) -> None:
    """Only other dates of one artifact match, never its own name, complementary
    artifacts, other settings, folders or models, or undated names.
    """
    directory = "models/mace/mace-mp-0/harmonic"
    filename = f"{directory}/2026-09-06-{role}"
    others = [
        f"{folder}/2026-09-05-{other_role}"
        for folder in (directory, f"{directory}/other", "models/mace/mace-mp-0")
        for other_role in ROLES
    ]
    others += [filename, f"{directory}/{role}", f"{directory}/2026-09-05-v2-{role}"]
    expected = [f"{directory}/{date}-{role}" for date in ("2025-01-31", "2026-09-05")]
    assert figshare.find_similar_files(filename, [expected[0], *others]) == expected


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
