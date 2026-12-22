"""Tests for syncing the Data Files Figshare article without network access."""

import hashlib
import json
from pathlib import Path
from unittest.mock import MagicMock, call

import pytest

import scripts.upload_data_files_to_figshare as upload_data
from matbench_discovery.enums import DataFiles
from matbench_discovery.model_yaml import round_trip_yaml

DATA_FILE = DataFiles.wbm_summary
PYPROJECT = {"keywords": ["mlip"], "urls": {"Repo": "https://example.com"}}


LOCAL = b"wbm summary"
LOCAL_MD5 = hashlib.md5(LOCAL).hexdigest()  # noqa: S324
UPLOAD = ("upload", (1, DATA_FILE.rel_path, LOCAL_MD5, len(LOCAL)))
STALE_DRAFT = [(7, "0" * 32)]  # (id, md5) of the draft's copies; 7 is published
BAD_MD5 = "differs from its registered checksum"
STALE_MD5 = "differ from their registered checksums"


@pytest.fixture
def registry(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Isolate a single local summary and its registry from the real cache."""
    monkeypatch.setattr(upload_data, "DEFAULT_CACHE_DIR", str(tmp_path))
    local = tmp_path / DATA_FILE.rel_path
    local.parent.mkdir(parents=True)
    local.write_bytes(LOCAL)
    path = tmp_path / "data-files.yml"
    # an outdated checksum, which only an explicit --files request may replace
    path.write_text(f"{DATA_FILE.name}:\n  description: WBM summary\n  md5: abc\n")
    return path


@pytest.mark.parametrize(
    ("draft", "version", "dry_run", "expected_calls", "url_id"),
    [
        # a remote copy named by rel_path with the local content is the same file
        ([(7, LOCAL_MD5)], 1, False, [], 7),
        # a changed file uploads before its old copy is deleted, then publishes
        (STALE_DRAFT, 1, False, [UPLOAD, ("delete", 7), ("publish", 1)], 8),
        (STALE_DRAFT, 1, True, [], None),  # dry run never uploads, publishes, writes
        # a run that failed before publishing left its upload in the draft
        ([*STALE_DRAFT, (8, LOCAL_MD5)], 1, False, [("delete", 7), ("publish", 1)], 8),
        # a never-published article waits for manual review, URLs unwritten
        (STALE_DRAFT, 0, False, [UPLOAD], None),
        # a configured article that's missing raises instead of creating a duplicate
        (STALE_DRAFT, None, False, LookupError, None),
    ],
    ids=["unchanged", "upload", "dry-run", "recover-draft", "unpublished", "missing"],
)
def test_sync_matches_remote_by_rel_path(
    registry: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    draft: list[tuple[int, str]],
    version: int | None,
    dry_run: bool,
    expected_calls: list[tuple[str, object]] | type[LookupError],
    url_id: int | None,
) -> None:
    """Match each requested file once by upload name and MD5, even if repeated."""
    original = registry.read_bytes()
    calls: list[tuple[str, object]] = []
    figshare = upload_data.figshare
    article = None if version is None else {"version": version}
    monkeypatch.setattr(figshare, "get_article", lambda _id: article)

    def list_files(_id: int, *, published: bool = False) -> list[dict[str, object]]:
        """Draft copies (uploads keep their cache-dir-relative name) or published."""
        copies = list(draft)
        if published and ("publish", 1) not in calls:
            copies = [(7, draft[0][1])]
        else:
            if UPLOAD in calls:
                copies.append((8, LOCAL_MD5))
            copies = [pair for pair in copies if ("delete", pair[0]) not in calls]
        return [
            {
                "name": DATA_FILE.rel_path,
                "id": file_id,
                "computed_md5": md5,
                "status": "available",
                "size": len(LOCAL),
            }
            for file_id, md5 in copies
            if version or not published  # nothing published yet at version 0
        ]

    monkeypatch.setattr(figshare, "list_article_files", list_files)
    for name, record in {
        "create_article": lambda meta: calls.append(("create", meta)),
        "upload_file": lambda article_id, _path, file_name, *, md5, size: (
            calls.append(("upload", (article_id, file_name, md5, size))) or 8
        ),
        "delete_file": lambda _article_id, file_id: calls.append(("delete", file_id)),
        "publish_article": lambda _article_id: calls.append(("publish", 1)),
    }.items():
        monkeypatch.setattr(figshare, name, record)

    if expected_calls is LookupError:
        with pytest.raises(LookupError, match="article_id=1 not found"):
            upload_data.main(str(registry), 1, PYPROJECT, files=[DATA_FILE])
        assert calls == []
        return
    exit_code = upload_data.main(
        str(registry), 1, PYPROJECT, files=[DATA_FILE, DATA_FILE], dry_run=dry_run
    )

    assert exit_code == 0
    assert calls == expected_calls
    if url_id is None:
        assert registry.read_bytes() == original
    else:
        written = round_trip_yaml.load(registry)[DATA_FILE.name]
        assert written["md5"] == LOCAL_MD5
        assert written["url"].endswith(f"/{url_id}")
    if dry_run:
        assert "[dry-run] Would upload" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("item", "description", "error", "match"),
    [
        (DATA_FILE, "WBM", FileNotFoundError, "Requested --files missing locally"),
        (DATA_FILE, "", ValueError, "Add a description"),
        # a default run never replaces a registered file with a stale cached copy
        (DATA_FILE, "WBM", ValueError, STALE_MD5),
        (DataFiles.wbm_initial_atoms, "Initial", ValueError, BAD_MD5),
        (DataFiles.wbm_relaxed_atoms, "Relaxed", ValueError, BAD_MD5),
        (DataFiles.dynamat_v1_0_md_trajectories, "AIMD", ValueError, BAD_MD5),
    ],
)
def test_sync_rejects_invalid_files(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    item: DataFiles,
    description: str,
    error: type[Exception],
    match: str,
) -> None:
    """Invalid requests fail before any Figshare call."""
    if error is not FileNotFoundError:
        local_file = tmp_path / item.rel_path
        local_file.parent.mkdir(parents=True)
        local_file.write_bytes(b"wbm summary")
    yaml_path = tmp_path / "data-files.yml"
    yaml_path.write_text(f"{item.name}:\n  description: '{description}'\n  md5: abc\n")
    monkeypatch.setattr(upload_data, "DEFAULT_CACHE_DIR", str(tmp_path))
    # reaching Figshare would raise AttributeError instead of the validation error
    monkeypatch.delattr(upload_data.figshare, "get_article")
    files = None if match == STALE_MD5 else [item]
    with pytest.raises(error, match=match):
        upload_data.main(str(yaml_path), 1, PYPROJECT, files=files)


@pytest.mark.parametrize(
    ("argv", "expected"),
    [
        ([], {"files": None, "dry_run": False, "md_clips": False}),
        (
            ["-n", "--files", DATA_FILE.name],
            {"files": [DATA_FILE], "dry_run": True, "md_clips": False},
        ),
        (["--md-clips"], {"files": None, "dry_run": False, "md_clips": True}),
        (["--files", DATA_FILE.name, "--md-clips"], "not allowed with argument"),
        (["--dry"], "unrecognized arguments: --dry"),  # no prefix abbreviations
        (["--files", "not_a_data_file"], "invalid DataFiles value"),
    ],
)
def test_cli_parses_or_rejects_args(
    capsys: pytest.CaptureFixture[str], argv: list[str], expected: dict | str
) -> None:
    """Valid args parse; typos exit with usage errors before any upload."""
    parser = upload_data.build_parser()
    if isinstance(expected, str):
        with pytest.raises(SystemExit, match="2"):
            parser.parse_args(argv)
        assert expected in capsys.readouterr().err
    else:
        assert vars(parser.parse_args(argv)) == expected


@pytest.mark.parametrize("dry_run", [False, True])
def test_upload_md_reference_clips(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, dry_run: bool
) -> None:
    """A clip whose md5 is on Figshare reuses that file; a changed one uploads, replaces
    its stale copy and gets an ndownloader URL; dry runs change nothing.
    """
    manifest = {
        "kept": {"path": "md/kept.extxyz.gz", "md5": "a" * 32, "size": 10},
        "changed": {"path": "md/changed.extxyz.gz", "md5": "b" * 32, "size": 20},
    }
    manifest_path = tmp_path / "md-reference-clips.json"
    manifest_path.write_text(json.dumps(manifest))
    figshare = upload_data.figshare
    remote = {
        "md/kept.extxyz.gz": [{"id": 1, "computed_md5": "a" * 32}],
        "md/changed.extxyz.gz": [{"id": 2, "computed_md5": "0" * 32}],
    }
    calls = MagicMock()
    calls.upload.return_value = 3
    monkeypatch.setattr(figshare, "article_files_by_name", lambda _id: remote)
    monkeypatch.setattr(figshare, "upload_file", calls.upload)
    monkeypatch.setattr(figshare, "publish_reviewed_files", calls.publish)
    monkeypatch.setattr(figshare, "require_article", lambda _id, **_kwargs: {})
    hashes = MagicMock(side_effect=[("c" * 32, 20), ("b" * 32, 20)])
    monkeypatch.setattr(figshare, "get_file_hash_and_size", hashes)
    with pytest.raises(ValueError, match="differs from"):
        upload_data.upload_md_reference_clips(str(manifest_path), 9, dry_run=dry_run)
    assert not calls.mock_calls
    upload_data.upload_md_reference_clips(str(manifest_path), 9, dry_run=dry_run)

    written = json.loads(manifest_path.read_text())
    if dry_run:
        assert not calls.mock_calls
        assert written == manifest
        return
    changed = "md/changed.extxyz.gz"
    local_path = f"{upload_data.DEFAULT_CACHE_DIR}/{changed}"
    selected = {1: ("md/kept.extxyz.gz", "a" * 32, 10), 3: (changed, "b" * 32, 20)}
    assert calls.mock_calls == [
        call.upload(9, local_path, changed, md5="b" * 32, size=20),
        call.publish(9, selected, {2}),
    ]
    prefix = "https://ndownloader.figshare.com/files"
    assert [clip["url"] for clip in written.values()] == [f"{prefix}/1", f"{prefix}/3"]


@pytest.mark.parametrize(
    "failure", ["old_public", "wrong_checksum", "wrong_size", "concurrent", "unrelated"]
)
def test_verify_public_reference_before_registry_update(
    registry: Path, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    """Stale publication, unrelated files and registry edits block URL updates."""
    original = registry.read_bytes()
    item = dict(id=321, computed_md5=LOCAL_MD5, size=len(LOCAL), status="available")
    draft = {DATA_FILE.rel_path: [item]}
    if failure == "unrelated":
        draft["foreign"] = [item | {"id": 999}]
    public = {}
    sent: list[int] = []

    def publish(article_id: int) -> None:
        sent.append(article_id)
        if failure == "old_public":
            return
        if failure == "concurrent":
            registry.write_bytes(original + b"# edited\n")
        changes = {
            "wrong_checksum": {"computed_md5": "0" * 32},
            "wrong_size": {"size": 1},
        }
        public[DATA_FILE.rel_path] = [item | changes.get(failure, {})]

    figshare = upload_data.figshare
    monkeypatch.setattr(figshare, "get_article", lambda _id: {"version": 1})
    monkeypatch.setattr(
        figshare,
        "article_files_by_name",
        lambda _id, published=False: public if published else draft,
    )
    monkeypatch.setattr(figshare, "publish_article", publish)
    expected = {"concurrent": "Registry changed", "unrelated": "Unexpected draft"}
    with pytest.raises(RuntimeError, match=expected.get(failure, "not verified")):
        upload_data.main(str(registry), 1, PYPROJECT, files=[DATA_FILE])
    assert registry.read_bytes() == original + (
        b"# edited\n" if failure == "concurrent" else b""
    )
    assert sent == ([] if failure == "unrelated" else [1])
