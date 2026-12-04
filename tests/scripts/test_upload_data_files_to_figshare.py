"""Tests for syncing the Data Files Figshare article without network access."""

import hashlib
from pathlib import Path

import pytest

import scripts.upload_data_files_to_figshare as upload_data
from matbench_discovery.enums import DataFiles
from matbench_discovery.model_yaml import round_trip_yaml

DATA_FILE = DataFiles.wbm_summary
PYPROJECT = {"keywords": ["mlip"], "urls": {"Repo": "https://example.com"}}


LOCAL = b"wbm summary"
LOCAL_MD5 = hashlib.md5(LOCAL).hexdigest()  # noqa: S324
UPLOAD = ("upload", (1, DATA_FILE.rel_path))
STALE_DRAFT = [(7, "0" * 32)]  # (id, md5) of the draft's copies; 7 is published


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
        (STALE_DRAFT, 0, False, [UPLOAD, ("delete", 7)], None),
        # a configured article that's missing raises instead of creating a duplicate
        (STALE_DRAFT, None, False, LookupError, None),
    ],
    ids=["unchanged", "upload", "dry-run", "recover-draft", "unpublished", "missing"],
)
def test_sync_matches_remote_by_rel_path(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    draft: list[tuple[int, str]],
    version: int | None,
    dry_run: bool,
    expected_calls: list[tuple[str, object]] | type[LookupError],
    url_id: int | None,
) -> None:
    """Remote copies match by upload name and md5; uploads, deletions, publishes and
    YAML writes follow.
    """
    local_file = tmp_path / DATA_FILE.rel_path
    local_file.parent.mkdir(parents=True)
    local_file.write_bytes(LOCAL)
    yaml_path = tmp_path / "data-files.yml"
    registry = {DATA_FILE.name: {"description": "WBM summary"}}
    with open(yaml_path, mode="w", encoding="utf-8") as file:
        round_trip_yaml.dump(registry, file)

    calls: list[tuple[str, object]] = []
    monkeypatch.setattr(upload_data, "DEFAULT_CACHE_DIR", str(tmp_path))
    figshare = upload_data.figshare
    article = None if version is None else {"version": version}
    monkeypatch.setattr(figshare, "get_article", lambda _id: article)

    def list_files(_id: int, *, published: bool = False) -> list[dict[str, object]]:
        """Draft copies (uploads keep their cache-dir-relative name) or published."""
        copies = [(7, draft[0][1])] if published else draft
        return [
            {"name": DATA_FILE.rel_path, "id": file_id, "computed_md5": md5}
            for file_id, md5 in copies
            if version or not published  # nothing published yet at version 0
        ]

    monkeypatch.setattr(figshare, "list_article_files", list_files)
    for name, record in {
        "create_article": lambda meta: calls.append(("create", meta)),
        "upload_file": lambda article_id, _path, file_name: (
            calls.append(("upload", (article_id, file_name))) or 8
        ),
        "delete_file": lambda _article_id, file_id: calls.append(("delete", file_id)),
        "publish_article": lambda _article_id: calls.append(("publish", 1)),
    }.items():
        monkeypatch.setattr(figshare, name, record)

    if expected_calls is LookupError:
        with pytest.raises(LookupError, match="article_id=1 not found"):
            upload_data.main(str(yaml_path), 1, PYPROJECT, files=[DATA_FILE])
        assert calls == []
        return
    exit_code = upload_data.main(
        str(yaml_path), 1, PYPROJECT, files=[DATA_FILE], dry_run=dry_run
    )

    assert exit_code == 0
    assert calls == expected_calls
    with open(yaml_path, encoding="utf-8") as file:
        written = round_trip_yaml.load(file)
    if url_id is None:
        assert written == registry
    else:
        assert written[DATA_FILE.name]["md5"] == LOCAL_MD5
        assert written[DATA_FILE.name]["url"].endswith(f"/{url_id}")
    if dry_run:
        assert "[dry-run] Would upload" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("registry", "write_file", "error", "match"),
    [
        # an explicitly requested file that is missing locally must not be skipped
        ({DATA_FILE.name: {"description": "WBM summary"}}, False, FileNotFoundError,
         "Requested --files missing locally"),
        # new entries need a real description, no "Description needed" placeholder
        ({DATA_FILE.name: {"description": ""}}, True, ValueError, "Add a description"),
    ],
)  # fmt: skip
def test_sync_rejects_missing_or_undescribed_files(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    registry: dict[str, dict[str, str]],
    write_file: bool,
    error: type[Exception],
    match: str,
) -> None:
    """Invalid requests fail before any Figshare call."""
    if write_file:
        local_file = tmp_path / DATA_FILE.rel_path
        local_file.parent.mkdir(parents=True)
        local_file.write_bytes(b"wbm summary")
    yaml_path = tmp_path / "data-files.yml"
    with open(yaml_path, mode="w", encoding="utf-8") as file:
        round_trip_yaml.dump(registry, file)
    monkeypatch.setattr(upload_data, "DEFAULT_CACHE_DIR", str(tmp_path))
    # reaching Figshare would raise AttributeError instead of the validation error
    monkeypatch.delattr(upload_data.figshare, "get_article")
    with pytest.raises(error, match=match):
        upload_data.main(str(yaml_path), 1, PYPROJECT, files=[DATA_FILE])


@pytest.mark.parametrize(
    ("argv", "expected"),
    [
        ([], {"files": None, "dry_run": False}),
        (["-n", "--files", DATA_FILE.name], {"files": [DATA_FILE], "dry_run": True}),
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
