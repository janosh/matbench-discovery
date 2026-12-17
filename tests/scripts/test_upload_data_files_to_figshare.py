"""Tests for syncing the Data Files Figshare article without network access."""

import hashlib
import json
from pathlib import Path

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
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    draft: list[tuple[int, str]],
    version: int | None,
    dry_run: bool,
    expected_calls: list[tuple[str, object]] | type[LookupError],
    url_id: int | None,
) -> None:
    """Match each requested file once by upload name and MD5, even if repeated."""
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
            upload_data.main(str(yaml_path), 1, PYPROJECT, files=[DATA_FILE])
        assert calls == []
        return
    exit_code = upload_data.main(
        str(yaml_path), 1, PYPROJECT, files=[DATA_FILE, DATA_FILE], dry_run=dry_run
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
        ([], {"files": None, "dry_run": False, "md_clips": False}),
        (
            ["-n", "--files", DATA_FILE.name],
            {"files": [DATA_FILE], "dry_run": True, "md_clips": False},
        ),
        (["--md-clips"], {"files": None, "dry_run": False, "md_clips": True}),
        (
            ["--reference-manifest", "plan.json"],
            {
                "files": None,
                "dry_run": False,
                "md_clips": False,
                "reference_manifest": "plan.json",
            },
        ),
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
        assert vars(parser.parse_args(argv)) == {"reference_manifest": None, **expected}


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
    calls: list[tuple[str, object]] = []
    monkeypatch.setattr(figshare, "article_files_by_name", lambda _id: remote)
    monkeypatch.setattr(
        figshare,
        "upload_file",
        lambda _id, _path, name, *, md5, size: (
            calls.append(("upload", (name, md5, size))) or 3
        ),
    )

    def publish(
        _id: int, selected: dict[int, tuple[str, str, int]], replaced: set[int]
    ) -> None:
        assert selected == {
            1: ("md/kept.extxyz.gz", "a" * 32, 10),
            3: ("md/changed.extxyz.gz", "b" * 32, 20),
        }
        calls.append(("replace", replaced))
        calls.append(("publish", set(selected)))

    monkeypatch.setattr(figshare, "publish_reviewed_files", publish)

    monkeypatch.setattr(figshare, "require_article", lambda _id, **_kwargs: {})
    monkeypatch.setattr(
        figshare, "get_file_hash_and_size", lambda _path: ("c" * 32, 20)
    )
    with pytest.raises(ValueError, match="differs from"):
        upload_data.upload_md_reference_clips(str(manifest_path), 9, dry_run=dry_run)
    assert not calls
    monkeypatch.setattr(
        figshare, "get_file_hash_and_size", lambda _path: ("b" * 32, 20)
    )
    upload_data.upload_md_reference_clips(str(manifest_path), 9, dry_run=dry_run)

    written = json.loads(manifest_path.read_text())
    if dry_run:
        assert calls == []
        assert written == manifest
        return
    assert calls == [
        ("upload", ("md/changed.extxyz.gz", "b" * 32, 20)),
        ("replace", {2}),
        ("publish", {1, 3}),
    ]
    prefix = "https://ndownloader.figshare.com/files"
    assert [clip["url"] for clip in written.values()] == [f"{prefix}/1", f"{prefix}/3"]


@pytest.mark.parametrize(
    "failure", ["old_public", "wrong_checksum", "wrong_size", "concurrent", "unrelated"]
)
def test_verify_public_reference_before_registry_update(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    """Stale publication, unrelated files and registry edits block URL updates."""
    yaml_path = tmp_path / "data-files.yml"
    original = f"{DATA_FILE.name}:\n  description: Test\n"
    yaml_path.write_text(original)
    path = tmp_path / DATA_FILE.rel_path
    path.parent.mkdir(parents=True)
    path.write_bytes(LOCAL)
    figshare = upload_data.figshare
    monkeypatch.setattr(upload_data, "DEFAULT_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(figshare, "get_article", lambda _id: {"version": 1})

    def listing(
        _id: int, *, published: bool = False
    ) -> dict[str, list[dict[str, object]]]:
        item: dict[str, object] = dict(id=321, computed_md5=LOCAL_MD5, size=len(LOCAL))
        if not published:
            if failure == "unrelated":
                return {DATA_FILE.rel_path: [item], "foreign": [item | {"id": 999}]}
            return {DATA_FILE.rel_path: [item]}
        if not sent or failure == "old_public":
            return {}
        if failure == "wrong_checksum":
            item["computed_md5"] = "0" * 32
        if failure == "wrong_size":
            item["size"] = 1
        return {DATA_FILE.rel_path: [item]}

    sent: list[int] = []

    def publish(article_id: int) -> None:
        sent.append(article_id)
        if failure == "concurrent":
            yaml_path.write_text(original + "# edited\n")

    monkeypatch.setattr(figshare, "article_files_by_name", listing)
    monkeypatch.setattr(figshare, "publish_article", publish)
    with pytest.raises(
        RuntimeError, match=r"not verified|Registry changed|Unexpected draft"
    ):
        upload_data.main(str(yaml_path), 1, PYPROJECT, files=[DATA_FILE])
    assert yaml_path.read_text() == original + (
        "# edited\n" if failure == "concurrent" else ""
    )
    assert sent == ([] if failure == "unrelated" else [1])


@pytest.mark.parametrize("item", upload_data.FORMAT_REFERENCES)
def test_unreviewed_reference_bytes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, item: DataFiles
) -> None:
    """Require a reviewed conversion before a public reference can be replaced."""
    path = tmp_path / item.rel_path
    path.parent.mkdir(parents=True)
    path.write_bytes(b"not a dataset")
    registry = tmp_path / "data-files.yml"
    registry.write_text(f"{item.name}:\n  description: Test\n  md5: abc\n")
    monkeypatch.setattr(upload_data, "DEFAULT_CACHE_DIR", str(tmp_path))
    monkeypatch.delattr(upload_data.figshare, "get_article")
    with pytest.raises(ValueError, match="requires --reference-manifest"):
        upload_data.main(str(registry), 1, PYPROJECT, files=[item])
