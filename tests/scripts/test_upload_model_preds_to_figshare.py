"""Tests for archiving model prediction files to Figshare without network access."""

import hashlib
import os
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Literal
from unittest.mock import MagicMock, PropertyMock

import pytest

import scripts.upload_model_preds_to_figshare as upload
from matbench_discovery.data import round_trip_yaml
from matbench_discovery.enums import Model

MODEL = Model["mace_mp_0"]
PRED_REL = "models/arch/model/geo-opt.jsonl.gz"
ANALYSIS_REL = "models/arch/model/geo-opt-symprec=1e-2.csv.gz"
REPRO_REL = "models/arch/model/old-run.jsonl.gz"  # reproducibility.runs[0].file
FORCE_REL = "models/arch/model/2026-11-09-phonons-kappa-103-forces.h5"
TASKS = {"geo_opt": {"label": "Geo-opt", "description": "Relaxed structures"}}
ARTIFACT = b"artifact"  # every local or fetched file's (declared) content
ARTIFACT_MD5 = hashlib.md5(ARTIFACT).hexdigest()  # noqa: S324
SUBMITTER_URL = "https://example.com/geo-opt.jsonl.gz"
EXISTING_IDS = {PRED_REL: 5, ANALYSIS_REL: 6, REPRO_REL: 7, FORCE_REL: 8}
FileType = Literal["all", "analysis", "force", "phonon", "pred"]
figshare = upload.figshare


def listing(ids: dict[str, int]) -> dict[str, dict[str, Any]]:
    """Figshare file listing of ARTIFACT copies with the given names and IDs."""
    return {
        name: {"id": file_id, "computed_md5": ARTIFACT_MD5, "size": 8}
        for name, file_id in ids.items()
    }


LISTED = listing(EXISTING_IDS)
LISTINGS = {  # (article_id, published) -> file listing
    None: {},
    "published": {(2, False): LISTED, (2, True): LISTED},
    # a draft left by a failed run publishes even if the filter selects no ref
    "draft": {(2, False): LISTED},
    # a draft re-upload keeps its name but gets a new ID: still needs publishing
    "reuploaded": {(2, False): LISTED, (2, True): listing(dict.fromkeys(LISTED, 1))},
    # the full older article's published files are archived, its draft ones aren't
    "older": {(1, False): LISTED, (1, True): LISTED},
    "older_draft": {(1, False): LISTED},
}


@pytest.fixture
def archive(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SimpleNamespace:
    """Archive MODEL's geo_opt refs from tmp_path into articles (1, 2) with Figshare
    stubbed: ``listings[article_id, published]`` are the file listings; fetches,
    uploads, deletes and publishes are recorded.
    """
    yaml_path = f"{tmp_path}/models/arch/model.yml"
    env = SimpleNamespace(listings={}, fetched=[], uploads=[], deletes=[], published=[])

    def resolve(_yaml_path: str, rel_path: str) -> str:
        if not os.path.isfile(path := f"{tmp_path}/{rel_path}"):
            raise FileNotFoundError(path)
        return path

    def fetch(path: str, *, url: str | None, **_kwargs: object) -> None:
        if url is None:  # like the verified download without a URL
            raise FileNotFoundError(path)
        env.fetched.append(url)
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_bytes(ARTIFACT)

    monkeypatch.setattr(Model, "yaml_path", PropertyMock(return_value=yaml_path))
    monkeypatch.setattr(upload, "ROOT", str(tmp_path))
    monkeypatch.setattr(upload, "resolve_artifact_path", resolve)
    monkeypatch.setattr(upload, "resolve_verified_file", fetch)
    monkeypatch.setattr("builtins.input", lambda _prompt: "y")  # delete similar files
    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "geo_opt", (1, 2))
    for name, stub in {
        "get_article": lambda _id: {"version": 1},
        "get_existing_files": lambda article_id, published=False: {
            **env.listings.get((article_id, published), {})  # fresh copy
        },
        "upload_file": lambda article_id, _path, name: (
            env.uploads.append((article_id, name)) or 20 + len(env.uploads)
        ),
        "delete_file": lambda *ids: env.deletes.append(ids),
        "publish_article": env.published.append,
        "make_request": MagicMock(side_effect=AssertionError("no network")),
    }.items():
        monkeypatch.setattr(figshare, name, stub)

    def written() -> dict[str, Any]:
        with open(yaml_path, encoding="utf-8") as file:
            return round_trip_yaml.load(file)["metrics"]["geo_opt"]

    def run(
        metrics: dict[str, Any],
        local: dict[str, bytes],
        file_type: FileType = "all",
        **flags: bool,
    ) -> None:
        """Write the local files and YAML, then archive."""
        for rel_path, content in local.items():
            (tmp_path / rel_path).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / rel_path).write_bytes(content)
        os.makedirs(os.path.dirname(yaml_path), exist_ok=True)
        with open(yaml_path, mode="w", encoding="utf-8") as file:
            round_trip_yaml.dump({"metrics": {"geo_opt": metrics}}, file)
        upload.update_one_modeling_task_article(
            "geo_opt", [MODEL], modeling_tasks=TASKS, file_type=file_type, **flags
        )

    env.run, env.written = run, written
    return env


@pytest.mark.parametrize(
    ("items", "expected"),
    [
        (["a", "c"], ["a", "c"]),  # explicit inclusions
        (["!b"], ["a", "c"]),  # exclusions start from all items
        (["a", "b", "!b"], ["a"]),  # exclusions beat inclusions
        (["!d"], None),  # typos (also behind !) are usage errors
    ],
)
def test_process_exclusion_prefixes(
    items: list[str], expected: list[str] | None
) -> None:
    """Explicit items win over the full list; ``!`` prefixes always exclude."""
    with nullcontext() if expected else pytest.raises(SystemExit):
        assert upload.process_exclusion_prefixes(items, ["a", "b", "c"]) == expected


@pytest.mark.parametrize(
    ("file_type", "listed", "flags"),
    [
        ("all", None, {}),
        ("analysis", None, {}),
        ("force", None, {}),
        ("all", "published", {}),
        ("phonon", "draft", {}),
        ("pred", "reuploaded", {}),
        ("all", "older", {}),
        ("all", "older_draft", {}),
        ("all", "published", dict(dry_run=True)),
        # forced re-uploads delete each newest-article copy once, never older ones
        ("all", "published", dict(force_reupload=True)),
        ("all", "older", dict(force_reupload=True)),
    ],
)
def test_upload_writes_file_refs_back_to_yaml(
    archive: SimpleNamespace,
    file_type: FileType,
    listed: str | None,
    flags: dict[str, bool],
) -> None:
    """Uploads or same-hash matches write url/size/md5 to the filtered refs only."""
    archive.listings = LISTINGS[listed]
    metrics = {
        "pred_file": {"name": PRED_REL},
        "force_file": {"name": FORCE_REL},
        "symprec=1e-2": {"analysis_file": {"name": ANALYSIS_REL}, "n_sym_ops_mae": 0.1},
        "reproducibility": {"runs": [{"label": "old", "file": {"name": REPRO_REL}}]},
    }
    archive.run(
        metrics, dict.fromkeys(EXISTING_IDS, ARTIFACT), file_type=file_type, **flags
    )
    written = archive.written()
    refs = {
        PRED_REL: written["pred_file"],
        FORCE_REL: written["force_file"],
        ANALYSIS_REL: written["symprec=1e-2"]["analysis_file"],
        REPRO_REL: written["reproducibility"]["runs"][0]["file"],
    }
    kinds = {PRED_REL: "pred", FORCE_REL: "force", ANALYSIS_REL: "analysis"}
    selected = [name for name in refs if file_type in ("all", kinds.get(name))]
    dry_run, forced = flags.get("dry_run", False), flags.get("force_reupload", False)
    uploaded = not dry_run and (forced or listed in (None, "older_draft"))
    assert archive.uploads == ([(2, name) for name in selected] if uploaded else [])
    newest_ids = [(2, file_id) for file_id in EXISTING_IDS.values()]
    assert sorted(archive.deletes) == (
        newest_ids if forced and listed == "published" else []
    )
    # unchanged published files only get their URL recorded, so nothing to publish
    to_publish = uploaded or listed in ("draft", "reuploaded")
    assert archive.published == ([2] if to_publish else [])
    assert written["symprec=1e-2"]["n_sym_ops_mae"] == 0.1  # sibling metrics survive
    for idx, rel_path in enumerate([] if dry_run else selected, start=1):
        file_id = 20 + idx if uploaded else EXISTING_IDS[rel_path]
        url = f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}"
        assert refs.pop(rel_path) == dict(
            name=rel_path, url=url, size=8, md5=ARTIFACT_MD5
        )
    for rel_path, ref in refs.items():
        assert ref == {"name": rel_path}  # filtered out or dry: untouched


@pytest.mark.parametrize(
    ("declared_md5", "local", "archived", "dry_run", "expected"),
    [
        # a name-only ref (new content) needs its local file
        (False, None, False, False, dict(error=FileNotFoundError)),
        # a published ref already archived is recorded as is, without a fetch
        (True, None, True, False, dict(url=5)),
        # one not yet archived is fetched from its URL (dry runs never fetch)
        (True, None, False, False, dict(url=21, fetch=True)),
        (True, None, False, True, {}),
        # a differing local file is never swapped in for the declared content
        (True, b"stale", False, False, dict(error=ValueError)),
    ],
)
def test_archive_resolves_refs_by_declared_md5(
    archive: SimpleNamespace,
    declared_md5: bool,
    local: bytes | None,
    archived: bool,
    dry_run: bool,
    expected: dict[str, Any],
) -> None:
    """A ref with md5 archives exactly that content. Failures write no YAML."""
    pred_ref: dict[str, Any] = {"name": PRED_REL} | (
        {"url": SUBMITTER_URL, "md5": ARTIFACT_MD5} if declared_md5 else {}
    )
    archive.listings = LISTINGS["published" if archived else None]
    with pytest.raises(error) if (error := expected.get("error")) else nullcontext():
        archive.run(
            {"pred_file": pred_ref}, {PRED_REL: local} if local else {}, dry_run=dry_run
        )
    assert archive.fetched == ([SUBMITTER_URL] if expected.get("fetch") else [])
    uploaded = expected.get("url") == 21
    assert archive.uploads == ([(2, PRED_REL)] if uploaded else [])
    assert archive.published == ([2] if uploaded else [])
    if file_id := expected.get("url"):
        url = f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}"
        pred_ref |= dict(url=url, size=8, md5=ARTIFACT_MD5)
    assert archive.written()["pred_file"] == pred_ref


@pytest.mark.parametrize(
    ("stub_name", "stub", "error", "n_uploads"),
    [
        ("publish_article", MagicMock(side_effect=RuntimeError("down")), "down", 1),
        # a full article (Figshare's version cap) fails before anything is uploaded
        ("get_article", lambda _id: {"version": 50}, "cap of 50 versions", 0),
    ],
)
def test_archive_writes_no_url_before_publishing(
    archive: SimpleNamespace,
    monkeypatch: pytest.MonkeyPatch,
    stub_name: str,
    stub: object,
    error: str,
    n_uploads: int,
) -> None:
    """YAML URLs are written only after a successful publish."""
    monkeypatch.setattr(figshare, stub_name, stub)
    metrics = {"pred_file": {"name": PRED_REL}}
    with pytest.raises(RuntimeError, match=error):
        archive.run(metrics, {PRED_REL: ARTIFACT})
    assert archive.written() == metrics
    assert len(archive.uploads) == n_uploads


@pytest.mark.parametrize(
    ("yaml_name", "rel_path", "symlink", "error"),
    [
        # a submitted symlink pointing outside the model directory
        ("model.yml", "model/2025-01-01-discovery.csv.gz", True, "escapes model"),
        # a real file that belongs to a sibling model in the same family
        ("model-b.yml", "model-a/2025-01-01-discovery.csv.gz", False, "must live"),
        # inside the model directory but not a canonical artifact filename
        ("model.yml", "model/preds.csv.gz", False, "Not a canonical"),
    ],
)
def test_archive_rejects_artifact_escaping_model_dir(
    yaml_name: str, rel_path: str, symlink: bool, error: str, tmp_path: Path
) -> None:
    """Archive paths cannot escape the model directory via symlinks or siblings."""
    artifact_path = tmp_path / f"models/arch/{rel_path}"
    artifact_path.parent.mkdir(parents=True)
    if not symlink:
        artifact_path.touch()
    else:
        try:
            artifact_path.symlink_to(tmp_path / "secret")
        except OSError as exc:
            pytest.skip(f"Symlinks unavailable: {exc}")
    with pytest.raises(ValueError, match=error):
        upload.resolve_artifact_path(
            f"{tmp_path}/models/arch/{yaml_name}",
            f"models/arch/{rel_path}",
            str(tmp_path),
        )
