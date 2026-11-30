"""Tests for archiving model prediction files to Figshare without network access."""

import hashlib
import os
from collections.abc import Callable
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Literal
from unittest.mock import MagicMock, PropertyMock

import pytest

import scripts.upload_model_preds_to_figshare as upload
from matbench_discovery import repo_relative_path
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
FileType = Literal["all", "analysis", "force", "phonon", "pred"]
figshare = upload.figshare
upload_file_if_needed = figshare.upload_file_if_needed  # before stubbing


def url_of(file_id: int) -> str:
    """Project download URL of a Figshare file ID."""
    return f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}"


@pytest.fixture
def archive(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SimpleNamespace:
    """Archive MODEL's geo_opt refs from a tmp repo into articles (1, 2), every
    Figshare call stubbed: ``listings[article_id, published]`` are the article file
    listings; fetches, uploads and publishes are recorded.
    """
    yaml_path = f"{tmp_path}/models/arch/model.yml"
    env = SimpleNamespace(
        listings={}, fetched=[], uploads=[], published=[], yaml_path=yaml_path
    )

    def resolve(_yaml_path: str, rel_path: str) -> str:
        """Like resolve_artifact_path under tmp_path: missing files raise."""
        if not os.path.isfile(path := f"{tmp_path}/{rel_path}"):
            raise FileNotFoundError(path)
        return path

    def fetch(path: str, *, url: str | None, **_kwargs: object) -> str:
        """Stand in for the verified download, which needs a URL."""
        if url is None:
            raise FileNotFoundError(f"{path} missing and no URL to fetch it from")
        env.fetched.append(url)
        Path(path).write_bytes(ARTIFACT)
        return path

    def fake_upload(article_id: int, _path: str, **kwargs: object) -> tuple[int, bool]:
        """Record the target article and name, return a fresh file ID."""
        env.uploads.append((article_id, kwargs["file_name"]))
        return 20 + len(env.uploads), True

    monkeypatch.setattr(Model, "yaml_path", PropertyMock(return_value=yaml_path))
    monkeypatch.setattr(upload, "ROOT", str(tmp_path))
    monkeypatch.setattr(upload, "resolve_artifact_path", resolve)
    monkeypatch.setattr(upload, "resolve_verified_file", fetch)
    root = str(tmp_path)
    monkeypatch.setattr(
        upload, "repo_relative_path", lambda path: repo_relative_path(path, root)
    )
    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "geo_opt", (1, 2))
    for name, stub in {
        "get_article": lambda _id: {"version": 1},
        "get_existing_files": lambda article_id, published=False: env.listings.get(
            (article_id, published), {}
        ),
        "upload_file_if_needed": fake_upload,
        "publish_article": env.published.append,
        "make_request": MagicMock(side_effect=AssertionError("no network")),
    }.items():
        monkeypatch.setattr(figshare, name, stub)

    def run(
        metrics: dict[str, Any],
        local: dict[str, bytes],
        file_type: FileType = "all",
        **flags: bool,
    ) -> dict[str, Any]:
        """Write the local files and YAML, archive, and return the geo_opt metrics
        read back from the YAML (also after a raise, via env.written()).
        """
        for rel_path, content in local.items():
            (tmp_path / rel_path).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / rel_path).write_bytes(content)
        os.makedirs(os.path.dirname(yaml_path), exist_ok=True)
        with open(yaml_path, mode="w", encoding="utf-8") as file:
            round_trip_yaml.dump({"metrics": {"geo_opt": metrics}}, file)
        upload.update_one_modeling_task_article(
            "geo_opt", [MODEL], modeling_tasks=TASKS, file_type=file_type, **flags
        )
        return env.written()

    def written() -> dict[str, Any]:
        with open(yaml_path, encoding="utf-8") as file:
            return round_trip_yaml.load(file)["metrics"]["geo_opt"]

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
    ("file_type", "same_hash"),
    [("all", False), ("analysis", False), ("force", False), ("all", True)],
)
def test_upload_writes_file_refs_back_to_yaml(
    archive: SimpleNamespace,
    file_type: FileType,
    same_hash: bool,
) -> None:
    """Uploads or same-hash matches write url/size/md5 to the filtered refs only."""
    existing_ids = {PRED_REL: 5, ANALYSIS_REL: 6, REPRO_REL: 7, FORCE_REL: 8}
    if same_hash:  # all published in the newest article
        listing = {
            name: {"id": file_id, "computed_md5": ARTIFACT_MD5, "size": 8}
            for name, file_id in existing_ids.items()
        }
        archive.listings = {(2, False): listing, (2, True): listing}
    metrics = {
        "pred_file": {"name": PRED_REL},
        "force_file": {"name": FORCE_REL},
        "symprec=1e-2": {"analysis_file": {"name": ANALYSIS_REL}, "n_sym_ops_mae": 0.1},
        "reproducibility": {"runs": [{"label": "old", "file": {"name": REPRO_REL}}]},
    }
    written = archive.run(
        metrics, dict.fromkeys(existing_ids, ARTIFACT), file_type=file_type
    )
    refs = {
        PRED_REL: written["pred_file"],
        FORCE_REL: written["force_file"],
        ANALYSIS_REL: written["symprec=1e-2"]["analysis_file"],
        REPRO_REL: written["reproducibility"]["runs"][0]["file"],
    }
    kinds = {PRED_REL: "pred", FORCE_REL: "force", ANALYSIS_REL: "analysis"}
    selected = [name for name in refs if file_type in ("all", kinds.get(name))]
    assert archive.uploads == ([] if same_hash else [(2, nm) for nm in selected])
    # unchanged files only get their existing URL recorded, so nothing to publish
    assert archive.published == ([] if same_hash else [2])
    assert written["symprec=1e-2"]["n_sym_ops_mae"] == 0.1  # sibling metrics survive
    for idx, rel_path in enumerate(selected, start=1):
        file_id = existing_ids[rel_path] if same_hash else 20 + idx
        assert refs[rel_path] == {
            "name": rel_path,
            "url": url_of(file_id),
            "size": 8,
            "md5": ARTIFACT_MD5,
        }
    for rel_path in set(refs) - set(selected):
        assert refs[rel_path] == {"name": rel_path}  # filtered out: untouched


@pytest.mark.parametrize(
    ("declared_md5", "local", "archived", "dry_run", "expected"),
    [
        # name-only ref (new content, e.g. a derived sidecar): the local file
        (False, ARTIFACT, None, False, dict(uploads=2, url=21)),
        (False, None, None, False, dict(uploads=1, error="no URL to fetch")),
        # published ref already in the newest article: recorded as is, no fetch;
        # a draft upload left by a failed publish gets published
        (True, None, "published", False, dict(uploads=0, url=5)),
        (True, None, "draft", False, dict(uploads=0, url=5, publish=True)),
        # published ref not yet archived: fetched from its URL (dry runs never fetch)
        (True, None, None, False, dict(uploads=2, url=21, fetch=True)),
        (True, None, None, True, dict(uploads=0)),
        # a differing local file is never swapped in for the declared content
        (True, b"stale", None, False, dict(uploads=1, error="local file md5")),
    ],
)
def test_archive_resolves_refs_by_declared_md5(
    archive: SimpleNamespace,
    declared_md5: bool,
    local: bytes | None,
    archived: Literal["published", "draft"] | None,
    dry_run: bool,
    expected: dict[str, Any],
) -> None:
    """A ref with md5 archives exactly that content; one without uploads the local
    file. A failing file is reported after the rest are archived and published.
    """
    pred_ref = {"name": PRED_REL} | (
        {"url": SUBMITTER_URL, "md5": ARTIFACT_MD5} if declared_md5 else {}
    )
    metrics = {  # the analysis file (local, name-only) archives alongside
        "pred_file": pred_ref,
        "symprec=1e-2": {"analysis_file": {"name": ANALYSIS_REL}},
    }
    if archived:
        listing = {
            name: {"id": file_id, "computed_md5": ARTIFACT_MD5, "size": 8}
            for name, file_id in ((PRED_REL, 5), (ANALYSIS_REL, 6))
        }
        archive.listings = {(2, False): listing, (2, True): {}}
        if archived == "published":
            archive.listings[2, True] = listing
    local_files = {ANALYSIS_REL: ARTIFACT} | ({PRED_REL: local} if local else {})
    with (
        pytest.raises(RuntimeError, match=f"(?s)1 geo_opt files not archived.*{err}")
        if (err := expected.get("error"))
        else nullcontext()
    ):
        archive.run(metrics, local_files, dry_run=dry_run)
    written = archive.written()
    assert archive.fetched == ([SUBMITTER_URL] if expected.get("fetch") else [])
    assert len(archive.uploads) == expected["uploads"]
    publishes = expected["uploads"] or expected.get("publish")
    assert archive.published == ([2] if publishes else [])
    if "url" in expected:
        assert written["pred_file"] == pred_ref | {
            "url": url_of(expected["url"]),
            "size": 8,
            "md5": ARTIFACT_MD5,
        }
    else:  # failed or dry run: untouched
        assert written["pred_file"] == pred_ref
    # the other file is archived (and its URL recorded) despite a failing one
    assert ("url" in written["symprec=1e-2"]["analysis_file"]) is not dry_run


@pytest.mark.parametrize("failure", ["publish", "full_article"])
def test_archive_writes_no_url_before_publishing(
    archive: SimpleNamespace, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    """YAML URLs are written only after a successful publish, and a full article
    (Figshare's version cap) fails before anything is uploaded.
    """
    metrics = {"pred_file": {"name": PRED_REL}}

    def fail_publish(_article_id: int) -> None:
        raise RuntimeError("publish failed")

    if failure == "publish":
        monkeypatch.setattr(figshare, "publish_article", fail_publish)
    else:  # get_article reads the newest article: (1, 2)[-1]
        full = {2: {"version": figshare.MAX_ARTICLE_VERSIONS}}
        monkeypatch.setattr(figshare, "get_article", full.get)
    error = "publish failed" if failure == "publish" else "append its ID to"
    with pytest.raises(RuntimeError, match=error):
        archive.run(metrics, {PRED_REL: ARTIFACT})
    assert archive.written() == metrics
    assert len(archive.uploads) == (failure == "publish")


@pytest.mark.parametrize("force_reupload", [False, True])
def test_full_article_files_count_only_once_published(
    archive: SimpleNamespace, monkeypatch: pytest.MonkeyPatch, force_reupload: bool
) -> None:
    """With a continuation article, a file published in the full older article is
    archived (no re-upload, its URL recorded) while one only in that article's
    draft, which can never publish, uploads to the newest article. A forced
    re-upload never deletes from the older article.
    """
    pred_file = {PRED_REL: {"id": 5, "computed_md5": ARTIFACT_MD5, "size": 8}}
    archive.listings = {  # the older article's draft also holds the analysis
        (1, True): pred_file,
        (1, False): pred_file
        | {ANALYSIS_REL: {"id": 6, "computed_md5": ARTIFACT_MD5, "size": 8}},
    }
    deletes: list[tuple[int, int]] = []
    monkeypatch.setattr(figshare, "upload_file_if_needed", upload_file_if_needed)
    monkeypatch.setattr(figshare, "delete_file", lambda *ids: deletes.append(ids))
    monkeypatch.setattr(
        figshare,
        "upload_file",
        lambda article_id, _path, name: (
            archive.uploads.append((article_id, name)) or 20 + len(archive.uploads)
        ),
    )
    metrics = {
        "pred_file": {"name": PRED_REL},
        "symprec=1e-2": {"analysis_file": {"name": ANALYSIS_REL}},
    }
    written = archive.run(
        metrics,
        {PRED_REL: ARTIFACT, ANALYSIS_REL: ARTIFACT},
        force_reupload=force_reupload,
    )
    assert deletes == []
    uploaded = [PRED_REL, ANALYSIS_REL] if force_reupload else [ANALYSIS_REL]
    assert archive.uploads == [(2, name) for name in uploaded]
    assert archive.published == [2]  # the full article is never republished
    pred_id = 21 if force_reupload else 5
    assert written["pred_file"]["url"] == url_of(pred_id)
    assert written["symprec=1e-2"]["analysis_file"]["url"] == url_of(20 + len(uploaded))


@pytest.mark.parametrize("force_reupload", [False, True])
def test_dry_run_hashes_only_for_exact_match(
    archive: SimpleNamespace,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    force_reupload: bool,
) -> None:
    """Dry runs hash for exact-match reporting unless forced upload bypasses it, and
    report what they would upload.
    """
    listing = {PRED_REL: {"id": 5, "computed_md5": ARTIFACT_MD5, "size": 8}}
    archive.listings = {(2, False): listing, (2, True): listing}
    get_hash: Callable[[str], tuple[str, int]] = figshare.get_file_hash_and_size

    def fake_hash(file_path: str) -> tuple[str, int]:
        """Fail if forced dry runs perform unnecessary hashing."""
        if force_reupload:
            pytest.fail("forced dry run hashed the artifact")
        return get_hash(file_path)

    monkeypatch.setattr(figshare, "get_file_hash_and_size", fake_hash)
    archive.run(
        {"pred_file": {"name": PRED_REL}},
        {PRED_REL: ARTIFACT},
        dry_run=True,
        force_reupload=force_reupload,
    )
    out = capsys.readouterr().out
    assert ("Skipped (already exists with same hash): 1" in out) is not force_reupload
    assert (f"Would upload {PRED_REL} to article 2" in out) is force_reupload
    assert archive.uploads == archive.published == []


@pytest.mark.parametrize(
    ("yaml_name", "artifact_rel_path", "symlink_target", "error"),
    [
        # a submitted symlink pointing outside the model directory
        (
            "model.yml",
            "models/arch/model/2025-01-01-discovery.csv.gz",
            "secret",
            "escapes model directory",
        ),
        # a real file that belongs to a sibling model in the same family
        (
            "model-b.yml",
            "models/arch/model-a/2025-01-01-discovery.csv.gz",
            None,
            "must live under",
        ),
        # inside the model directory but not a canonical artifact filename
        ("model.yml", "models/arch/model/preds.csv.gz", None, "Not a canonical"),
    ],
)
def test_archive_rejects_artifact_escaping_model_dir(
    yaml_name: str,
    artifact_rel_path: str,
    symlink_target: str | None,
    error: str,
    tmp_path: Path,
) -> None:
    """Archive paths cannot escape the model directory via symlinks or siblings."""
    family_dir = tmp_path / "models/arch"
    artifact_path = tmp_path / artifact_rel_path
    artifact_path.parent.mkdir(parents=True)
    if symlink_target is None:
        artifact_path.touch()
    else:
        try:
            artifact_path.symlink_to(tmp_path / symlink_target)
        except OSError as exc:
            pytest.skip(f"Symlinks unavailable: {exc}")

    with pytest.raises(ValueError, match=error):
        upload.resolve_artifact_path(
            str(family_dir / yaml_name), artifact_rel_path, str(tmp_path)
        )
