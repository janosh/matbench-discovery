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
FileType = Literal["all", "analysis", "force", "phonon", "pred"]
figshare = upload.figshare


def url_of(file_id: int) -> str:
    """Project download URL of a Figshare file ID."""
    return f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}"


@pytest.fixture
def archive(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SimpleNamespace:
    """Archive MODEL's geo_opt refs from a tmp repo into articles (1, 2), every
    Figshare call stubbed: ``listings[article_id, published]`` are the article file
    listings; hashes, fetches, uploads, deletes and publishes are recorded.
    """
    yaml_path = f"{tmp_path}/models/arch/model.yml"
    env = SimpleNamespace(listings={}, yaml_path=yaml_path)
    env.hashed, env.fetched, env.uploads, env.deletes, env.published = (
        [],
        [],
        [],
        [],
        [],
    )
    get_hash = figshare.get_file_hash_and_size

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
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_bytes(ARTIFACT)
        return path

    monkeypatch.setattr(Model, "yaml_path", PropertyMock(return_value=yaml_path))
    monkeypatch.setattr(upload, "ROOT", str(tmp_path))
    monkeypatch.setattr(upload, "resolve_artifact_path", resolve)
    monkeypatch.setattr(upload, "resolve_verified_file", fetch)
    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "geo_opt", (1, 2))
    for name, stub in {
        "get_article": lambda _id: {"version": 1},
        "get_existing_files": lambda article_id, published=False: {  # fresh copy
            **env.listings.get((article_id, published), {})
        },
        "get_file_hash_and_size": lambda path: (
            env.hashed.append(path) or get_hash(path)
        ),
        "upload_file": lambda article_id, _path, name: (
            env.uploads.append((article_id, name)) or 20 + len(env.uploads)
        ),
        "delete_file": lambda *ids: env.deletes.append(ids),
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
    ("file_type", "listed", "flags"),
    [
        ("all", None, {}),
        ("analysis", None, {}),
        ("force", None, {}),
        ("all", "published", {}),
        # a draft left by a failed run publishes even if the filter selects no ref
        ("phonon", "draft", {}),
        # dry runs hash for exact-match reporting unless a forced upload bypasses it
        ("all", "published", dict(dry_run=True)),
        ("all", "published", dict(dry_run=True, force_reupload=True)),
    ],
)
def test_upload_writes_file_refs_back_to_yaml(
    archive: SimpleNamespace,
    capsys: pytest.CaptureFixture[str],
    file_type: FileType,
    listed: Literal["published", "draft"] | None,
    flags: dict[str, bool],
) -> None:
    """Uploads or same-hash matches write url/size/md5 to the filtered refs only."""
    existing_ids = {PRED_REL: 5, ANALYSIS_REL: 6, REPRO_REL: 7, FORCE_REL: 8}
    if listed:  # all in the newest article
        listing = {
            name: {"id": file_id, "computed_md5": ARTIFACT_MD5, "size": 8}
            for name, file_id in existing_ids.items()
        }
        archive.listings = {
            (2, False): listing,
            (2, True): {"draft": {}}.get(listed, listing),
        }
    metrics = {
        "pred_file": {"name": PRED_REL},
        "force_file": {"name": FORCE_REL},
        "symprec=1e-2": {"analysis_file": {"name": ANALYSIS_REL}, "n_sym_ops_mae": 0.1},
        "reproducibility": {"runs": [{"label": "old", "file": {"name": REPRO_REL}}]},
    }
    written = archive.run(
        metrics, dict.fromkeys(existing_ids, ARTIFACT), file_type=file_type, **flags
    )
    refs = {
        PRED_REL: written["pred_file"],
        FORCE_REL: written["force_file"],
        ANALYSIS_REL: written["symprec=1e-2"]["analysis_file"],
        REPRO_REL: written["reproducibility"]["runs"][0]["file"],
    }
    kinds = {PRED_REL: "pred", FORCE_REL: "force", ANALYSIS_REL: "analysis"}
    selected = [name for name in refs if file_type in ("all", kinds.get(name))]
    dry_run, forced = flags.get("dry_run", False), flags.get("force_reupload", False)
    assert len(archive.hashed) == (0 if forced else len(selected))
    n_skipped = 0 if forced or not listed else len(selected)
    assert (
        f"Skipped (already exists with same hash): {n_skipped}"
        in capsys.readouterr().out
    )
    assert archive.uploads == ([] if listed else [(2, nm) for nm in selected])
    # unchanged published files only get their URL recorded, so nothing to publish
    assert archive.published == ([] if listed == "published" else [2])
    assert written["symprec=1e-2"]["n_sym_ops_mae"] == 0.1  # sibling metrics survive
    for idx, rel_path in enumerate([] if dry_run else selected, start=1):
        file_id = existing_ids[rel_path] if listed else 20 + idx
        assert refs[rel_path] == {
            "name": rel_path,
            "url": url_of(file_id),
            "size": 8,
            "md5": ARTIFACT_MD5,
        }
    for rel_path in set(refs) - set([] if dry_run else selected):
        assert refs[rel_path] == {"name": rel_path}  # filtered out or dry: untouched


@pytest.mark.parametrize(
    ("declared_md5", "local", "archived", "dry_run", "expected"),
    [
        # name-only ref (new content, e.g. a derived sidecar): the local file
        (False, ARTIFACT, None, False, dict(url=21)),
        (False, None, None, False, dict(error=FileNotFoundError)),
        # published ref already in the newest article: recorded as is, no fetch;
        # a draft upload (also a same-name re-upload) left by a failed publish
        # gets published
        (True, None, "published", False, dict(url=5)),
        (True, None, "draft", False, dict(url=5, publish=True)),
        (True, None, "reuploaded", False, dict(url=5, publish=True)),
        # published ref not yet archived: fetched from its URL (dry runs never fetch)
        (True, None, None, False, dict(url=21, fetch=True)),
        (True, None, None, True, {}),
        # a differing local file is never swapped in for the declared content
        (True, b"stale", None, False, dict(error=ValueError)),
    ],
)
def test_archive_resolves_refs_by_declared_md5(
    archive: SimpleNamespace,
    declared_md5: bool,
    local: bytes | None,
    archived: Literal["published", "draft", "reuploaded"] | None,
    dry_run: bool,
    expected: dict[str, Any],
) -> None:
    """A ref with md5 archives exactly that content; one without uploads the local
    file. Any failure raises before a YAML is written.
    """
    pred_ref = {"name": PRED_REL} | (
        {"url": SUBMITTER_URL, "md5": ARTIFACT_MD5} if declared_md5 else {}
    )
    if archived:
        listing = {PRED_REL: {"id": 5, "computed_md5": ARTIFACT_MD5, "size": 8}}
        published = {"draft": {}, "reuploaded": {PRED_REL: {"id": 4}}}
        archive.listings = {
            (2, False): listing,
            (2, True): published.get(archived, listing),
        }
    with pytest.raises(error) if (error := expected.get("error")) else nullcontext():
        archive.run(
            {"pred_file": pred_ref}, {PRED_REL: local} if local else {}, dry_run=dry_run
        )
    assert archive.fetched == ([SUBMITTER_URL] if expected.get("fetch") else [])
    uploaded = expected.get("url") == 21
    assert archive.uploads == ([(2, PRED_REL)] if uploaded else [])
    assert archive.published == ([2] if uploaded or expected.get("publish") else [])
    url_ref = {"url": url_of(expected.get("url", 0)), "size": 8, "md5": ARTIFACT_MD5}
    assert archive.written()["pred_file"] == pred_ref | (
        url_ref if "url" in expected else {}
    )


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
    error = "publish failed" if failure == "publish" else "cap of 50 versions"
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
    re-upload deletes (once, when confirmed) only from the newest article.
    """
    analysis = {ANALYSIS_REL: {"id": 6, "computed_md5": ARTIFACT_MD5, "size": 8}}
    pred_file = {PRED_REL: {"id": 5, "computed_md5": ARTIFACT_MD5, "size": 8}}
    archive.listings = {  # the older article's draft also holds the analysis
        (1, True): pred_file,
        (1, False): pred_file | analysis,
    }
    if force_reupload:  # the newest article holds it too: confirm its deletion
        archive.listings[2, False] = archive.listings[2, True] = analysis
        monkeypatch.setattr("builtins.input", lambda _prompt: "y")
    metrics = {
        "pred_file": {"name": PRED_REL},
        "symprec=1e-2": {"analysis_file": {"name": ANALYSIS_REL}},
    }
    written = archive.run(
        metrics,
        {PRED_REL: ARTIFACT, ANALYSIS_REL: ARTIFACT},
        force_reupload=force_reupload,
    )
    assert archive.deletes == ([(2, 6)] if force_reupload else [])
    uploaded = [PRED_REL, ANALYSIS_REL] if force_reupload else [ANALYSIS_REL]
    assert archive.uploads == [(2, name) for name in uploaded]
    assert archive.published == [2]  # the full article is never republished
    pred_id = 21 if force_reupload else 5
    assert written["pred_file"]["url"] == url_of(pred_id)
    assert written["symprec=1e-2"]["analysis_file"]["url"] == url_of(20 + len(uploaded))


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
