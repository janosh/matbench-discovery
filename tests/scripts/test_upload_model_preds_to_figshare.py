"""Tests for archiving model prediction files to Figshare without network access."""

import gzip
import hashlib
import json
import os
from collections.abc import Callable
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace
from typing import Any, ClassVar, Literal
from unittest.mock import MagicMock, PropertyMock

import pytest

import scripts.upload_model_preds_to_figshare as upload
from matbench_discovery.enums import Model
from matbench_discovery.model_yaml import round_trip_yaml, update_yaml_file
from matbench_discovery.relaxed_structures import (
    geo_index_path,
    read_geo_opt_records,
    write_geo_opt_file,
)
from tests.test_relaxed_structures import verbose_record, without_derived

MODEL = Model["mace_mp_0"]
PRED_REL = "models/arch/model/geo-opt.jsonl.gz"
ANALYSIS_REL = "models/arch/model/geo-opt-symprec=1e-2.csv.gz"
FORCE_REL = "models/arch/model/2026-11-09-phonons-kappa-103-forces.h5"
# reproducibility.runs[0].file: an older run's file, so similarly named to FORCE_REL
REPRO_REL = "models/arch/model/2026-11-08-phonons-kappa-103-forces.h5"
SIMILAR_REL = "models/arch/model/geo-opt-v0.jsonl.gz"  # renamed, no ref names it
TASKS = {"geo_opt": {"label": "Geo-opt", "description": "Relaxed structures"}}
ARTIFACT = b"artifact"  # every local or fetched file's (declared) content
ARTIFACT_MD5 = hashlib.md5(ARTIFACT).hexdigest()  # noqa: S324
SUBMITTER_URL = "https://example.com/geo-opt.jsonl.gz"
EXISTING_IDS = {PRED_REL: 5, ANALYSIS_REL: 6, REPRO_REL: 7, FORCE_REL: 8}
FileType = Literal["all", "analysis", "force", "phonon", "pred"]
figshare = upload.figshare


def listing(
    ids: dict[str, int], md5: str | None = ARTIFACT_MD5
) -> dict[str, list[dict]]:
    """Figshare file listing of one copy per name with the given IDs and md5."""
    return {
        name: [{"id": file_id, "computed_md5": md5, "size": 8}]
        for name, file_id in ids.items()
    }


LISTED = listing(EXISTING_IDS)
STALE = listing({**EXISTING_IDS, SIMILAR_REL: 9}, "stale")
# earlier runs uploaded copies next to the archived one (ID n): changed (n + 100) or
# not (n + 200). Only the copy the ref's URL names stays, else the newest one with the
# ref's content
DUPLICATED = {
    name: [
        {"id": file_id + offset, "computed_md5": md5, "size": 8}
        for offset, md5 in ((0, ARTIFACT_MD5), (100, "stale"), (200, ARTIFACT_MD5))
    ]
    for name, file_id in EXISTING_IDS.items()
}
LISTINGS = {  # (article_id, published) -> file listing
    None: {},
    "published": {(2, False): LISTED, (2, True): LISTED},
    # a draft left by a failed run publishes even if the filter selects no ref
    "draft": {(2, False): LISTED},
    # a draft re-upload keeps its name but gets a new ID: still needs publishing
    "reuploaded": {(2, False): LISTED, (2, True): listing(dict.fromkeys(LISTED, 1))},
    # same names, other content: each is replaced, never duplicated
    "stale": {(2, False): STALE, (2, True): STALE},
    "duplicate": {(2, False): DUPLICATED, (2, True): DUPLICATED},
    "unhashed": {(2, False): listing({PRED_REL: 5}, md5=None)},  # still hashing
}


@pytest.fixture
def archive(artifact_cache: Path, monkeypatch: pytest.MonkeyPatch) -> SimpleNamespace:
    """Archive MODEL's discovery refs into article 2, recording Figshare calls."""
    yaml_path = f"{artifact_cache}/models/arch/model.yml"
    env = SimpleNamespace(listings={}, fetched=[], uploads=[], deletes=[], published=[])
    env.reregister = {}  # changes another process makes to the uploaded pred_file ref

    def upload_file(
        article_id: int, path: str, name: str, *, md5: str, size: int
    ) -> int:
        """Record the upload while another process edits the model YAML."""
        assert (md5, size) == figshare.get_file_hash_and_size(path)
        if not env.uploads:
            with open(yaml_path, mode="a", encoding="utf-8") as file:
                file.write("notes: edited during upload\n")
            if env.reregister:
                update_yaml_file(
                    yaml_path, "metrics.discovery.pred_file", env.reregister
                )
        env.uploads.append((article_id, name))
        return 20 + len(env.uploads)

    def resolve(_model_dir: str, rel_path: str) -> str:
        if not os.path.isfile(path := f"{artifact_cache}/{rel_path}"):
            raise FileNotFoundError(path)
        return path

    def fetch(path: str, *, url: str | None, **_kwargs: object) -> None:
        if url is None:  # like the verified download without a URL
            raise FileNotFoundError(path)
        env.fetched.append(url)
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_bytes(ARTIFACT)

    monkeypatch.setattr(Model, "yaml_path", PropertyMock(return_value=yaml_path))
    monkeypatch.setattr(upload, "resolve_artifact_path", resolve)
    monkeypatch.setattr(upload, "resolve_verified_file", fetch)
    monkeypatch.setattr("builtins.input", lambda _prompt: "y")  # delete similar files
    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "discovery", 2)
    for name, stub in {
        "get_article": lambda _id: {"version": 1},
        "article_files_by_name": lambda article_id, published=False: {
            **env.listings.get((article_id, published), {})  # fresh copy
        },
        "upload_file": upload_file,
        "delete_file": lambda *ids: env.deletes.append(ids),
        "publish_article": env.published.append,
        "make_request": MagicMock(side_effect=AssertionError("no network")),
    }.items():
        monkeypatch.setattr(figshare, name, stub)

    def written() -> dict[str, Any]:
        with open(yaml_path, encoding="utf-8") as file:
            return round_trip_yaml.load(file)["metrics"]["discovery"]

    def run(
        metrics: dict[str, Any],
        local: dict[str, bytes],
        file_type: FileType = "all",
        **flags: bool,
    ) -> None:
        """Write the local files and YAML, then archive."""
        for rel_path, content in local.items():
            (artifact_cache / rel_path).parent.mkdir(parents=True, exist_ok=True)
            (artifact_cache / rel_path).write_bytes(content)
        os.makedirs(os.path.dirname(yaml_path), exist_ok=True)
        with open(yaml_path, mode="w", encoding="utf-8") as file:
            round_trip_yaml.dump({"metrics": {"discovery": metrics}}, file)
        upload.update_one_modeling_task_article(
            "discovery",
            [MODEL],
            modeling_tasks={
                "discovery": {"label": "Discovery", "description": "Predictions"}
            },
            file_type=file_type,
            dry_run=flags.get("dry_run", False),
            interactive=flags.get("interactive", True),
            force_reupload=flags.get("force_reupload", False),
        )

    env.run, env.written, env.yaml_path = run, written, yaml_path
    return env


@pytest.mark.parametrize(
    ("items", "defaults", "expected"),
    [
        (["a", "c"], None, ["a", "c"]),  # explicit inclusions
        (["!b"], None, ["a", "c"]),  # exclusions start from all items
        (["a", "b", "!b"], None, ["a"]),  # exclusions beat inclusions
        (["!d"], None, None),  # typos (also behind !) are usage errors
        # with defaults: nothing or only exclusions start from them, not all items
        ([], ["a", "b"], ["a", "b"]),
        (["!b"], ["a", "b"], ["a"]),
        (["!c"], ["a", "b"], ["a", "b"]),  # excluding a non-default is a no-op
        (["c", "!a"], ["a", "b"], ["c"]),  # explicit non-defaults are allowed
    ],
)
def test_process_exclusion_prefixes(
    items: list[str], defaults: list[str] | None, expected: list[str] | None
) -> None:
    """Explicit items win over the defaults; ``!`` prefixes always exclude."""
    with nullcontext() if expected else pytest.raises(SystemExit):
        processed = upload.process_exclusion_prefixes(items, ["a", "b", "c"], defaults)
        assert processed == expected


def test_main_parses_exclusions(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Main takes !-prefixed --models and rejects flags it doesn't define."""
    calls: list[tuple[str, list[Model]]] = []
    monkeypatch.setattr(
        upload,
        "update_one_modeling_task_article",
        lambda task, models, **_kwargs: calls.append((task, models)),
    )
    argv = ["--models", "!chgnet_0_3_0", "--tasks", "discovery", "--dry-run"]
    assert upload.main(argv) == 0
    [(task, models)] = calls
    assert task == "discovery"
    # exclusions subtract from the default (active models), not from every lifecycle
    assert models == [model for model in Model.active() if model.name != "chgnet_0_3_0"]
    with pytest.raises(SystemExit, match="2"):  # shared payload flags don't apply
        upload.main(["--full-roster"])
    plan = tmp_path / "manifest.json"
    plan.write_text(json.dumps({"geometry": {MODEL.artifact_dir: {}}}))
    args = ["--geometry-manifest", str(plan), "--dry-run"]
    assert upload.main(args) == 0
    assert calls[1:] == [("geo_opt", [MODEL])]
    with pytest.raises(SystemExit, match="2"):
        upload.main([*args, "--tasks", "phonons"])


@pytest.mark.parametrize(
    ("file_type", "listed", "flags"),
    [
        ("all", None, {}),
        ("analysis", None, {}),
        ("force", None, {}),
        ("all", "published", {}),
        ("phonon", "draft", {}),
        ("pred", "reuploaded", {}),
        # replacing PRED_REL deletes the similarly named SIMILAR_REL once confirmed,
        # never the similarly named FORCE_REL/REPRO_REL: refs name them (when filtered
        # out too)
        ("all", "stale", {}),
        ("force", "stale", {}),
        ("all", "stale", dict(interactive=False)),
        ("all", "duplicate", {}),
        ("force", "duplicate", {}),
        # dry runs delete nothing, forced re-uploads replace every copy
        ("all", "duplicate", dict(dry_run=True)),
        ("all", "duplicate", dict(force_reupload=True)),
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
    refs_in = {  # all but REPRO_REL point to their first archived copy
        name: {"name": name}
        | (
            {}
            if name == REPRO_REL
            else {"url": f"{figshare.DOWNLOAD_URL_PREFIX}/{idx}"}
        )
        for name, idx in EXISTING_IDS.items()
    }
    metrics = {
        "pred_file": refs_in[PRED_REL],
        "force_file": refs_in[FORCE_REL],
        "symprec=1e-2": {"analysis_file": refs_in[ANALYSIS_REL], "n_sym_ops_mae": 0.1},
        "reproducibility": {"runs": [{"label": "old", "file": refs_in[REPRO_REL]}]},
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
    selected = [name for name in refs if file_type in {"all", kinds.get(name)}]
    dry_run, forced = flags.get("dry_run", False), flags.get("force_reupload", False)
    uploaded = not dry_run and (forced or listed in {None, "stale"})
    assert archive.uploads == ([(2, name) for name in selected] if uploaded else [])
    # the copy the ref's URL names, else (REPRO_REL, no URL) the newest same-content one
    newest = 200 if listed == "duplicate" else 0
    kept = {  # REPRO_REL has no URL
        name: None if uploaded else file_id + newest * (name == REPRO_REL)
        for name, file_id in EXISTING_IDS.items()
    }
    draft = LISTINGS[listed].get((2, False), {})
    interactive = flags.get("interactive", True)
    similar_deleted = uploaded and interactive and listed == "stale"
    assert sorted(archive.deletes) == sorted(
        [
            (2, copy["id"])
            for name in ([] if dry_run else selected)
            for copy in draft.get(name, [])
            if copy["id"] != kept[name]
        ]
        + [(2, 9)] * (similar_deleted and PRED_REL in selected)
    )
    # unchanged published files only get their URL recorded, so nothing to publish
    to_publish = uploaded or listed in {"draft", "reuploaded", "duplicate"}
    assert archive.published == ([2] if to_publish and not dry_run else [])
    assert written["symprec=1e-2"]["n_sym_ops_mae"] == 0.1  # sibling metrics survive
    with open(archive.yaml_path, encoding="utf-8") as file:  # and concurrent edits
        assert ("notes" in round_trip_yaml.load(file)) == bool(archive.uploads)
    for idx, rel_path in enumerate([] if dry_run else selected, start=1):
        url = (
            f"{figshare.DOWNLOAD_URL_PREFIX}/{20 + idx if uploaded else kept[rel_path]}"
        )
        assert refs.pop(rel_path) == refs_in[rel_path] | dict(
            url=url, size=8, md5=ARTIFACT_MD5
        )
    for rel_path, ref in refs.items():
        assert ref == refs_in[rel_path]  # filtered out or dry: untouched


def test_ref_changed_during_upload_keeps_its_new_content(
    archive: SimpleNamespace,
) -> None:
    """The uploaded file's URL is never written to a ref that now names another file."""
    archive.reregister = {"name": f"{PRED_REL}-new"}
    with pytest.raises(RuntimeError, match=r"changed during the upload.*pred_file"):
        archive.run({"pred_file": {"name": PRED_REL}}, {PRED_REL: ARTIFACT})
    assert archive.uploads == [(2, PRED_REL)]
    assert archive.written()["pred_file"] == archive.reregister


@pytest.mark.parametrize(
    ("first_md5", "flags", "error"),
    [
        # a forced re-upload uploads a shared name once and both refs point to it
        (ARTIFACT_MD5, dict(force_reupload=True), None),
        # keeping other content for the first ref would delete the second one's copy
        ("stale", {}, "declared by another ref"),
    ],
)
def test_refs_sharing_a_name_archive_one_file(
    archive: SimpleNamespace,
    capsys: pytest.CaptureFixture[str],
    first_md5: str,
    flags: dict[str, bool],
    error: str | None,
) -> None:
    """Refs naming the same file share one archived copy, or fail on other content."""
    archive.listings = LISTINGS["duplicate"]
    shared = {"name": PRED_REL}  # the second ref's content comes from the local file
    runs = [{"label": "old", "file": shared | {"md5": first_md5}}]
    metrics = {"reproducibility": {"runs": runs}, "pred_file": shared}
    with pytest.raises(ValueError, match=error) if error else nullcontext():
        archive.run(metrics, {PRED_REL: ARTIFACT}, **flags)
    if error:  # the first ref's copy is kept, never replaced by the second's
        assert archive.uploads == []
        assert sorted(archive.deletes) == [(2, 5), (2, 205)]
        assert archive.written() == metrics
        return
    assert archive.uploads == [(2, PRED_REL)]
    # the second ref reuses the upload, which is reported once
    stdout = capsys.readouterr().out
    assert "Updated: 1" in stdout
    assert "Skipped (already exists with same hash): 0" in stdout
    assert sorted(archive.deletes) == [(2, 5), (2, 105), (2, 205)]
    url = f"{figshare.DOWNLOAD_URL_PREFIX}/21"
    written = archive.written()
    assert written["pred_file"] == shared | dict(url=url, size=8, md5=ARTIFACT_MD5)
    assert written["reproducibility"]["runs"][0]["file"] == written["pred_file"]


@pytest.mark.parametrize(
    ("declared_md5", "local", "archived", "dry_run", "expected"),
    [
        # a name-only ref (new content) needs its local file
        (False, None, None, False, dict(error=FileNotFoundError)),
        # a copy Figshare hasn't hashed yet never stands in for it
        (False, ARTIFACT, "unhashed", False, dict(url=21)),
        # a published ref already archived is recorded as is, without a fetch
        (True, None, "published", False, dict(url=5)),
        # one not yet archived is fetched from its URL (dry runs never fetch)
        (True, None, None, False, dict(url=21, fetch=True)),
        (True, None, None, True, dict(dry_fetch=True)),  # but reports the fetch
        # a differing local file is never swapped in for the declared content
        (True, b"stale", None, False, dict(error=ValueError)),
    ],
)
def test_archive_resolves_refs_by_declared_md5(
    archive: SimpleNamespace,
    declared_md5: bool,
    local: bytes | None,
    archived: str | None,
    dry_run: bool,
    expected: dict[str, Any],
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A ref with md5 archives exactly that content. Failures write no YAML."""
    pred_ref: dict[str, Any] = {"name": PRED_REL} | (
        {"url": SUBMITTER_URL, "md5": ARTIFACT_MD5} if declared_md5 else {}
    )
    archive.listings = LISTINGS[archived]
    with pytest.raises(error) if (error := expected.get("error")) else nullcontext():
        archive.run(
            {"pred_file": pred_ref}, {PRED_REL: local} if local else {}, dry_run=dry_run
        )
    assert archive.fetched == ([SUBMITTER_URL] if expected.get("fetch") else [])
    # a dry run previews the fetch it would make instead of skipping the ref silently
    dry_fetch = f"{MODEL.name} {PRED_REL}: fetch {SUBMITTER_URL}"
    assert (dry_fetch in capsys.readouterr().out) == bool(expected.get("dry_fetch"))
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
        (
            "get_article",
            lambda _id: {"version": figshare.MAX_ARTICLE_VERSIONS},
            f"cap of {figshare.MAX_ARTICLE_VERSIONS} versions",
            0,
        ),
        # a configured article that's missing (wrong token) is never recreated
        ("get_article", lambda _id: None, "article_id=2 not found", 0),
        # a failed re-upload keeps the copy it would replace
        ("upload_file", MagicMock(side_effect=RuntimeError("up")), "up", 0),
        # a never-published draft waits for manual review, without URLs written
        ("get_article", lambda _id: {"version": 0}, None, 1),
    ],
)
def test_archive_writes_no_url_before_publishing(
    archive: SimpleNamespace,
    monkeypatch: pytest.MonkeyPatch,
    stub_name: str,
    stub: object,
    error: str | None,
    n_uploads: int,
) -> None:
    """YAML URLs are written only after a successful publish, and replaced copies
    deleted only after their replacement uploaded.
    """
    archive.listings = LISTINGS["published"]
    monkeypatch.setattr(figshare, stub_name, stub)
    monkeypatch.setattr(
        figshare, "create_article", MagicMock(side_effect=AssertionError)
    )
    metrics = {"pred_file": {"name": PRED_REL}}
    with (
        pytest.raises((RuntimeError, LookupError), match=error)
        if error
        else nullcontext()
    ):
        archive.run(metrics, {PRED_REL: ARTIFACT}, force_reupload=True)
    assert archive.written() == metrics
    assert len(archive.uploads) == n_uploads
    assert archive.deletes == [(2, EXISTING_IDS[PRED_REL])] * n_uploads
    assert archive.published == []


def test_dry_run_neither_raises_at_cap_nor_prompts(
    archive: SimpleNamespace,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Dry runs at the version cap only warn and never ask to delete similar files."""
    archive.listings = LISTINGS["stale"]
    monkeypatch.setattr(
        figshare, "get_article", lambda _id: {"version": figshare.MAX_ARTICLE_VERSIONS}
    )
    monkeypatch.setattr("builtins.input", MagicMock(side_effect=AssertionError))
    archive.run({"pred_file": {"name": PRED_REL}}, {PRED_REL: ARTIFACT}, dry_run=True)
    stdout = capsys.readouterr().out
    assert f"cap of {figshare.MAX_ARTICLE_VERSIONS} versions" in stdout
    assert "Skipping their deletion" in stdout
    assert archive.uploads == archive.deletes == archive.published == []


@pytest.mark.parametrize(
    ("model_key", "rel_path", "symlink", "error"),
    [
        # a submitted symlink pointing outside the model directory
        ("model", "model/2025-01-01-discovery.csv.gz", True, "escapes model"),
        # a real file that belongs to a sibling model in the same family
        ("model-b", "model-a/2025-01-01-discovery.csv.gz", False, "must live"),
        # inside the model directory but not a canonical artifact filename
        ("model", "model/preds.csv.gz", False, "Not a canonical"),
    ],
)
def test_archive_rejects_artifact_escaping_model_dir(
    model_key: str, rel_path: str, symlink: bool, error: str, artifact_cache: Path
) -> None:
    """Archive paths cannot escape the model directory via symlinks or siblings."""
    artifact_path = artifact_cache / f"models/arch/{rel_path}"
    artifact_path.parent.mkdir(parents=True)
    if not symlink:
        artifact_path.touch()
    else:
        try:
            artifact_path.symlink_to(artifact_cache / "secret")
        except OSError as exc:
            pytest.skip(f"Symlinks unavailable: {exc}")
    with pytest.raises(ValueError, match=error):
        upload.resolve_artifact_path(
            f"models/arch/{model_key}",
            f"models/arch/{rel_path}",
        )


@pytest.fixture
def geo_archive(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> SimpleNamespace:
    """Two genuine verbose submissions and an in-memory Figshare draft."""

    class ArchivedModel(SimpleNamespace):
        metadata: ClassVar = {"lifecycle": "active"}

    models = []
    for model_key in ("first", "second"):
        model_dir = f"models/arch/{model_key}"
        name = f"{model_dir}/2026-10-10-geo-opt.jsonl.gz"
        source = artifact_cache / name
        source.parent.mkdir(parents=True)
        record = verbose_record()
        record["energy"] = record["computed_structure_entry"]["energy"] = -0.25000000005
        source.write_bytes(gzip.compress(json.dumps(record).encode() + b"\n"))
        yaml_path = f"{artifact_cache}/{model_dir}.yml"
        md5, size = figshare.get_file_hash_and_size(str(source))
        ref = dict(name=name, md5=md5, size=size, url=SUBMITTER_URL)
        with open(yaml_path, "w", encoding="utf-8") as stream:
            round_trip_yaml.dump(
                {**ArchivedModel.metadata, "metrics": {"geo_opt": {"pred_file": ref}}},
                stream,
            )
        models.append(
            ArchivedModel(
                artifact_dir=model_dir,
                name=model_key,
                yaml_path=yaml_path,
                source=source,
                ref=ref,
                record=record,
                original=source.read_bytes(),
            )
        )

    env = SimpleNamespace(
        models=models, uploads=[], draft={}, public={}, after_upload=None
    )

    def upload_file(
        _article_id: int, path: str, name: str, *, md5: str, size: int
    ) -> int:
        assert (md5, size) == figshare.get_file_hash_and_size(path)
        env.uploads.append(name)
        file_id = 100 + len(env.uploads)
        env.draft[name] = [dict(id=file_id, computed_md5=md5, size=size)]
        if env.after_upload:
            env.after_upload()
        return file_id

    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "geo_opt", 2)
    monkeypatch.delattr(figshare, "make_request")
    monkeypatch.setattr(figshare, "get_article", lambda _id: {"version": 1})
    monkeypatch.setattr(
        figshare,
        "article_files_by_name",
        lambda _id, published=False: dict(env.public if published else env.draft),
    )
    monkeypatch.setattr(figshare, "upload_file", upload_file)

    def publish_article(_article_id: int) -> None:
        env.public = dict(env.draft)

    monkeypatch.setattr(figshare, "publish_article", publish_article)

    def run(
        *,
        dry_run: bool = False,
        file_type: FileType = "pred",
        manifest: upload.ReviewedFiles | None = None,
    ) -> None:
        upload.update_one_modeling_task_article(
            "geo_opt",
            env.models,
            modeling_tasks=TASKS,
            file_type=file_type,
            interactive=False,
            dry_run=dry_run,
            geometry_manifest=manifest,
        )

    env.run = run
    return env


def read_geo(model: SimpleNamespace) -> dict[str, Any]:
    """Read the actual on-disk task section without a metadata cache."""
    with open(model.yaml_path, encoding="utf-8") as file:
        return round_trip_yaml.load(file)["metrics"]["geo_opt"]


def test_geo_failure_retry(
    geo_archive: SimpleNamespace, artifact_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A failed second YAML write leaves the first consistent and retry reuses both."""
    env = geo_archive
    first, second = env.models
    env.run(dry_run=True)
    assert not env.uploads
    assert not list(artifact_cache.rglob("indexed"))

    def fail_second(
        yaml_path: str, field: str, update: Callable[[dict[str, Any]], dict[str, Any]]
    ) -> None:
        if yaml_path == second.yaml_path:
            raise OSError("second YAML failed")
        update_yaml_file(yaml_path, field, update)

    with monkeypatch.context() as patch:
        patch.setattr(upload, "update_yaml_file", fail_second)
        with pytest.raises(OSError, match="second YAML"):
            env.run()
    assert len(env.uploads) == 4
    assert read_geo(second) == {"pred_file": second.ref}
    assert read_geo(first)["format_version"] == 2
    assert read_geo(first)["pred_file"]["name"] != first.ref["name"]
    env.run()
    assert len(env.uploads) == 4
    for model in env.models:
        section = read_geo(model)
        assert model.source.read_bytes() == model.original
        for key in ("pred_file", "index_file"):
            ref = section[key]
            assert figshare.get_file_hash_and_size(
                str(artifact_cache / ref["name"])
            ) == (ref["md5"], ref["size"])
            assert env.public[ref["name"]][0]["computed_md5"] == ref["md5"]
        path = str(artifact_cache / section["pred_file"]["name"])
        assert list(read_geo_opt_records(path)) == [without_derived(model.record)]
    Path(geo_index_path(path)).write_bytes(b"stale")
    with pytest.raises(ValueError, match="local md5"):
        env.run()


def test_pending_geometry_in_draft(geo_archive: SimpleNamespace) -> None:
    """Matching draft bytes cannot exempt a new submission from optimizer checks."""
    env = geo_archive
    model = env.models[0]
    model.record.pop("converged")
    write_geo_opt_file(str(model.source), [model.record], historical=True)
    name = model.ref["name"]
    md5, size = figshare.get_file_hash_and_size(str(model.source))
    section = dict(
        pred_file=model.ref | dict(md5=md5, size=size),
        format_version=2,
        index_file={"name": geo_index_path(name)},
    )
    Path(model.yaml_path).write_text(
        json.dumps(dict(lifecycle="pending", metrics={"geo_opt": section})),
        encoding="utf-8",
    )
    env.draft[name] = [dict(id=11, computed_md5=md5, size=size)]
    with pytest.raises(ValueError, match="converged"):
        env.run()
    assert not env.public
    assert not env.uploads


@pytest.mark.parametrize(
    "failure", ["publish", "concurrent", "reregister", "missing_publication"]
)
def test_failed_geometry_archive(
    geo_archive: SimpleNamespace, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    """Publication failures and concurrent edits preserve the active references."""
    env = geo_archive
    model = env.models[0]
    env.models = [model]
    if failure == "publish":
        monkeypatch.setattr(
            figshare, "publish_article", MagicMock(side_effect=RuntimeError("failed"))
        )
    elif failure == "missing_publication":
        monkeypatch.setattr(figshare, "publish_article", lambda _id: None)
    elif failure == "concurrent":
        env.after_upload = lambda: model.source.write_bytes(b"new local content")
    else:
        env.after_upload = lambda: update_yaml_file(
            model.yaml_path, "metrics.geo_opt.pred_file", {"name": "different"}
        )
    with pytest.raises(RuntimeError, match=r"changed|failed|not verified"):
        env.run()
    assert read_geo(model)["pred_file"] == (
        model.ref | {"name": "different"} if failure == "reregister" else model.ref
    )
    assert model.source.read_bytes() == (
        b"new local content" if failure == "concurrent" else model.original
    )


@pytest.mark.parametrize("csv_state", ["kept", "removed", "mismatched"])
def test_reviewed_geometry_and_symmetry(
    csv_state: str,
    geo_archive: SimpleNamespace,
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Published sources need reviewed digests and both analysis refs share a file."""
    import scripts.data.repack_public_data as repack

    monkeypatch.setattr(repack, "DEFAULT_CACHE_DIR", str(artifact_cache))
    env = geo_archive
    model = env.models[0]
    env.models = [model]
    model_dir = model.artifact_dir
    for file_id, prec in enumerate(("1e-2", "1e-5"), start=11):
        name = f"{model_dir}/2026-10-10-geo-opt-symprec={prec}-moyo=0.22.0.csv.gz"
        path = artifact_cache / name
        with gzip.open(path, "wt", encoding="utf-8") as file:
            file.write(
                f"material_id,symprec,angle_tolerance,n_sym_ops\nwbm-1-1,{prec},-1.0,12\n"
            )
        md5, size = figshare.get_file_hash_and_size(str(path))
        ref = dict(
            name=name,
            md5=md5,
            size=size,
            url=f"{figshare.DOWNLOAD_URL_PREFIX}/{file_id}",
        )
        env.public[name] = [dict(id=file_id, computed_md5=md5, size=size)]
        if csv_state == "kept":
            env.draft[name] = list(env.public[name])
        if csv_state == "mismatched":
            env.public[name][0]["computed_md5"] = "0" * 32
        update_yaml_file(
            model.yaml_path,
            f"metrics.geo_opt.symprec={prec}",
            {"analysis_file": ref, "n_structures": 1},
        )
    prior = read_geo(model)
    review = str(artifact_cache / "review")
    geom = repack.geometry_record(review, model.ref, build=True)
    sym = repack.symmetry_record(review, model_dir, prior, build=True)
    manifest = upload.ReviewedFiles(
        review, {"geometry": {model_dir: geom}, "symmetry": {model_dir: sym}}
    )
    for module, writer in [
        (upload, "compact_geo_opt_file"),
        (repack, "repack_symmetry_files"),
    ]:
        monkeypatch.delattr(module, writer)
    env.draft[model.ref["name"]] = [
        dict(id=10, computed_md5=model.ref["md5"], size=model.ref["size"])
    ]
    env.public.update(env.draft)
    with pytest.raises(ValueError, match="requires --geometry-manifest"):
        env.run(file_type="all")
    with monkeypatch.context() as patch:
        patch.setitem(geom["outputs"]["index_file"], "sha256", "0" * 64)
        with pytest.raises(ValueError, match="migration output mismatch"):
            env.run(file_type="all", manifest=manifest, dry_run=True)
    assert not env.uploads
    if csv_state == "mismatched":
        with pytest.raises(RuntimeError, match="Unexpected draft"):
            env.run(file_type="all", manifest=manifest)
        assert read_geo(model) == prior
        return
    env.run(file_type="all", manifest=manifest)
    assert sum(name.endswith(".csv.gz") for name in env.public) == (
        2 if csv_state == "kept" else 0
    )
    current = read_geo(model)
    assert len(env.uploads) == 3
    first, second = current["symprec=1e-2"], current["symprec=1e-5"]
    assert current["analysis_input_md5"] == current["pred_file"]["md5"]
    assert first == second
    assert first["n_structures"] == 1
    assert first["analysis_file"]["name"] == sym["output"]["name"]
    assert first["analysis_file"]["md5"] == sym["output"]["md5"]
    index = current["index_file"]
    path = artifact_cache / index["name"]
    data = path.read_bytes()
    path.unlink()

    fetch = MagicMock(side_effect=lambda dest, **_kwargs: Path(dest).write_bytes(data))
    monkeypatch.setattr(upload, "resolve_verified_file", fetch)
    env.run(file_type="all", manifest=manifest)
    fetch.assert_called_once_with(
        upload.artifact_path(index["name"]),
        url=index["url"],
        md5=index["md5"],
        label=model.name,
    )
    assert len(env.uploads) == 3
    assert read_geo(model) == current


@pytest.mark.parametrize("change", ["new_source", "missing_public", "foreign_file"])
def test_geo_reject_unreviewed_draft(geo_archive: SimpleNamespace, change: str) -> None:
    """Retries may publish only their own generation and must keep unrelated files."""
    env = geo_archive
    model = env.models[0]
    env.models = [model]
    if change == "new_source":

        def replace_at_source() -> None:
            env.after_upload = None
            row = model.record | {"revision": 2}
            model.source.write_bytes(gzip.compress(json.dumps(row).encode() + b"\n"))

        env.after_upload = replace_at_source
        with pytest.raises(RuntimeError, match="changed"):
            env.run()
        md5, size = figshare.get_file_hash_and_size(str(model.source))
        update_yaml_file(
            model.yaml_path, "metrics.geo_opt.pred_file", {"md5": md5, "size": size}
        )
    else:
        files = env.public if change == "missing_public" else env.draft
        files["foreign"] = [dict(id=11, computed_md5="f" * 32, size=22)]
    initial = dict(env.public)
    prior = read_geo(model)
    with pytest.raises(RuntimeError, match="Unexpected draft"):
        env.run()
    assert env.public == initial
    assert read_geo(model) == prior


@pytest.mark.parametrize(
    "change",
    [
        "overwrite",
        "prediction",
        "binding",
        "missing_hash",
        "none",
        "pred_first",
        "indexed",
    ],
)
def test_scored_symmetry_binding(
    geo_archive: SimpleNamespace,
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
    change: str,
) -> None:
    """Archive only the predictions and paired analysis that produced the scores."""
    from pymatgen.core import Structure

    from scripts.evals import geo_opt as scoring

    env = geo_archive
    model = env.models[0]
    env.models = [model]
    if change == "indexed":
        # run_discovery registers the stream and companion by name only.
        name = model.ref["name"]
        write_geo_opt_file(str(model.source), [model.record])
        update_yaml_file(
            model.yaml_path,
            "metrics.geo_opt",
            dict(
                pred_file={"name": name},
                index_file={"name": geo_index_path(name)},
                format_version=2,
            ),
            preserve_existing=False,
        )
    model.metrics = {"geo_opt": read_geo(model)}
    model.label = model.name
    model.geo_opt_path = str(model.source)
    structures = {
        model.record["material_id"]: Structure.from_dict(model.record["structure"])
    }
    references = {
        prec: scoring.symmetry.analyze_symmetry(structures, symprec=prec, pbar=False)
        for prec in scoring.SYMPRECS
    }
    monkeypatch.setattr(scoring, "load_dft_structs", lambda _ids: structures)
    scores = scoring.analyze_model(model, "0.22.0", references)
    stored = read_geo(model)
    paired = stored["symprec=1e-2"]["analysis_file"]
    path = artifact_cache / paired["name"]
    assert (paired["md5"], paired["size"]) == figshare.get_file_hash_and_size(str(path))
    assert (
        stored["analysis_input_md5"]
        == figshare.get_file_hash_and_size(str(model.source))[0]
    )

    if change == "overwrite":
        path.write_bytes(path.read_bytes() + b"different analysis")
        with pytest.raises(ValueError, match="local md5"):
            env.run(file_type="all")
    elif change == "missing_hash":
        for key in upload.ANALYSES:
            update_yaml_file(
                model.yaml_path,
                f"metrics.geo_opt.{key}",
                {"analysis_file": {"name": paired["name"]}},
            )
        with pytest.raises(ValueError, match="Missing scored symmetry"):
            env.run(file_type="all")
    elif change in {"none", "pred_first", "indexed"}:
        if change == "pred_first":
            env.run(file_type="pred")
        env.run(file_type="all")
        current = read_geo(model)
        assert current["analysis_input_md5"] == current["pred_file"]["md5"]
        assert (current["analysis_input_md5"] == stored["analysis_input_md5"]) == (
            change == "indexed"
        )
        for key in ("pred_file", "index_file"):
            ref = current[key]
            assert (ref["md5"], ref["size"]) == figshare.get_file_hash_and_size(
                str(artifact_cache / ref["name"])
            )
        model.metrics = {"geo_opt": current}
        model.geo_opt_path = str(artifact_cache / current["pred_file"]["name"])
        monkeypatch.delattr(scoring, "load_model_structs")
        assert scoring.analyze_model(model, "0.22.0", references) == scores
        assert len(env.public) == 3
        return
    else:
        key, value = (
            ("pred_file", {"md5": "1" * 32})
            if change == "prediction"
            else ("analysis_input_md5", "1" * 32)
        )
        env.after_upload = lambda: update_yaml_file(
            model.yaml_path, "metrics.geo_opt", {key: value}
        )
        with pytest.raises(RuntimeError, match="changed during the upload"):
            env.run(file_type="analysis")
    assert not env.public
