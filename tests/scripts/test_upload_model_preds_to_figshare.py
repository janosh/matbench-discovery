"""Tests for archiving model prediction files to Figshare without network access."""

import hashlib
import json
import os
import re
from collections.abc import Callable
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Literal
from unittest.mock import MagicMock, PropertyMock

import numpy as np
import pyarrow.parquet as pq
import pytest

import scripts.upload_model_preds_to_figshare as upload
from matbench_discovery import relaxed_structures
from matbench_discovery.enums import Model
from matbench_discovery.model_yaml import round_trip_yaml, update_yaml_file
from matbench_discovery.relaxed_structures import (
    GEO_OPT_SCHEMA,
    geo_index_path,
    write_geo_opt_file,
)
from tests.test_relaxed_structures import verbose_record
from tests.utils import patch_model_metadata

MODEL = Model["mace_mp_0"]
PRED_REL = "models/arch/model/2026-07-01-geo-opt.jsonl.gz"
ANALYSIS_REL = "models/arch/model/2026-07-01-geo-opt-moyo=0.22.0.parquet"
FORCE_REL = "models/arch/model/2026-11-09-phonons-kappa-103-forces.h5"
# reproducibility.runs[0].file: an older run's file, so similarly named to FORCE_REL
REPRO_REL = "models/arch/model/2026-11-08-phonons-kappa-103-forces.h5"
SIMILAR_REL = "models/arch/model/2026-06-01-geo-opt.jsonl.gz"  # no ref names it
TASKS = {"geo_opt": {}, "discovery": {}, "md": {}}
ARTIFACT = b"artifact"  # every local or fetched file's (declared) content
ARTIFACT_MD5 = hashlib.md5(ARTIFACT, usedforsecurity=False).hexdigest()
SUBMITTER_URL = "https://example.com/geo-opt.jsonl.gz"
EXISTING_IDS = {PRED_REL: 5, ANALYSIS_REL: 6, REPRO_REL: 7, FORCE_REL: 8}
FileType = Literal["all", "analysis", "force", "phonon", "pred", "rollout"]
figshare = upload.figshare


def listing(
    ids: dict[str, int], md5: str | None = ARTIFACT_MD5
) -> dict[str, list[dict[str, Any]]]:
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
        task: str = "discovery",
        **flags: bool,
    ) -> None:
        """Write the local files and YAML, then archive."""
        for rel_path, content in local.items():
            (artifact_cache / rel_path).parent.mkdir(parents=True, exist_ok=True)
            (artifact_cache / rel_path).write_bytes(content)
        os.makedirs(os.path.dirname(yaml_path), exist_ok=True)
        with open(yaml_path, mode="w", encoding="utf-8") as file:
            round_trip_yaml.dump({"metrics": {task: metrics}}, file)
        upload.update_one_modeling_task_article(
            task, [MODEL], modeling_tasks=TASKS, file_type=file_type, **flags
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


def test_main_parses_exclusions(monkeypatch: pytest.MonkeyPatch) -> None:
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
        ("all", None, dict(draft=True)),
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
    held = dry_run or flags.get("draft", False)
    assert archive.published == ([2] if to_publish and not held else [])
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
    capsys: pytest.CaptureFixture[str],
    *,
    declared_md5: bool,
    local: bytes | None,
    archived: str | None,
    dry_run: bool,
    expected: dict[str, Any],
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


@pytest.mark.parametrize("archived_md5", [ARTIFACT_MD5, "old"])
@pytest.mark.parametrize("missing", ["", "url", "md5"])
def test_archived_rollouts_stay_in_their_article(
    missing: str,
    archived_md5: str,
    archive: SimpleNamespace,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Only trajectories that differ from the archived ones go to the MD article."""
    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "md", 2)
    name = f"{os.path.dirname(PRED_REL)}/2026-12-12-md-rollouts.tar"
    archived = listing({name: 7}, md5=archived_md5)
    archive.listings = {(figshare.MD_ROLLOUTS_ARTICLE_ID, True): archived}
    url = f"{figshare.DOWNLOAD_URL_PREFIX}/7"
    ref = {"name": name, "url": url, "size": 8, "md5": ARTIFACT_MD5}
    ref.pop(missing, None)
    archive.run({"rollout_file": ref}, {name: ARTIFACT}, task="md")
    is_new = archived_md5 != ARTIFACT_MD5
    assert archive.uploads == ([(2, name)] if is_new else [])
    assert archive.deletes == []
    with open(archive.yaml_path, encoding="utf-8") as file:
        written = round_trip_yaml.load(file)["metrics"]["md"]["rollout_file"]
    assert (written["url"] == url, written["md5"]) == (not is_new, ARTIFACT_MD5)
    assert list(written) == ["name", "url", "size", "md5"]  # the evals' order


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
    *,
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


def write_geo(path: Path, name: str, *, indexed: bool = True) -> None:
    """Register geometry by name only plus its index, as run_discovery does."""
    section: dict[str, object] = dict(pred_file={"name": name})
    if indexed:
        index_file = {"name": geo_index_path(name)}
        section.update(format_version=GEO_OPT_SCHEMA, index_file=index_file)
    data = dict(model_name=path.stem, lifecycle="active", metrics={"geo_opt": section})
    path.write_text(json.dumps(data), encoding="utf-8")


def read_geo(model: Model = MODEL) -> dict[str, Any]:
    """Read the actual on-disk task section without a metadata cache."""
    return round_trip_yaml.load(Path(model.yaml_path))["metrics"]["geo_opt"]


@pytest.fixture
def geo(artifact_cache: Path, monkeypatch: pytest.MonkeyPatch) -> SimpleNamespace:
    """Archive indexed submissions against an in-memory Figshare draft."""
    env = SimpleNamespace(models=[], uploads=[], draft={}, public={}, after_upload=None)
    env.record = record = verbose_record()
    record["material_id"] = "wbm-1-9"
    record["energy"] = record["computed_structure_entry"]["energy"] = -0.25000000005
    env.records = [record, record | {"material_id": "wbm-1-10"}]

    def add_model(model: Model) -> None:
        name = f"{model.artifact_dir}/2026-10-10-geo-opt.jsonl.gz"
        source = artifact_cache / name
        source.parent.mkdir(parents=True)
        # Given in neither numeric nor string order, the stream sorts them numerically.
        write_geo_opt_file(str(source), env.records[::-1])
        path = artifact_cache / f"{model.artifact_dir}.yml"
        write_geo(path, name)
        patch_model_metadata(monkeypatch, model, yaml_path=str(path))
        env.models.append(model)

    def upload_file(
        _article_id: int, path: str, name: str, *, md5: str, size: int
    ) -> int:
        assert (md5, size) == figshare.get_file_hash_and_size(path)
        env.uploads.append(name)
        file_id = 100 + len(env.uploads)
        env.draft[name] = [
            *env.draft.get(name, []),
            dict(id=file_id, computed_md5=md5, size=size, status="available"),
        ]
        if env.after_upload:
            env.after_upload()
        return file_id

    def delete_file(_article_id: int, file_id: int) -> None:
        for name, copies in list(env.draft.items()):
            env.draft[name] = [copy for copy in copies if copy["id"] != file_id]

    def publish(_article_id: int) -> None:
        env.public = dict(env.draft)

    monkeypatch.setitem(figshare.MODEL_PRED_ARTICLE_IDS, "geo_opt", 2)
    monkeypatch.delattr(figshare, "make_request")
    monkeypatch.delattr("matbench_discovery.remote.download.download_file")
    monkeypatch.setattr(figshare, "get_article", lambda _id: {"version": 1})
    monkeypatch.setattr(
        figshare,
        "article_files_by_name",
        lambda _id, published=False: dict(env.public if published else env.draft),
    )
    monkeypatch.setattr(figshare, "upload_file", upload_file)
    monkeypatch.setattr(figshare, "delete_file", delete_file)
    monkeypatch.setattr(figshare, "publish_article", publish)

    add_model(MODEL)
    env.add_model = add_model
    env.ref = read_geo()["pred_file"]
    env.source = artifact_cache / env.ref["name"]
    env.original = env.source.read_bytes()
    env.run = partial(
        upload.update_one_modeling_task_article,
        "geo_opt",
        env.models,
        modeling_tasks=TASKS,
        file_type="pred",
        interactive=False,
    )
    return env


def verify_geo_files(geo: SimpleNamespace, model: Model = MODEL) -> None:
    """The prediction and index both match the local and archived bytes."""
    section = read_geo(model)
    for key in ("pred_file", "index_file"):
        ref = section[key]
        path = upload.artifact_path(ref["name"])
        assert figshare.get_file_hash_and_size(path) == (ref["md5"], ref["size"])
        assert geo.public[ref["name"]][0]["computed_md5"] == ref["md5"]


def test_geo_draft_corrections(geo: SimpleNamespace) -> None:
    """Drafting a file twice keeps the published copy until the last one replaces it."""
    geo.run()
    name = geo.ref["name"]
    [first] = geo.public[name]
    for revision in (2, 3):
        write_geo_opt_file(str(geo.source), [geo.record | {"revision": revision}])
        write_geo(Path(MODEL.yaml_path), name)
        geo.run(draft=True)
        assert geo.public[name] == [first]
        assert first in geo.draft[name]
        assert len(geo.draft[name]) == 2
    geo.run()
    verify_geo_files(geo)
    assert len(geo.public[name]) == 1


def test_geo_failure_retry(
    geo: SimpleNamespace, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A failed second YAML write leaves the first consistent and retry reuses both."""
    second = Model["alignn"]
    geo.add_model(second)
    initial, prior = read_geo(), read_geo(second)
    geo.run(dry_run=True)
    assert not geo.uploads
    assert (read_geo(), read_geo(second)) == (initial, prior)

    def fail_second(
        yaml_path: str, field: str, update: Callable[[dict[str, Any]], dict[str, Any]]
    ) -> None:
        if yaml_path == second.yaml_path:
            raise OSError("second YAML failed")
        update_yaml_file(yaml_path, field, update)

    with monkeypatch.context() as patch:
        patch.setattr(upload, "update_yaml_file", fail_second)
        with pytest.raises(OSError, match="second YAML"):
            geo.run()
    assert len(geo.uploads) == 4
    assert read_geo(second) == prior
    verify_geo_files(geo)  # the first YAML already names its published copies
    geo.public = {}
    geo.run(draft=True)  # reuses the uploads and writes their URLs, but publishes none
    assert (len(geo.uploads), geo.public) == (4, {})
    assert "url" in read_geo(second)["pred_file"]
    geo.run()
    assert len(geo.uploads) == 4
    for model in (MODEL, second):
        verify_geo_files(geo, model)
    assert geo.source.read_bytes() == geo.original
    Path(geo_index_path(str(geo.source))).write_bytes(b"stale")
    with pytest.raises(ValueError, match="local md5"):
        geo.run()


def test_draft_geometry_still_verified(
    geo: SimpleNamespace, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Upload re-verifies every row even when matching draft copies exist."""
    geo.record["converged"] = "yes"
    with monkeypatch.context() as patch:  # emulate a writer that skips validation
        patch.setattr(relaxed_structures, "compact_record", dict)
        write_geo_opt_file(str(geo.source), [geo.record])
    for file_id, name in enumerate((geo.ref["name"], geo_index_path(geo.ref["name"]))):
        md5, size = figshare.get_file_hash_and_size(upload.artifact_path(name))
        copy = dict(id=file_id, computed_md5=md5, size=size, status="available")
        geo.draft[name] = [copy]
    prior = read_geo()
    with pytest.raises(ValueError, match="wbm-1-9: invalid converged"):
        geo.run()
    assert not geo.public
    assert not geo.uploads
    assert read_geo() == prior


@pytest.mark.parametrize(
    ("failure", "message"),
    [
        ("publish", "remote failure"),
        ("concurrent", "Geometry file changed"),
        ("reregister", "Geometry file refs changed"),
        ("missing_publication", "Published file set not verified"),
    ],
)
def test_failed_geometry_archive(
    geo: SimpleNamespace, monkeypatch: pytest.MonkeyPatch, failure: str, message: str
) -> None:
    """Publication failures and concurrent edits preserve the active references."""
    ref, original = geo.ref, geo.original
    if failure == "concurrent":
        original = b"new local content"
        geo.after_upload = lambda: geo.source.write_bytes(original)
    elif failure == "reregister":
        ref = geo.ref | {"name": "different"}
        geo.after_upload = lambda: update_yaml_file(
            MODEL.yaml_path, "metrics.geo_opt.pred_file", {"name": "different"}
        )
    else:
        error = RuntimeError("remote failure") if failure == "publish" else None
        monkeypatch.setattr(figshare, "publish_article", MagicMock(side_effect=error))
    with pytest.raises(RuntimeError, match=message):
        geo.run()
    assert read_geo()["pred_file"] == ref
    assert geo.source.read_bytes() == original


@pytest.mark.parametrize("case", ["unindexed", "published", "dry_run", "version_only"])
def test_geometry_needs_index(geo: SimpleNamespace, case: str) -> None:
    """Unindexed geometry, even archived, is never uploaded before ingestion."""
    name = geo.ref["name"]
    write_geo(Path(MODEL.yaml_path), name, indexed=False)
    if case == "version_only":  # a version without its index file
        update_yaml_file(
            MODEL.yaml_path, "metrics.geo_opt", {"format_version": GEO_OPT_SCHEMA}
        )
    elif case == "published":
        md5, size = figshare.get_file_hash_and_size(str(geo.source))
        geo.draft[name] = [dict(id=10, computed_md5=md5, size=size, status="available")]
        geo.public.update(geo.draft)
    prior, public = read_geo(), dict(geo.public)
    error = (
        "Missing or unsupported geo-opt index"
        if case == "version_only"
        else re.escape(f"Convert {MODEL.label} geometry with scripts/ingest_model.py")
    )
    with pytest.raises(ValueError, match=error):
        geo.run(
            file_type="analysis" if case == "dry_run" else "all",
            dry_run=case == "dry_run",
        )
    assert not geo.uploads
    assert (read_geo(), geo.public) == (prior, public)


@pytest.mark.parametrize(
    ("change", "error"),
    [
        # a retry never replaces the draft copies a failed run left unpublished
        ("new_source", "Refusing to delete unreviewed draft files"),
        ("missing_public", "Unexpected draft changes"),
        ("foreign_file", "Unexpected draft changes"),
    ],
)
def test_geo_reject_unreviewed_draft(
    geo: SimpleNamespace, change: str, error: str
) -> None:
    """Retries may publish only their own generation and must keep unrelated files."""
    if change == "new_source":

        def swap() -> None:
            """Install a new valid generation once both files are uploaded."""
            if len(geo.uploads) == 2:
                write_geo_opt_file(str(geo.source), [geo.record | {"revision": 2}])

        geo.after_upload = swap
        with pytest.raises(RuntimeError, match="Geometry file changed"):
            geo.run()
        assert geo.uploads == [geo.ref["name"], geo_index_path(geo.ref["name"])]
        geo.after_upload = None
    else:
        files = geo.public if change == "missing_public" else geo.draft
        files["foreign"] = [dict(id=11, computed_md5="f" * 32, size=22)]
    initial, prior = dict(geo.public), read_geo()
    with pytest.raises(RuntimeError, match=error):
        geo.run()
    assert geo.public == initial
    assert read_geo() == prior


@pytest.mark.parametrize(
    ("change", "file_type", "error"),
    [
        ("none", "all", None),
        ("pred_first", "all", None),
        ("overwrite", "all", "local md5"),
        ("missing_hash", "all", "Missing scored symmetry"),
        ("wrong_ids", "all", "Symmetry rows differ"),
        ("unsorted", "analysis", "Symmetry rows differ"),
        ("no_page_index", "all", "offset index"),
        ("stale_binding", "all", "Recompute symmetry"),
        ("split_refs", "all", "one shared symmetry"),
        # another process edits the YAML during the upload
        ("prediction", "analysis", "changed during the upload"),
        ("binding", "analysis", "changed during the upload"),
    ],
)
def test_scored_symmetry_binding(
    geo: SimpleNamespace,
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    change: str,
    file_type: FileType,
    error: str | None,
) -> None:
    """Archive only the predictions and paired analysis that produced the scores."""
    from pymatgen.core import Structure

    from scripts.evals import geo_opt as scoring

    structures = {
        row["material_id"]: Structure.from_dict(row["structure"]) for row in geo.records
    }
    references = {
        prec: scoring.symmetry.analyze_symmetry(structures, symprec=prec, pbar=False)
        for prec in scoring.SYMPRECS
    }
    for frame in references.values():
        frame["init_spg_num"] = frame.spg_num
    monkeypatch.setattr(scoring, "load_dft_structs", lambda _ids: structures)
    scores = scoring.analyze_model(MODEL, references, workers=2)
    stored = read_geo()
    paired = stored["symprec=1e-2"]["analysis_file"]
    path = artifact_cache / paired["name"]
    assert (paired["md5"], paired["size"]) == figshare.get_file_hash_and_size(str(path))
    digest, _ = figshare.get_file_hash_and_size(str(geo.source))
    assert stored["analysis_input_md5"] == digest

    if error is None:
        geo_names = [geo.ref["name"], geo_index_path(geo.ref["name"])]
        if change == "pred_first":  # archiving the geometry keeps its scored analysis
            geo.run()
            assert geo.uploads == geo_names
            archived = read_geo()
            assert "url" in archived["pred_file"]
            assert archived == stored | {
                key: archived[key] for key in ("pred_file", "index_file")
            }
        geo.run(file_type="all")
        assert geo.uploads == [*geo_names, paired["name"]]
        current = read_geo()
        assert current["analysis_input_md5"] == current["pred_file"]["md5"] == digest
        verify_geo_files(geo)
        ids = pq.read_table(path, columns=["material_id"])["material_id"].to_pylist()
        assert ids == ["wbm-1-9", "wbm-1-10"]  # the archived geometry row order
        monkeypatch.delattr(scoring, "load_model_structs")
        np.testing.assert_equal(scoring.analyze_model(MODEL, references), scores)
        assert len(geo.public) == 3
        return

    def bind(keys: tuple[str, ...], **analysis_file: object) -> None:
        """Point the symmetry refs of keys at analysis_file."""
        for key in keys:
            field = f"metrics.geo_opt.{key}"
            update_yaml_file(MODEL.yaml_path, field, {"analysis_file": analysis_file})

    # foreign rows, or the geometry's own out of its index order
    bad_ids = {
        "wrong_ids": ["wbm-9-998", "wbm-9-999"],
        "unsorted": ["wbm-1-10", "wbm-1-9"],
    }
    if change in bad_ids or change == "no_page_index":
        table = pq.read_table(path)
        if change in bad_ids:
            table = table.set_column(0, "material_id", [bad_ids[change]])
        pq.write_table(table, path, write_page_index=change != "no_page_index")
        md5, size = figshare.get_file_hash_and_size(str(path))
        bind(upload.ANALYSES, **paired | dict(md5=md5, size=size))
    elif change == "missing_hash":
        bind(upload.ANALYSES, name=paired["name"])
    elif change == "split_refs":
        bind(upload.ANALYSES[:1], **paired | {"md5": "2" * 32})
    elif change == "overwrite":
        path.write_bytes(path.read_bytes() + b"different analysis")
    else:  # stale_binding before, prediction and binding during the upload
        edit = (
            {"pred_file": {"md5": "1" * 32}}
            if change == "prediction"
            else {"analysis_input_md5": "1" * 32}
        )
        edit_yaml = partial(update_yaml_file, MODEL.yaml_path, "metrics.geo_opt", edit)
        if change == "stale_binding":
            edit_yaml()
        else:
            geo.after_upload = edit_yaml
    edited = change in {"prediction", "binding"}  # only these get to upload
    with pytest.raises(RuntimeError if edited else ValueError, match=error):
        geo.run(file_type=file_type)
    assert bool(geo.uploads) is edited
    assert not geo.public
