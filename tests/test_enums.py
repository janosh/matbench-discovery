"""Test enums module."""

import concurrent.futures
import os
import re
import subprocess
from contextlib import nullcontext
from functools import reduce
from operator import getitem
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest
import requests

from matbench_discovery import ROOT, file_digest
from matbench_discovery import enums as enums_mod
from matbench_discovery.enums import DataFiles, Model
from matbench_discovery.model_yaml import iter_file_refs
from matbench_discovery.remote import download, figshare
from matbench_discovery.runs import LOCAL_PATH
from tests.utils import make_mock_response, patch_model_metadata


@pytest.mark.parametrize("enum_cls", [Model, DataFiles])
def test_files_members_are_distinct(enum_cls: type[Model | DataFiles]) -> None:
    """Members compare and hash by value instead of collapsing; str/repr name them."""
    members = list(enum_cls)
    # a set of members must keep every distinct member, not collapse to one
    assert len({*members}) == len(members)

    first, second = members[0], members[1]
    assert first != second
    # each member equals (and hashes like) its own value string
    assert first == first.value
    assert hash(first) == hash(first.value)
    assert str(first) == first.name == first.value
    assert repr(first) == f"{enum_cls.__name__}.{first.name}"


def test_models_share_no_prediction_files() -> None:
    """A file registered for two models gives one of them the other's scores."""
    owners: dict[str, set[str]] = {}
    for model in Model:
        for key_path, _ in iter_file_refs(model.metrics):
            ref = reduce(getitem, key_path, model.metrics)
            for file_id in filter(None, (ref.get("md5"), ref.get("url"))):
                owners.setdefault(file_id, set()).add(model.key)
    assert len(owners) > 1000, "sanity: too few registered files"
    assert not {file_id: keys for file_id, keys in owners.items() if len(keys) > 1}


def test_diatomics_reference_md5_matches_bundled_copy() -> None:
    """The registered diatomics reference md5 matches the site's bundled copy."""
    diatomics = DataFiles.diatomics_dft_reference
    assert diatomics.yaml[diatomics.name]["md5"] == file_digest(
        f"{ROOT}/site/src/lib/diatomics-dft.json.gz", "md5"
    )


def test_data_files_members_match_yaml_registry() -> None:
    """Every public data-files YAML entry has exactly one enum member."""
    yaml_data = DataFiles.mp_energies.yaml
    public_keys = {key for key in yaml_data if not key.startswith("_")}
    assert set(DataFiles.__members__) == public_keys


def test_data_files_path_raises_when_md5_download_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """DataFiles.path surfaces failed checksum verification to callers."""
    data_file = DataFiles.mp_energies
    expected_md5 = "0" * 32
    monkeypatch.setattr(enums_mod, "DEFAULT_CACHE_DIR", str(tmp_path))
    monkeypatch.setitem(
        data_file.__dict__,
        "yaml",
        {
            data_file.name: {
                "description": "test data file",
                "md5": expected_md5,
                "path": data_file.rel_path,
                "url": "https://example.com/file.csv.gz",
            }
        },
    )

    with (
        patch("requests.get", return_value=make_mock_response(b"bad data")),
        pytest.raises(ValueError, match=f"MD5 mismatch.*expected {expected_md5}"),
    ):
        _ = data_file.path

    assert not os.path.isfile(f"{tmp_path}/{data_file.rel_path}")


@pytest.mark.parametrize("subdirectory", ["", "nested/", "../", "../mace-mp-0-extra/"])
def test_model_md_path_returns_path_for_dict_md(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch, subdirectory: str
) -> None:
    """Resolve nested local predictions but reject paths outside the model directory."""
    model = Model["mace_mp_0"]
    rel_path = f"models/mace/mace-mp-0/{subdirectory}2026-09-06-md-metrics.csv.gz"
    patch_model_metadata(
        monkeypatch,
        model,
        {
            "model_name": "MACE",
            "model_key": "mace-mp-0",
            "metrics": {"md": {"pred_file": {"name": rel_path}}},
        },
    )
    download_calls: list[tuple[object, ...]] = []
    monkeypatch.setattr(
        download,
        "download_file",
        lambda *args, **_kwargs: download_calls.append(args),
    )
    expected_path = f"{artifact_cache}/{rel_path}"
    Path(expected_path).parent.mkdir(parents=True, exist_ok=True)
    Path(expected_path).write_bytes(b"md")
    if subdirectory.startswith("../"):
        with pytest.raises(ValueError, match="must live under"):
            _ = model.md_path
    else:
        assert model.md_path == expected_path
    assert download_calls == []


@pytest.mark.parametrize("harmonic_rerun", [True, False])
def test_kappa_103_sidecar_path_layouts(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch, *, harmonic_rerun: bool
) -> None:
    """Phonon and force sidecars resolve from kappa_103.harmonic or kappa_103."""
    model = Model["mace_mp_0"]
    sub_dir = "harmonic/" if harmonic_rerun else ""
    stem = f"models/mace/mace-mp-0/{sub_dir}2026-09-05-phonons-kappa-103"
    names = {"phonon": f"{stem}-phonons.json.gz", "force": f"{stem}-forces.h5"}
    refs = {f"{kind}_file": {"name": name} for kind, name in names.items()}
    kappa_103 = {"harmonic": refs} if harmonic_rerun else refs
    metrics = {"phonons": {"kappa_103": kappa_103}}
    metadata = {"model_name": "MACE", "model_key": "mace-mp-0", "metrics": metrics}
    patch_model_metadata(monkeypatch, model, metadata)
    for kind, name in names.items():
        Path(f"{artifact_cache}/{name}").parent.mkdir(parents=True, exist_ok=True)
        Path(f"{artifact_cache}/{name}").write_bytes(b"sidecar")
        path = getattr(model, f"kappa_103_{kind}_path")
        assert path == f"{artifact_cache}/{name}"


@pytest.fixture(scope="session")
def figshare_data_files(url_session: requests.Session) -> dict[str, dict[str, Any]]:
    """Map Figshare file id -> file details of the data-files article's versions."""
    # registry files missing from the current version (e.g. mp_trj_original, only in
    # version 8) are looked up in older versions
    item_url = f"https://api.figshare.com/v3/items/{figshare.DATA_FILES_ARTICLE_ID}"

    def get(url: str) -> Any:  # noqa: ANN401
        response = url_session.get(url, timeout=TIMEOUT)
        response.raise_for_status()
        return response.json()

    latest = get(f"{item_url}/files?page_size=1000")
    files = {str(file["id"]): file for file in latest}
    missing = {df.url.rsplit("/", maxsplit=1)[-1] for df in DataFiles} - files.keys()
    for version in sorted(
        (v["version"] for v in get(f"{item_url}/versions")), reverse=True
    ):
        if not missing:
            break
        for file in get(f"{item_url}/versions/{version}")["files"]:
            if (file_id := str(file["id"])) in missing:
                files[file_id] = file
                missing.discard(file_id)
    return files


@pytest.mark.parametrize("data_file", DataFiles)
@pytest.mark.network
def test_data_files_match_figshare(
    data_file: DataFiles, figshare_data_files: dict[str, dict[str, Any]]
) -> None:
    """Each data-files.yml entry matches its Figshare file's md5 and extension."""
    # extension check: a .json.gz path once pointed to a .zip
    prefix, file_id = data_file.url.rsplit("/", maxsplit=1)
    assert prefix == figshare.DOWNLOAD_URL_PREFIX
    remote = figshare_data_files.get(file_id)
    assert remote, f"{data_file.name} file {file_id} is in no data-files version"
    entry = data_file.yaml[data_file.name]
    assert entry.get("md5") == remote["computed_md5"], (
        f"data-files.yml md5 for {data_file.name} ({entry.get('md5')}) != Figshare "
        f"computed_md5 ({remote['computed_md5']}) of file {file_id}. Update the entry "
        "(or re-run scripts/upload_data_files_to_figshare.py)."
    )
    local_ext, remote_ext = (
        os.path.splitext(name)[1] for name in (entry["path"], remote["name"])
    )
    assert local_ext == remote_ext, (
        f"{data_file.name} path {entry['path']} ends in {local_ext} but Figshare file "
        f"{remote['name']} in {remote_ext}"
    )


@pytest.mark.parametrize(
    ("metrics", "expected"),
    [(None, {}), ({"md": {}}, {"md": {}})],
)
def test_model_metadata_accessors(
    monkeypatch: pytest.MonkeyPatch,
    metrics: dict[str, Any] | None,
    expected: dict[str, Any],
) -> None:
    """label/key/metrics read YAML metadata; bare `metrics:` reads as no metrics."""
    model = Model["alignn"]
    metadata = {"model_name": "Fake Net", "model_key": "fake-net", "metrics": metrics}
    patch_model_metadata(monkeypatch, model, metadata)
    assert (model.label, model.key, model.metrics) == ("Fake Net", "fake-net", expected)
    assert model.md_path is None  # no md pred_file means no MD predictions


def test_model_members_reject_global_key_collisions(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Canonical keys are unique across active and aborted YAMLs."""
    for lifecycle in ("active", "aborted"):
        path = tmp_path / "models" / lifecycle / "model.yml"
        path.parent.mkdir(parents=True)
        path.write_text(f"model_key: model-a\nlifecycle: {lifecycle}\n")
    monkeypatch.setattr(enums_mod, "MODELS_DIR", str(tmp_path / "models"))
    with pytest.raises(ValueError, match="collides"):
        enums_mod._model_members()  # noqa: SLF001


@pytest.mark.parametrize(
    ("input_value", "expected_model"),
    [
        # Exact matches
        ("mace_mp_0", Model["mace_mp_0"]),
        ("eqv2_s_dens_mp", Model["eqv2_s_dens_mp"]),
        # Dash conversion
        ("mace-mp-0", Model["mace_mp_0"]),
        ("eqv2-s-dens-mp", Model["eqv2_s_dens_mp"]),
        ("chgnet-0.3.0", Model["chgnet_0_3_0"]),
        ("cgcnn-p", Model["cgcnn_p"]),
        # Case insensitive
        ("MACE-MP-0", Model["mace_mp_0"]),
        ("EQV2-S-DENS-MP", Model["eqv2_s_dens_mp"]),
        # Mixed separators
        ("mace-mp_0", Model["mace_mp_0"]),
        ("mace_mp-0", Model["mace_mp_0"]),
        (123, None),
        (None, None),
        ([], None),
        ({}, None),
        ("nonexistent", None),
        ("mace-mp-1", None),
        ("eqv2-s-dens", None),
        ("", None),
        ("   ", None),
    ],
)
def test_model_missing(input_value: object, expected_model: Model | None) -> None:
    """Model._missing_ normalizes valid references and rejects invalid ones."""
    assert Model._missing_(input_value) is expected_model  # noqa: PLC2801


def test_model_md_path_passes_huggingface_token(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """MD prediction downloads from gated HuggingFace repos use bearer auth."""
    url = "https://huggingface.co/org/repo/resolve/main/md.csv.gz"
    rel_path = "models/alignn/alignn/nested/2026-09-06-md-metrics.csv.gz"
    abs_path = f"{artifact_cache}/{rel_path}"
    monkeypatch.setenv("HF_TOKEN", "hf_secret")
    patch_model_metadata(
        monkeypatch,
        Model["alignn"],
        {
            "model_name": "Gated MD",
            "model_key": "alignn",
            "metrics": {"md": {"pred_file": {"name": rel_path, "url": url}}},
        },
    )

    with patch("requests.get", return_value=make_mock_response(b"md")) as mock_get:
        assert Model["alignn"].md_path == abs_path

    assert os.path.isfile(abs_path)
    assert mock_get.call_args.args == (url,)
    assert mock_get.call_args.kwargs["headers"] == {"Authorization": "Bearer hf_secret"}


TIMEOUT = 30
FIGSHARE_DOWNLOADS = "https://ndownloader.figshare.com/files"
LINKED_FILES = ("*.md", "*.yml", "*.svelte", "site/src/*.ts", ":!changelog.md")


def first_byte(session: requests.Session, url: str) -> requests.Response:
    """Response to requesting a URL's first byte, of Figshare files from the download
    host: figshare.com answers 202 for any ID.
    """
    pattern = r"^https://figshare\.com/(ndownloader/)?files"
    with session.get(
        re.sub(pattern, FIGSHARE_DOWNLOADS, url),
        headers={"Range": "bytes=0-0"},
        stream=True,
        timeout=(5, TIMEOUT),  # an unreachable host is retried three times
    ) as response:
        return response


@pytest.mark.network
def test_models_ingested(url_session: requests.Session) -> None:
    """No model is pending, and all models' files are in project Figshare articles with
    matching size/md5, so a new model's PR fails until a maintainer ingests it.
    """
    pending = [model.key for model in Model if model.metadata["lifecycle"] == "pending"]
    assert not pending, (
        f"a maintainer ingests {pending} with `scripts/ingest_model.py <model> "
        "--archive`, which sets them active"
    )
    # checked from public file listings, no downloads
    hosted: dict[str, dict[str, Any]] = {}
    article_ids = (
        *figshare.MODEL_PRED_ARTICLE_IDS.values(),
        figshare.MD_ROLLOUTS_ARTICLE_ID,
    )
    for article_id in filter(None, article_ids):
        for page in range(1, 100):
            response = url_session.get(
                f"https://api.figshare.com/v3/items/{article_id}/files",
                params={"page_size": 1000, "page": page},
                timeout=TIMEOUT,
            )
            response.raise_for_status()
            files = response.json()
            hosted |= {str(file["id"]): file for file in files}
            if len(files) < 1000:
                break
    problems, outside, n_checked = [], [], 0
    for model in Model:
        for key_path, name in iter_file_refs(model.metrics):
            ref = reduce(getitem, key_path, model.metrics)
            url = ref.get("url") or ""
            file_id = url.removeprefix(f"{figshare.DOWNLOAD_URL_PREFIX}/")
            if (file := hosted.get(file_id)) is None:
                outside.append(f"{model.key}: {name} -> {url or None}")
                continue
            n_checked += 1
            declared = (name, ref.get("size"), ref.get("md5"))
            uploaded = (file["name"], file["size"], file["computed_md5"])
            if declared != uploaded:
                dotted = ".".join(map(str, key_path))
                problems.append(
                    f"{model.name}.{dotted}: declared (name, size, md5) {declared}, "
                    f"Figshare file {file_id} has {uploaded}"
                )
    assert n_checked > 0, "no FileRef URL found in the model-prediction articles"
    assert not outside, (
        f"{len(outside)} files not in the project Figshare articles; a maintainer "
        "archives them with `scripts/ingest_model.py <model> --archive-only`:\n"
        + "\n".join(outside)
    )
    assert not problems, f"{len(problems)}/{n_checked} FileRefs differ:\n" + "\n".join(
        problems
    )


@pytest.mark.network
def test_pending_files_are_public(url_session: requests.Session) -> None:
    """Pending submissions' files download without authentication, run infos without
    local paths. Those of active models are compared with the project articles' listings
    above instead: one request per file makes Figshare block the runner.
    """
    problems = []
    for model in Model:
        if model.metadata["lifecycle"] != "pending":
            continue
        for key_path, name in iter_file_refs(model.metrics):
            file_ref = reduce(getitem, key_path, model.metrics)
            if not (url := file_ref.get("url")):
                problems.append(f"{model.name}: no URL for {name}")
                continue
            response = first_byte(url_session, url)
            status, headers = response.status_code, response.headers
            if status == 429 or status >= 500:
                continue  # after retries, says nothing about whether the file exists
            size = headers.get("Content-Range", "").rpartition("/")[2]
            if status not in {200, 206}:
                problem = f"HTTP {status}"
            elif headers.get("Content-Type", "").startswith("text/html"):
                problem = "a web page"
            elif size.isdigit() and file_ref.get("size") not in {None, int(size)}:
                problem = f"{size} instead of {file_ref['size']} bytes"
            elif name.endswith("run-info.json"):
                download_url = download.direct_download_url(url)
                run_info = url_session.get(download_url, timeout=TIMEOUT)
                run_info.raise_for_status()
                if not (path := LOCAL_PATH.search(run_info.text)):
                    continue
                problem = f"local path {path[0]}"
            else:
                continue
            problems.append(f"{model.name}: {problem} for {name} at {url}")
    assert not problems, "\n".join(problems)


def web_links(text: str) -> set[str]:
    """Web links in markdown, metadata or code, without those built from placeholders.
    Dependency pins link to what they install: git+https://github.com/org/repo@ref to
    the tree, package==1.2 to the PyPI release.
    """
    pin = r"git\+(https://github\.com/[^@\s]+?)(?:\.git)?@([^#\s\"']+)[^\s\"']*"
    text = re.sub(pin, r"\1/tree/\2", text)
    package = r"(?<![\w.\-])([A-Za-z][\w.\-]*)(?:\[[\w,]+\])?"
    release = rf"{package}==(\d+(?:\.\w+)+)(?![\w.*]\S)"
    text = re.sub(release, r" https://pypi.org/pypi/\1/\2/json ", text)
    # parentheses belong to a link only in pairs
    link = r"https?://(?:[^\s<>\"'`()\[\]{}$|\\]|\([^\s()]*\))++(?![<{$])"
    return {
        link.rstrip(".,;:*")
        for link in re.findall(link, text)
        if "YOUR_" not in link and "..." not in link
    }


def added_links(diff: str) -> set[str]:
    """Web links that a diff adds, not those it moves."""
    added, removed = (
        web_links("\n".join(re.findall(rf"^\{sign}(.*)", diff, re.MULTILINE)))
        for sign in "+-"
    )
    return added - removed


@pytest.mark.network
def test_no_dead_links(url_session: requests.Session) -> None:
    """No link in the docs, metadata or site is dead. PRs check only the links they add:
    one that died elsewhere must not block them. Main pushes and the weekly guard check
    every link.
    """

    def git(*args: str) -> str:
        cmd = ["git", *args, "--", *LINKED_FILES]
        return subprocess.check_output(cmd, cwd=ROOT, encoding="utf-8")

    event = os.getenv("GITHUB_EVENT_NAME")
    if event == "release":
        pytest.skip("a dead link must not block a release")
    if event == "pull_request":  # GitHub checks out a merge commit into the base
        links = added_links(git("diff", "HEAD^1"))
        # test_links_into_repo_exist checks these: files the PR moves aren't on main yet
        own_files = "https://github.com/janosh/matbench-discovery/blob/main/"
        links = {link for link in links if not link.startswith(own_files)}
    else:
        links = web_links(git("grep", "-hE", "https?://|==[0-9]"))
    links.discard(f"{FIGSHARE_DOWNLOADS}/")  # a prefix in the site's code
    # compared with Figshare's listings or requested above
    links -= {
        reduce(getitem, key_path, model.metrics).get("url")
        for model in Model
        for key_path, _name in iter_file_refs(model.metrics)
    }

    def is_dead(url: str) -> bool:
        # Figshare's article pages answer 202 for any ID, its API doesn't
        article = r"^https?://(?:\w+\.)?figshare\.com/articles/(?:[^?]*/)?(\d+).*"
        url = re.sub(article, r"https://api.figshare.com/v3/items/\1", url)
        try:
            return first_byte(url_session, url).status_code in {404, 410}
        except requests.RequestException:
            return False  # an unreachable host says nothing about the link

    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as executor:
        gone = dict(zip(links, executor.map(is_dead, links), strict=True))
    dead = "\n".join(sorted(filter(gone.get, links)))
    assert not dead, f"dead links:\n{dead}"


@pytest.mark.parametrize(
    ("text", "links"),
    [
        ("See [b](http://b.org/y#z).", {"http://b.org/y#z"}),
        (
            "url: https://c.org/d_e, <https://f.org>",
            {"https://c.org/d_e", "https://f.org"},
        ),
        ("([x](https://a.org/1(96)0-0))", {"https://a.org/1(96)0-0"}),
        ("`https://a.org/${id}` https://a.org/<id> https://a.org/...", set()),
        (
            "x @ git+https://github.com/b/c.git@1f#subdirectory=d",
            {"https://github.com/b/c/tree/1f"},
        ),
        ("'x @ git+https://github.com/b/c@v1.0'", {"https://github.com/b/c/tree/v1.0"}),
        ("- b-c[d,e]==1.2.0+cu121", {"https://pypi.org/pypi/b-c/1.2.0/json"}),
        ("['b==1.2', 'c==3.0.*'] if d==0", {"https://pypi.org/pypi/b/1.2/json"}),
    ],
)
def test_web_links(text: str, links: set[str]) -> None:
    """Links are found in markdown, metadata, code and dependency pins."""
    assert web_links(text) == links


def test_added_links() -> None:
    """A PR is checked for the links it adds, not for those it moves or removes."""
    diff = """--- a/x.md
+++ b/x.md
@@ -1,3 +1,3 @@
-https://moved.org and https://removed.org
 https://kept.org
+see https://moved.org or https://added.org
"""
    assert added_links(diff) == {"https://added.org"}


FILE_URL = "https://figshare.com/files/123"


@pytest.mark.parametrize(
    ("lifecycle", "url", "status", "headers", "error"),
    [
        ("pending", FILE_URL, 206, {"Content-Range": "bytes 0-0/9"}, None),
        ("pending", "https://figshare.com/ndownloader/files/123", 206, {}, None),
        ("pending", FILE_URL, 503, {}, None),  # an outage says nothing about the file
        ("pending", FILE_URL, 403, {}, "HTTP 403"),
        ("pending", FILE_URL, 404, {}, "HTTP 404"),
        ("pending", FILE_URL, 206, {"Content-Range": "bytes 0-0/8"}, "8 instead of 9"),
        ("pending", FILE_URL, 200, {"Content-Type": "text/html"}, "a web page"),
        ("pending", None, 200, {}, "no URL"),
        ("active", FILE_URL, 404, {}, None),  # not requested
    ],
)
def test_pending_file_problems(
    monkeypatch: pytest.MonkeyPatch,
    *,
    lifecycle: str,
    url: str | None,
    status: int,
    headers: dict[str, str],
    error: str | None,
) -> None:
    """Only files that a pending submission does not host publicly fail."""
    model = Model["mace_mpa_0"]
    pred_file = {"name": "x", "url": url, "size": 9}
    metadata = {"lifecycle": lifecycle, "metrics": {"md": {"pred_file": pred_file}}}
    patch_model_metadata(monkeypatch, model, model.metadata | metadata)
    # the registry may hold real pending submissions
    monkeypatch.setitem(globals(), "Model", [model])
    urls = []

    def fake_get(url: str, **_: object) -> requests.Response:
        urls.append(url)
        response = make_mock_response(b"", status)
        response.headers.update(headers)
        return response

    session = requests.Session()
    monkeypatch.setattr(session, "get", fake_get)
    with pytest.raises(AssertionError, match=error) if error else nullcontext():
        test_pending_files_are_public(session)
    requested = lifecycle == "pending" and url
    assert urls == ([f"{FIGSHARE_DOWNLOADS}/123"] if requested else [])
