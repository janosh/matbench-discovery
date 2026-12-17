"""Test enums module."""

import os
from functools import reduce
from operator import getitem
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest
import requests

from matbench_discovery import ROOT, file_digest
from matbench_discovery import enums as enums_mod
from matbench_discovery.enums import (
    ArchitectureType,
    DataFiles,
    Key,
    LabelEnum,
    Model,
    Task,
    TestSubset,
)
from matbench_discovery.model_yaml import iter_file_refs
from matbench_discovery.remote import download, figshare
from tests.utils import make_mock_response, patch_model_metadata


@pytest.mark.parametrize("enum_cls", [ArchitectureType, Key, Task, TestSubset])
def test_label_enum_values_and_labels(enum_cls: type[LabelEnum]) -> None:
    """Every labeled-enum member has a non-empty, unique string value and label."""
    values = [member.value for member in enum_cls]
    labels = [member.label for member in enum_cls]
    for value, label in zip(values, labels, strict=True):
        assert isinstance(value, str), f"{value=}"
        assert isinstance(label, str), f"{label=}"
        assert value
        assert label, f"{value=}"
    assert len(values) == len(set(values)), "Values must be unique"
    assert len(labels) == len(set(labels)), "Labels must be unique"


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
    for data_file in DataFiles:
        assert data_file.rel_path == yaml_data[data_file.name]["path"]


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
def test_kappa_103_phonon_path_layouts(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch, *, harmonic_rerun: bool
) -> None:
    """The phonon sidecar resolves from kappa_103.harmonic or kappa_103."""
    model = Model["mace_mp_0"]
    sub_dir = "harmonic/" if harmonic_rerun else ""
    file_name = "2026-09-05-phonons-kappa-103-phonons.json.gz"
    rel_path = f"models/mace/mace-mp-0/{sub_dir}{file_name}"
    refs = {"phonon_file": {"name": rel_path}}
    kappa_103 = {"harmonic": refs} if harmonic_rerun else refs
    metrics = {"phonons": {"kappa_103": kappa_103}}
    metadata = {"model_name": "MACE", "model_key": "mace-mp-0", "metrics": metrics}
    patch_model_metadata(monkeypatch, model, metadata)
    Path(f"{artifact_cache}/{rel_path}").parent.mkdir(parents=True, exist_ok=True)
    Path(f"{artifact_cache}/{rel_path}").write_bytes(b"sidecar")
    assert model.kappa_103_phonon_path == f"{artifact_cache}/{rel_path}"


@pytest.mark.parametrize("data_file", DataFiles)
@pytest.mark.network
def test_data_files_enum_urls(
    data_file: DataFiles, url_session: requests.Session
) -> None:
    """Test that each URL in data-files.yml is a reachable Figshare download URL."""
    name, url = data_file.name, data_file.url
    assert "figshare.com/files/" in url, (
        f"URL for {name} is not a Figshare download URL: {url}"
    )
    check_url(url_session, url)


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
    file_id = data_file.url.rsplit("/", maxsplit=1)[-1]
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
    "input_value, expected_model",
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
URL_WORKERS = 16  # HTTP checks wait on the network, not the runner's CPU cores.
VALID_URL_STATUSES = {200, 202, 403, 429, 500, 502, 503, 504}


def check_url(session: requests.Session, url: str, *, public: bool = False) -> None:
    """Assert a URL resolves; public URLs (pending submissions) must not 403."""
    # Figshare redirects can reject HEAD even for public downloads. Verify that
    # ingestion can read a byte, streaming in case the server ignores Range.
    if public and (api_url := download.direct_download_url(url)) != url:
        with session.get(
            api_url, headers={"Range": "bytes=0-0"}, stream=True, timeout=TIMEOUT
        ) as response:
            status = response.status_code
            assert status in {200, 206}, f"unexpected {status=} for {url}"
            assert next(response.iter_content(1), b""), f"empty download for {url}"
        return

    # the adapter retries transients, so only 404s fail, plus 403s for public URLs,
    # since a pending submission's files must download without authentication
    # 200: OK, 202: figshare async, 403: restricted, 429/5xx: rate limited or server
    # outage after retries, which says nothing about whether the URL is valid
    status = session.head(url, allow_redirects=True, timeout=TIMEOUT).status_code
    valid = VALID_URL_STATUSES - {403} if public else VALID_URL_STATUSES
    assert status in valid, f"unexpected {status=} for {url}"


@pytest.mark.parametrize(
    ("status", "body", "error"),
    [
        (206, b"x", None),
        (200, b"full response", None),
        (200, b"", "empty download"),
        (202, b"", "unexpected status=202"),
        (403, b"forbidden", "unexpected status=403"),
        (404, b"missing", "unexpected status=404"),
    ],
)
def test_public_figshare_download(status: int, body: bytes, error: str | None) -> None:
    """Only a readable public Figshare file satisfies the pending model check."""
    url = "https://figshare.com/files/12345"
    with (
        requests.Session() as session,
        patch.object(
            session, "get", return_value=make_mock_response(body, status)
        ) as get,
    ):
        if error:
            with pytest.raises(AssertionError, match=error):
                check_url(session, url, public=True)
        else:
            check_url(session, url, public=True)
        get.assert_called_once_with(
            "https://api.figshare.com/v3/file/download/12345",
            headers={"Range": "bytes=0-0"},
            stream=True,
            timeout=TIMEOUT,
        )


def checked_models() -> list[Model]:
    """Active models and pending submissions, whose hosted files CI checks."""
    return [m for m in Model if m.metadata["lifecycle"] in {"active", "pending"}]


@pytest.mark.network
def test_model_file_refs_match_figshare(url_session: requests.Session) -> None:
    """Active models' files are in project Figshare articles with matching size/md5."""
    # checked from public file listings, no downloads
    hosted: dict[str, dict] = {}
    for article_id in filter(None, figshare.MODEL_PRED_ARTICLE_IDS.values()):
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
    for model in checked_models():
        for key_path, name in iter_file_refs(model.metrics):
            ref = reduce(getitem, key_path, model.metrics)
            url = ref.get("url") or ""
            file_id = url.removeprefix(f"{figshare.DOWNLOAD_URL_PREFIX}/")
            if (file := hosted.get(file_id)) is None:
                if model.is_active:  # a ref without a URL is shared nowhere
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
        f"{len(outside)} files not in the project Figshare articles; archive them "
        "with `scripts/ingest_model.py <model> --archive-only`:\n" + "\n".join(outside)
    )
    assert not problems, f"{len(problems)}/{n_checked} FileRefs differ:\n" + "\n".join(
        problems
    )


@pytest.mark.network
def test_model_prediction_urls(url_session: requests.Session) -> None:
    """All prediction file URLs of active models and pending submissions resolve."""
    import concurrent.futures

    tasks: dict[str, str] = {}
    public: set[str] = set()  # pending submissions' files, not yet archived
    for model in checked_models():
        if pr_url := model.metadata["pr_url"]:
            tasks[pr_url] = model.name
        else:  # a submission may predate its PR
            assert not model.is_active, f"{model.name}: active models need a pr_url"
        metrics = model.metrics
        if not metrics:
            continue
        # walk nested metrics dicts to collect every FileRef URL with its dotted path
        stack: list[tuple[str, dict[str, Any]]] = [("", metrics)]
        while stack:
            parent_key, dct = stack.pop()
            for key, val in dct.items():
                key_path = f"{parent_key}.{key}" if parent_key else key
                if key == "url" and isinstance(val, str):
                    tasks[val] = f"{model.name}.{key_path}"
                    if not model.is_active:
                        public.add(val)
                elif isinstance(val, dict):
                    stack.append((key_path, val))

    errors: list[Exception] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=URL_WORKERS) as executor:
        futures = {
            executor.submit(check_url, url_session, url, public=url in public): url
            for url in tasks
        }
        for future in concurrent.futures.as_completed(futures):
            url = futures[future]
            try:
                future.result()
            except (AssertionError, requests.RequestException) as exc:
                exc.add_note(f"Failed to validate\n{url}\n{tasks[url]}")
                errors.append(exc)

    if errors:
        msg = f"{len(errors)}/{len(tasks)} URLs failed validation"
        raise ExceptionGroup(msg, errors)


@pytest.mark.parametrize(
    ("lifecycle", "pr_url", "file_status", "failed_urls"),
    [
        # pending submissions may predate their PR, but must host files publicly
        ("pending", None, 403, {"https://example.com/preds.csv.gz"}),
        ("pending", None, 200, set()),
        ("active", "https://github.com/pr/1", 403, set()),  # archived: may throttle
        ("active", None, 200, None),  # active models need a pr_url
    ],
)
def test_model_prediction_urls_statuses(
    monkeypatch: pytest.MonkeyPatch,
    lifecycle: str,
    pr_url: str | None,
    file_status: int,
    failed_urls: set[str] | None,
) -> None:
    """Null pr_urls only pass for pending models, 403s only for archived files."""
    url = "https://example.com/preds.csv.gz"
    model = Model["mace_mpa_0"]
    metadata = model.metadata | {"lifecycle": lifecycle, "pr_url": pr_url}
    metadata["metrics"] = {"discovery": {"pred_file": {"name": "x", "url": url}}}
    patch_model_metadata(monkeypatch, model, metadata)

    def fake_head(head_url: str, **_kwargs: object) -> requests.Response:
        assert isinstance(head_url, str), head_url  # check_url never gets a null URL
        return make_mock_response(b"", file_status if head_url == url else 200)

    session = requests.Session()
    monkeypatch.setattr(session, "head", fake_head)
    if failed_urls is None:
        with pytest.raises(AssertionError, match="active models need a pr_url"):
            test_model_prediction_urls(session)
    elif failed_urls:
        with pytest.raises(ExceptionGroup) as exc_info:
            test_model_prediction_urls(session)
        failed = {exc.__notes__[0].split("\n")[1] for exc in exc_info.value.exceptions}
        assert failed == failed_urls
    else:
        test_model_prediction_urls(session)
