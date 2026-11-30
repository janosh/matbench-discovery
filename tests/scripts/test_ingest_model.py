"""Tests for the model submission-ingestion checklist without running evaluations."""

import gzip
import hashlib
import json
import os
import subprocess
from collections.abc import Callable
from pathlib import Path

import pytest

import scripts.ingest_model as ingest
import scripts.upload_model_preds_to_figshare as upload
from matbench_discovery import ROOT
from matbench_discovery.data import kappa_sidecar_section
from matbench_discovery.enums import Model
from matbench_discovery.phonons.pipeline import write_json_records


def msgs(checks: ingest.Checklist, status: str) -> list[str]:
    """Return checklist messages with the requested status."""
    return [msg for stat, msg in checks.results if stat == status]


@pytest.fixture(autouse=True)
def shared_runner_calls(monkeypatch: pytest.MonkeyPatch) -> list[list[str]]:
    """Capture shared-runner subprocesses without executing model environments."""
    calls: list[list[str]] = []

    def fake_run(
        command: list[str], *, check: bool, cwd: str, **_kwargs: object
    ) -> None:
        """Record a successful checked subprocess call run from the repo root."""
        assert check is True
        assert cwd == ingest.ROOT
        if command[:3] == ["uv", "pip", "compile"]:  # CUDA-stack resolution
            return
        calls.append(command)

    monkeypatch.setattr(ingest.subprocess, "run", fake_run)
    return calls


@pytest.fixture
def run_cmd_calls(monkeypatch: pytest.MonkeyPatch) -> list[tuple[str, ...]]:
    """Patch ingest.run_cmd and return captured commands."""
    calls: list[tuple[str, ...]] = []

    def fake_run_cmd(*cmd: str) -> bool:
        calls.append(cmd)
        return True

    monkeypatch.setattr(ingest, "run_cmd", fake_run_cmd)
    return calls


@pytest.mark.parametrize("validate_runner", [True, False])
def test_force_model_discovery_pipelines_pass_checklist(
    shared_runner_calls: list[list[str]], validate_runner: bool
) -> None:
    """Calculator-backed force models use the shared discovery runner."""
    checks = ingest.Checklist()
    assert (
        ingest.check_submission(
            Model["mace_mpa_0"], checks, validate_runner=validate_runner
        )
        is False
    )
    assert not msgs(checks, ingest.FAIL)
    expected_runners = (
        {
            f"{ingest.ROOT}/models/run_discovery.py",
            f"{ingest.ROOT}/models/run_kappa.py",
            f"{ingest.ROOT}/models/run_diatomics.py",
        }
        if validate_runner
        else set()
    )
    assert {command[-4] for command in shared_runner_calls} == expected_runners
    assert all(
        command[-3:] == ["--model", Model["mace_mpa_0"].name, "--dry-run"]
        for command in shared_runner_calls
    )


@pytest.mark.parametrize(
    ("host_os", "amd64"), [("linux", False), ("darwin", False), ("darwin", True)]
)
def test_on_linux(monkeypatch: pytest.MonkeyPatch, host_os: str, amd64: bool) -> None:
    """Off Linux, commands run unchanged in a Linux container (amd64 on request)."""
    monkeypatch.setattr(ingest.sys, "platform", host_os)
    monkeypatch.setattr(ingest.platform, "machine", lambda: "arm64")
    monkeypatch.setenv("HF_HOME", "/hf")
    command = ["uv", "run", "models/run_discovery.py", "--dry-run"]
    wrapped = " ".join(ingest.on_linux(command, amd64=amd64))
    assert wrapped.endswith(" ".join(command))
    if host_os == "linux":
        return
    cache = ingest.DEFAULT_CACHE_DIR
    for part in (
        f"docker run --rm --init --platform linux/{'amd64' if amd64 else 'arm64'}",
        *(f"--volume {path}:{path}" for path in (ingest.ROOT, cache)),
        "--volume /hf:/root/.cache/huggingface",
        f"--workdir {ingest.ROOT}",
        "--env HF_TOKEN --env HUGGING_FACE_HUB_TOKEN",  # by name: values off argv
    ):
        assert part in wrapped


def test_archived_discovery_models_skip_shared_runner() -> None:
    """Archived models report why shared discovery execution is unavailable."""
    checks = ingest.Checklist()
    ingest.check_submission(Model["alignn"], checks)
    assert any("discovery is archived:" in msg for msg in msgs(checks, ingest.SKIP))
    assert not any("discovery model" in msg for msg in msgs(checks, ingest.FAIL))
    assert not any(
        msg.startswith("discovery uses shared runner")
        for msg in msgs(checks, ingest.PASS)
    )


@pytest.mark.parametrize("validate_runner", [True, False])
def test_unregistered_discovery_model_validation(
    monkeypatch: pytest.MonkeyPatch, validate_runner: bool
) -> None:
    """Trusted artifact validation does not require PR calculator code."""
    monkeypatch.delitem(
        ingest.CALCULATORS,
        Model["mace_mpa_0"].name,
    )
    checks = ingest.Checklist()
    ingest.check_submission(
        Model["mace_mpa_0"], checks, validate_runner=validate_runner
    )
    failures = "\n".join(msgs(checks, ingest.FAIL))
    assert ("discovery model is not registered" in failures) is validate_runner
    assert ("kappa shared runner unsupported" in failures) is validate_runner


RUNNER_ERROR = "Invalid shared {task} runner configuration:"


@pytest.mark.parametrize(
    ("missing_runner", "process_error", "failing_tasks"),
    [
        ("discovery", None, ["discovery"]),
        ("kappa", None, ["kappa"]),
        ("diatomics", None, ["diatomics"]),
        (
            None,
            subprocess.CalledProcessError(1, ["uv", "run"]),
            ["discovery", "diatomics"],
        ),
        (None, OSError("runner unavailable"), ["discovery", "diatomics"]),
    ],
    ids=["no-discovery", "no-kappa", "no-diatomics", "nonzero-exit", "os-error"],
)
def test_shared_runner_problems_fail_checklist(
    monkeypatch: pytest.MonkeyPatch,
    missing_runner: str | None,
    process_error: Exception | None,
    failing_tasks: list[str],
) -> None:
    """Missing shared runners and runner process errors become checklist failures."""
    if missing_runner:
        real_isfile = ingest.os.path.isfile
        # hide only the runner; other lookups (e.g. local cost artifacts) stay real
        monkeypatch.setattr(
            ingest.os.path,
            "isfile",
            lambda path: (
                not path.endswith(f"run_{missing_runner}.py") and real_isfile(path)
            ),
        )
    if process_error:

        def raise_process_error(*_args: object, **_kwargs: object) -> None:
            """Raise the configured subprocess failure."""
            raise process_error

        monkeypatch.setattr(ingest.subprocess, "run", raise_process_error)
    checks = ingest.Checklist()
    ingest.check_submission(Model["mace_mpa_0"], checks)
    failures = "\n".join(msgs(checks, ingest.FAIL))
    for task in failing_tasks:
        expected = RUNNER_ERROR.format(task=task)
        if missing_runner:
            expected += " shared runner not found"
        assert expected in failures
    # the CUDA-stack resolution fails with the same subprocess errors
    stack_error = "model stack doesn't resolve for linux x86_64"
    assert (stack_error in failures) is (process_error is not None)


def test_energy_only_model_skips_force_tasks() -> None:
    """targets=E models skip geo-opt/phonons/diatomics instead of failing."""
    energy_only_model = next(
        model for model in Model if model.metadata["targets"] == "E"
    )
    checks = ingest.Checklist()
    assert ingest.check_submission(energy_only_model, checks) is True
    assert not msgs(checks, ingest.FAIL)
    skips = msgs(checks, ingest.SKIP)
    assert sum("skipped (targets=E" in msg for msg in skips) >= 4


def test_all_active_models_have_required_metadata() -> None:
    """Every active model has metadata required by evals and the site."""
    failures: dict[str, list[str]] = {}
    for model in Model.active():
        checks = ingest.Checklist()
        ingest.check_submission(model, checks)
        if model_failures := msgs(checks, ingest.FAIL):
            failures[model.name] = model_failures
    assert not failures, failures


@pytest.mark.parametrize(
    ("key", "value", "errors"),
    [
        (
            "pred_file",
            "legacy/path.csv.gz",
            ("Invalid FileRef at metrics.discovery.pred_file",),
        ),
        (
            "pred_file",
            {"name": "models/mace/mace-mpa-0/../2026-09-05-discovery.csv.gz"},
            ("must live under",),
        ),
        # a runner-tagged cost block without the artifact it claims
        (
            "cost",
            {"source": "runner", "hardware": "H200"},
            ("Cost provenance: metrics.discovery", "run_info_file"),
        ),
    ],
)
def test_bad_discovery_metadata_fails_checklist(
    monkeypatch: pytest.MonkeyPatch,
    key: str,
    value: str | dict[str, str],
    errors: tuple[str, ...],
) -> None:
    """Malformed artifact or cost metadata becomes a checklist failure, not a raise."""
    model = Model["mace_mpa_0"]
    discovery = model.metadata["metrics"]["discovery"]
    monkeypatch.setitem(discovery, key, value)
    checks = ingest.Checklist()
    ingest.check_submission(model, checks, validate_runner=False)
    assert any(
        all(error in message for error in errors)
        for message in msgs(checks, ingest.FAIL)
    )


@pytest.mark.parametrize(
    ("argv", "expected_error"),
    [
        (
            ["definitely-not-a-model"],
            "invalid from_ref value: 'definitely-not-a-model'",
        ),
        ([], "model is required unless --payloads-only"),
        (["--payloads-only"], "full payload refresh requires --full-roster"),
        (["mace-mpa-0", "--archive"], "No Figshare API token"),
        (["mace-mpa-0", "--archive-only"], "No Figshare API token"),
        (["mace-mpa-0", "--publish-parity"], "--publish-parity does not accept models"),
        (
            ["mace-mpa-0", "--full-roster"],
            "--full-roster requires --payloads-only without models",
        ),
    ],
)
def test_cli_rejects_invalid_args(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    argv: list[str],
    expected_error: str,
) -> None:
    """Unknown, missing, or unauthenticated CLI arguments fail validation."""
    monkeypatch.delenv("FIGSHARE_TOKEN", raising=False)
    monkeypatch.setattr(ingest.figshare, "ENV_PATH", "/nonexistent/.env")
    with pytest.raises(SystemExit, match="2"):
        ingest.main(argv)
    assert expected_error in capsys.readouterr().err


def test_run_payload_refresh_scopes(run_cmd_calls: list[tuple[str, ...]]) -> None:
    """Targeted and complete refreshes pass explicit scopes and emit reports."""
    models = (Model["mace_mpa_0"], Model["mace_mp_0"])
    assert ingest.main([*(model.name for model in models), "--payloads-only"]) == 0
    *script_calls, report_call, test_call = run_cmd_calls
    assert len(script_calls) == len(ingest.PAYLOAD_SCRIPTS)
    assert any(
        "single_model_per_element_errors.py" in " ".join(cmd) for cmd in script_calls
    )
    assert all(
        cmd[2:4] == ("--with-editable", ".")
        and cmd[-3:] == ("--models", *(model.name for model in models))
        for cmd in script_calls
    )
    assert "summarize_payload_changes.py" in " ".join(report_call)
    assert "pytest" in test_call
    assert test_call[2:4] == ("--with-editable", ".")
    run_cmd_calls.clear()
    ingest.run_payload_refresh(ingest.Checklist())
    *payload_calls, _report_call, _test_call = run_cmd_calls
    assert len(payload_calls) == len(ingest.PAYLOAD_SCRIPTS)
    assert all(command[-1] == "--full-roster" for command in payload_calls)


def test_run_model_steps_appends_model_args(
    run_cmd_calls: list[tuple[str, ...]],
) -> None:
    """Per-model eval subprocesses run against the editable project with --models."""
    checks = ingest.Checklist()
    steps = [("Geo-opt analysis", True, True, "scripts/analyze_geo_opt.py")]
    ingest.run_model_steps(
        "evals", steps, Model["mace_mpa_0"], checks, energy_only=False
    )
    expected = ("uv", "run", "--with-editable", ".", "scripts/analyze_geo_opt.py")
    assert run_cmd_calls == [(*expected, "--models", "mace_mpa_0")]
    assert checks.n_failed == 0


def test_publish_parity_assets_once(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    run_cmd_calls: list[tuple[str, ...]],
) -> None:
    """Parity publication uploads only absent immutable assets, once per type."""
    asset_bytes = b"parity asset"
    entry = {
        "asset": "asset.json.gz",
        "sha256": hashlib.sha256(asset_bytes).hexdigest(),
    }
    parity_entry = entry | {"asset": "parity.json.gz"}
    modes_entry = entry | {"asset": "modes.json.gz"}
    # base, a model's parity asset and its modes asset all have distinct stems
    manifest = {
        "base": entry,
        "model_assets": {"model-key": {"parity": parity_entry, "modes": modes_entry}},
    }
    # publish_parity_assets uploads sorted(pending), not manifest order
    asset_names = tuple(
        sorted((entry["asset"], parity_entry["asset"], modes_entry["asset"]))
    )
    asset_paths = []
    for parity_type in ("energy", "kappa"):
        manifest_path = (
            tmp_path / f"site/src/lib/parity/{parity_type}-parity-manifest.json"
        )
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
        for name in asset_names:
            asset_path = tmp_path / f"site/static/{parity_type}-parity/assets/{name}"
            asset_path.parent.mkdir(parents=True, exist_ok=True)
            asset_path.write_bytes(asset_bytes)
            asset_paths.append(asset_path)
    # manifests and assets resolve against ROOT, never the caller's cwd
    monkeypatch.setattr(ingest, "ROOT", str(tmp_path))
    monkeypatch.setattr(ingest, "release_asset_digests", dict)
    assert ingest.main(["--publish-parity"]) == 0
    assert len(run_cmd_calls) == 2
    assert all(
        command[:4] == ("gh", "release", "upload", "v1.0.0")
        and command[4:]
        == tuple(
            f"site/static/{parity_type}-parity/assets/{name}" for name in asset_names
        )
        for command, parity_type in zip(run_cmd_calls, ("energy", "kappa"), strict=True)
    )
    assert all("--clobber" not in command for command in run_cmd_calls)

    for asset_path in asset_paths:
        asset_path.write_bytes(b"corrupt")
    run_cmd_calls.clear()
    assert ingest.main(["--publish-parity"]) == 1
    assert not run_cmd_calls

    published = dict.fromkeys(asset_names, f"sha256:{entry['sha256']}")
    monkeypatch.setattr(ingest, "release_asset_digests", lambda: published)
    run_cmd_calls.clear()
    assert ingest.main(["--publish-parity"]) == 0
    assert not run_cmd_calls

    published[entry["asset"]] = "sha256:conflict"
    assert ingest.main(["--publish-parity"]) == 1
    assert not run_cmd_calls


def test_uv_run_args_preserves_child_args() -> None:
    """uv_run_args shell-splits the command, keeping child args such as --extra."""
    assert ingest.uv_run_args('python -c "print(1)" --extra keep') == (
        *("uv", "run", "--with-editable", ".", "python", "-c", "print(1)"),
        *("--extra", "keep"),
    )


@pytest.mark.parametrize(
    ("lifecycle", "expected"),
    [("pending  # copied from the template", "active"), ("superseded", "superseded")],
)
def test_activate_pending_only_flips_pending_lifecycle(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, lifecycle: str, expected: str
) -> None:
    """Ingestion activates pending submissions and leaves other lifecycles alone."""
    model = Model["mace_mpa_0"]
    yaml_path = tmp_path / "model.yml"
    yaml_path.write_text(
        f"model_key: x\nlifecycle: {lifecycle}\nnotes:\n  lifecycle: pending\n"
    )
    monkeypatch.setattr(
        type(model), "yaml_path", property(lambda _self: str(yaml_path))
    )
    monkeypatch.delitem(vars(model), "metadata", raising=False)
    ingest.activate_pending(model)
    assert model.metadata["lifecycle"] == expected
    assert model.metadata["notes"] == {"lifecycle": "pending"}  # nested key untouched


def test_main_activates_pending_models_only_after_validation(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Full ingestion derives a sidecar and activates the model between validation
    and its eval steps.
    """
    calls: list[str] = []

    def record(name: str, result: object = None) -> Callable[..., object]:
        return lambda *_args, **_kwargs: calls.append(name) or result

    monkeypatch.setattr(ingest, "check_submission", record("check", result=False))
    monkeypatch.setattr(ingest, "activate_pending", record("activate"))
    monkeypatch.setattr(ingest, "derive_harmonic_sidecar", record("derive"))
    monkeypatch.setattr(ingest, "run_model_steps", record("steps"))
    monkeypatch.setattr(ingest, "run_payload_refresh", record("payloads"))
    assert ingest.main(["mace-mpa-0"]) == 0
    # derived before activation (a failed derivation leaves the model pending) and
    # before the kappa parity assets read the sidecar
    assert calls == ["check", "derive", "activate", "steps", "steps", "payloads"]


@pytest.mark.parametrize("force_reupload", [False, True])
def test_figshare_dry_run_hashes_only_for_exact_match(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    force_reupload: bool,
) -> None:
    """Dry runs hash for exact-match reporting unless forced upload bypasses it."""

    def fake_hash(_file_path: str) -> tuple[str, int]:
        """Fail if forced dry runs perform unnecessary hashing."""
        if force_reupload:
            pytest.fail("forced dry run hashed the artifact")
        return "abc123", 11

    monkeypatch.setattr(upload.figshare, "article_exists", lambda _article_id: True)
    monkeypatch.setattr(upload.figshare, "get_existing_files", lambda _article_id: {})
    monkeypatch.setattr(upload.figshare, "get_file_hash_and_size", fake_hash)
    monkeypatch.setattr(
        upload.figshare,
        "file_exists_with_same_hash",
        lambda *_args, **_kwargs: (True, 123),
    )
    monkeypatch.setattr(
        upload, "resolve_artifact_path", lambda *_args: Model["mace_mp_0"].yaml_path
    )
    monkeypatch.setattr(upload, "resolve_verified_file", lambda path, **_kw: path)

    upload.update_one_modeling_task_article(
        "discovery",
        [Model["mace_mp_0"]],
        modeling_tasks={"discovery": {"label": "Discovery"}},
        dry_run=True,
        force_reupload=force_reupload,
    )

    assert (
        "Skipped (already exists with same hash): 1" in capsys.readouterr().out
    ) is not force_reupload


@pytest.mark.parametrize("local", ["missing", "stale"])
def test_archive_fetches_published_files_instead_of_skipping(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, local: str
) -> None:
    """A published ref (with md5) missing or stale locally is fetched from its URL
    and archived, never skipped (leaving it only on the submitter's account) nor
    swapped for a different local file.
    """
    model = Model["mace_mp_0"]
    pred_ref = model.metrics["discovery"]["pred_file"]
    local_path = tmp_path / pred_ref["name"]
    if local == "stale":
        local_path.parent.mkdir(parents=True)
        local_path.write_text("not the published content")
    fetched: list[tuple[str, str, str]] = []

    def fetch(path: str, *, url: str, label: str, md5: str) -> str:
        """Stand in for the verified download of the declared content."""
        fetched.append((path, url, md5))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, mode="w") as file:
            file.write(label)
        return path

    def resolve(_yaml_path: str, rel_path: str) -> str:
        """Like resolve_artifact_path under tmp_path: missing files raise."""
        if not os.path.isfile(path := f"{tmp_path}/{rel_path}"):
            raise FileNotFoundError(path)
        return path

    monkeypatch.setattr(upload, "ROOT", str(tmp_path))
    monkeypatch.setattr(upload, "resolve_verified_file", fetch)
    monkeypatch.setattr(upload, "resolve_artifact_path", resolve)
    monkeypatch.setattr(
        upload, "repo_relative_path", lambda path: os.path.relpath(path, tmp_path)
    )
    monkeypatch.setattr(upload.figshare, "article_exists", lambda _article_id: True)
    monkeypatch.setattr(upload.figshare, "get_existing_files", lambda _article_id: {})
    monkeypatch.setattr(
        upload.figshare, "get_file_hash_and_size", lambda _path: ("abc123", 11)
    )
    monkeypatch.setattr(
        upload.figshare,
        "file_exists_with_same_hash",
        lambda *_args, **_kwargs: (False, None),
    )
    upload.update_one_modeling_task_article(
        "discovery",
        [model],
        modeling_tasks={"discovery": {"label": "Discovery"}},
        dry_run=True,
    )
    assert (str(local_path), pred_ref["url"], pred_ref["md5"]) in fetched
    assert local_path.read_text() == f"{model.name} discovery"  # declared content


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


@pytest.mark.parametrize(
    ("lifecycle", "files", "versions", "expected"),
    [
        ("active", "url", [2], ("ok", "found in YAML")),  # no download
        ("pending", "", [], ("fail", "or force_file required")),
        ("active", "", [], ("fail", "or force_file required")),
        ("active", "exempt", [], ("skip", "run predates sidecars")),
        ("pending", "force_file", [], ("ok", "will be derived from force_file")),
        ("pending", "dangling+force_file", [], ("ok", "will be derived")),
        ("pending", "url", [3, 3], ("ok", "uses schema v3 (2 records)")),
        ("pending", "harmonic", [3], ("ok", "uses schema v3 (1 records)")),
        ("pending", "on_disk", [3], ("ok", "uses schema v3 (1 records)")),
        ("pending", "url", [3, 2], ("fail", "has schema v2, needs v3: rerun kappa")),
        ("pending", "url+force_file", [2], ("fail", "remove phonon_file so")),
        ("pending", "url", [], ("fail", "holds no records")),
        ("pending", "corrupt", [], ("fail", "unreadable: BadGzipFile")),
    ],
)
def test_kappa_requires_v3_harmonic_sidecar(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    lifecycle: str,
    files: str,
    versions: list[int],
    expected: tuple[str, str],
) -> None:
    """Kappa models need a v3 sidecar on hand (archived or on disk) or force sets
    to derive one from; only exempt legacy runs may lack both and only pending
    sidecars are read.
    """
    model = Model["mace_mpa_0"]
    monkeypatch.setitem(model.metadata, "lifecycle", lifecycle)
    kappa_103 = model.metadata["metrics"]["phonons"]["kappa_103"]
    for key in ("phonon_file", "force_file", "harmonic"):
        monkeypatch.delitem(kappa_103, key, raising=False)
    monkeypatch.setattr(ingest, "ROOT", str(tmp_path))
    name = "models/x/x/2026-01-02-phonons-kappa-103-phonons.json.gz"
    url_ref = {"name": name, "url": "https://example.com/x"}
    refs = {
        "url": {"phonon_file": url_ref},
        "harmonic": {"harmonic": {"phonon_file": url_ref}},
        "on_disk": {"phonon_file": {"name": name}},
        "corrupt": {"phonon_file": {"name": name}},
        "dangling+force_file": {"phonon_file": {"name": "gone.json.gz"}},
    }
    for key, ref in refs.get(files, {}).items():
        monkeypatch.setitem(kappa_103, key, ref)
    if "force_file" in files:
        monkeypatch.setitem(kappa_103, "force_file", url_ref)
    if files == "url+force_file":
        monkeypatch.setitem(kappa_103, "phonon_file", url_ref)
    if files == "exempt":
        monkeypatch.setattr(ingest, "SIDECAR_EXEMPT_MODELS", {model.key})
    sidecar_path = tmp_path / name
    sidecar_path.parent.mkdir(parents=True)
    if files == "corrupt":
        sidecar_path.write_text("not gzip")
    else:
        with gzip.open(sidecar_path, mode="wt", encoding="utf-8") as file:
            write_json_records(file, [{"schema_version": ver} for ver in versions])
    reads: list[str] = []
    monkeypatch.setattr(
        Model,
        "kappa_103_phonon_path",
        property(lambda _self: reads.append("sidecar") or str(sidecar_path)),
    )
    checks = ingest.Checklist()
    ingest.check_submission(model, checks, validate_runner=False)
    status = {"ok": ingest.PASS, "fail": ingest.FAIL, "skip": ingest.SKIP}
    sidecar_msgs = [
        (state, msg)
        for state, msg in checks.results
        if "Harmonic phonon" in msg or "or force_file" in msg
    ]
    assert len(sidecar_msgs) == 1, sidecar_msgs
    assert sidecar_msgs[0][0] == status[expected[0]]
    assert expected[1] in sidecar_msgs[0][1], sidecar_msgs
    on_hand = files in ("url", "harmonic", "on_disk", "corrupt", "url+force_file")
    assert bool(reads) == (lifecycle == "pending" and on_hand)


@pytest.mark.parametrize(
    ("harmonic_only", "refit_errors", "run_harmonic_errors", "expected"),
    [
        (False, {}, {}, ("ok", "derived from force_file")),
        (True, {}, {}, ("ok", "derived from force_file")),
        # a material the run also failed may stay without harmonic data
        (False, {"mp-1": "boom"}, {"mp-1": {"harmonic": {}}}, ("ok", "1 without")),
        (False, {"mp-1": "boom"}, {}, ("fail", "refit failed for 1 materials")),
    ],
)
def test_derive_harmonic_sidecar_from_force_file(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    harmonic_only: bool,
    refit_errors: dict[str, str],
    run_harmonic_errors: dict[str, object],
    expected: tuple[str, str],
) -> None:
    """A run without a sidecar on hand gets one derived from force_file next to it,
    unless the refit fails where the run had harmonic data; one with a sidecar (or
    without kappa results) is left alone.
    """
    model = Model["mace_mpa_0"]
    artifact_dir = f"{ROOT}/models/mace/mace-mpa-0"
    force_name = "2026-01-02-phonons-kappa-103-forces.h5"
    force_ref = {"force_file": {"name": f"models/mace/mace-mpa-0/{force_name}"}}
    sidecars = {"harmonic": force_ref} if harmonic_only else force_ref
    kappa_103 = {"pred_file": {"name": "x"}, **sidecars}
    yaml_path = tmp_path / "model.yml"
    yaml_path.write_text(
        json.dumps({"model_key": "x", "metrics": {"phonons": {"kappa_103": kappa_103}}})
    )
    monkeypatch.setattr(
        type(model), "yaml_path", property(lambda _self: str(yaml_path))
    )
    monkeypatch.delitem(vars(model), "metadata", raising=False)
    preds_path = tmp_path / "preds.json"
    preds_path.write_text(
        json.dumps(
            [
                {"material_id": mid, "phonon_errors": errs}
                for mid, errs in {"mp-0": {}, **run_harmonic_errors}.items()
            ]
        )
    )
    monkeypatch.setattr(
        type(model), "kappa_103_path", property(lambda _self: str(preds_path))
    )
    monkeypatch.setattr(
        type(model),
        "kappa_103_force_path",
        property(lambda _self: f"{artifact_dir}/{force_name}"),
    )
    derived: list[tuple[str, str]] = []
    monkeypatch.setattr(
        ingest,
        "phonon_artifact_from_force_sets",
        lambda force_path, path: derived.append((force_path, path)) or refit_errors,
    )
    _ = model.metadata  # cached before derive, which must refresh it
    checks = ingest.Checklist()
    ingest.derive_harmonic_sidecar(model, checks)
    sidecar_name = force_name.replace("-forces.h5", "-phonons.json.gz")
    assert derived == [
        (f"{artifact_dir}/{force_name}", f"{artifact_dir}/{sidecar_name}")
    ]
    state, msg = checks.results[-1]
    assert state == {"ok": ingest.PASS, "fail": ingest.FAIL}[expected[0]]
    assert expected[1] in msg
    phonon_ref = kappa_sidecar_section(model.metrics).get("phonon_file")
    if expected[0] == "fail":  # nothing registered for a broken derivation
        assert phonon_ref is None
        return
    assert phonon_ref == {"name": f"models/mace/mace-mpa-0/{sidecar_name}"}
    monkeypatch.setattr(ingest, "sidecar_on_hand", lambda _ref: True)
    ingest.derive_harmonic_sidecar(model, checks)  # a sidecar is on hand now
    assert len(derived) == 1
    model.metadata["metrics"] = {"discovery": {}}  # no kappa results: no-op
    ingest.derive_harmonic_sidecar(model, checks)
    assert len(derived) == 1


def test_sidecar_exempt_models_lack_both_kappa_sidecars() -> None:
    """Exemptions cover only active kappa runs without phonon_file and force_file,
    so a rerun that adds a sidecar must also drop its exemption.
    """
    for key in ingest.SIDECAR_EXEMPT_MODELS:
        model = Model.from_ref(key)
        assert model.is_active, key
        sidecars = kappa_sidecar_section(model.metrics)
        assert sidecars.get("pred_file"), key  # a kappa run exists
        assert not {"phonon_file", "force_file"} & set(sidecars), key
    assert kappa_sidecar_section({"discovery": {}}) == {}  # no kappa results
