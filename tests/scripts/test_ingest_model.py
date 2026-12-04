"""Tests for the model submission-ingestion checklist without running evaluations."""

import datetime as dt
import gzip
import hashlib
import json
import os
import subprocess
from collections.abc import Callable
from pathlib import Path

import pytest

import scripts.ingest_model as ingest
from matbench_discovery import artifact_path
from matbench_discovery.enums import Model
from matbench_discovery.model_yaml import kappa_sidecar_section


def msgs(checks: ingest.Checklist, status: str) -> list[str]:
    """Return checklist messages with the requested status."""
    return [msg for stat, msg in checks.results if stat == status]


# the real one, before shared_runner_calls stubs it out for check_submission
clear_dry_run_outputs = ingest.clear_dry_run_outputs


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
    # check_submission would otherwise delete the checkout's real dry-run outputs
    monkeypatch.setattr(ingest, "clear_dry_run_outputs", lambda _model_dir: [])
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


def test_force_model_discovery_pipelines_pass_checklist(
    shared_runner_calls: list[list[str]],
    monkeypatch: pytest.MonkeyPatch,
    artifact_cache: Path,
) -> None:
    """Force models run the shared runners after clearing earlier dry-run outputs."""
    cleared: list[str] = []
    monkeypatch.setattr(ingest, "clear_dry_run_outputs", cleared.append)
    checks = ingest.Checklist()
    assert ingest.check_submission(Model["mace_mpa_0"], checks) is False
    assert not msgs(checks, ingest.FAIL)
    assert {command[-4] for command in shared_runner_calls} == {
        f"{ingest.ROOT}/scripts/run_{task}.py"
        for task in ("discovery", "phonons", "diatomics")
    }
    # dry-run outputs live in the artifact cache, not the checkout
    assert cleared == [f"{artifact_cache}/{Model['mace_mpa_0'].artifact_dir}"]
    assert all(
        command[-3:] == ["--model", Model["mace_mpa_0"].name, "--dry-run"]
        for command in shared_runner_calls
    )


@pytest.mark.parametrize(
    "script",
    [
        *ingest.PAYLOAD_SCRIPTS,
        *(step[-1] for step in (*ingest.EVAL_STEPS, *ingest.FIG_STEPS)),
    ],
)
def test_ingest_step_scripts_exist(script: str) -> None:
    """Every payload, eval and figure step points at an existing script."""
    assert os.path.isfile(f"{ingest.ROOT}/{script.split(maxsplit=1)[0]}")


def test_clear_dry_run_outputs(tmp_path: Path) -> None:
    """Dry-run shards and artifacts go (harmonic subdirs too), real outputs stay."""
    stale = [
        "2026-11-30-wbm-IS2RE-FIRE-dry-run-shards/shard-000-of-001.jsonl",
        "harmonic/2026-11-30-phonondb-kappa-103-dry-run-shards/manifest.json",
        "dry-run/2026-11-30-diatomics.json.gz",
    ]
    kept = [
        "2026-11-29-wbm-IS2RE-FIRE-shards/shard-000-of-096.jsonl",
        "2026-11-29-discovery.csv.gz",
    ]
    for rel_path in (*stale, *kept):
        (tmp_path / rel_path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel_path).write_text("x")
    deleted = clear_dry_run_outputs(str(tmp_path))
    assert sorted(os.path.relpath(path, tmp_path) for path in deleted) == sorted(
        os.path.normpath(os.path.dirname(rel_path)) for rel_path in stale
    )
    assert [rel for rel in (*stale, *kept) if (tmp_path / rel).exists()] == kept


@pytest.mark.parametrize(
    ("host_os", "amd64"), [("linux", False), ("darwin", False), ("darwin", True)]
)
def test_on_linux(monkeypatch: pytest.MonkeyPatch, host_os: str, amd64: bool) -> None:
    """Off Linux, commands run unchanged in a Linux container (amd64 on request)."""
    monkeypatch.setattr(ingest.sys, "platform", host_os)
    monkeypatch.setattr(ingest.platform, "machine", lambda: "arm64")
    monkeypatch.setenv("HF_HOME", "/hf")
    command = ["uv", "run", "scripts/run_discovery.py", "--dry-run"]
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


@pytest.mark.parametrize(
    ("model_name", "reason"),
    [
        ("alignn", "archived direct predictor without an ASE calculator"),
        ("gxtnet_s_oam", "model weights were not released"),  # derived from license
    ],
)
def test_archived_discovery_models_skip_shared_runner(
    model_name: str, reason: str
) -> None:
    """Archived models report why shared discovery execution is unavailable."""
    checks = ingest.Checklist()
    ingest.check_submission(Model[model_name], checks)
    assert f"discovery is archived: {reason}" in msgs(checks, ingest.SKIP)
    assert not any("discovery model" in msg for msg in msgs(checks, ingest.FAIL))
    assert not any(
        msg.startswith("discovery uses shared runner")
        for msg in msgs(checks, ingest.PASS)
    )


@pytest.mark.parametrize(
    ("checkpoint_license", "status"),
    [("unreleased", ingest.SKIP), ("MIT", ingest.FAIL)],
)
def test_kappa_without_calculator_fails_unless_weights_unreleased(
    monkeypatch: pytest.MonkeyPatch, checkpoint_license: str, status: str
) -> None:
    """Kappa without a calculator fails, unless nobody else can run the weights."""
    license_info = Model["gxtnet_s_oam"].metadata["license"]
    monkeypatch.setitem(license_info, "checkpoint", checkpoint_license)
    checks = ingest.Checklist()
    ingest.check_submission(Model["gxtnet_s_oam"], checks)
    assert any(
        "phonons shared runner unsupported" in msg for msg in msgs(checks, status)
    )


def test_unregistered_discovery_model_fails(monkeypatch: pytest.MonkeyPatch) -> None:
    """Models without a registered calculator fail the discovery and kappa checks."""
    monkeypatch.setattr(ingest, "CALCULATORS", {})
    checks = ingest.Checklist()
    ingest.check_submission(Model["mace_mpa_0"], checks)
    failures = "\n".join(msgs(checks, ingest.FAIL))
    assert "discovery model is not registered" in failures
    assert "phonons shared runner unsupported" in failures


RUNNER_ERROR = "Invalid shared {task} runner configuration:"


@pytest.mark.parametrize(
    ("missing_runner", "process_error", "failing_tasks"),
    [
        ("discovery", None, ["discovery"]),
        ("phonons", None, ["phonons"]),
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
    ingest.check_submission(model, checks)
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
        (
            ["mace-mpa-0", "mace-mp-0", "--archive"],
            "multiple models are supported only with --payloads-only or --archive-only",
        ),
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


def test_archive_only_uploads_all_models_in_one_run(
    monkeypatch: pytest.MonkeyPatch, run_cmd_calls: list[tuple[str, ...]]
) -> None:
    """Archiving several models runs one upload so each article publishes once."""
    monkeypatch.setattr(ingest.figshare, "load_figshare_token", lambda: "token")
    names = ("mace_mpa_0", "mace_mp_0", "orb_v3")
    assert ingest.main([*names, "--archive-only"]) == 0
    (upload_call,) = run_cmd_calls
    assert "upload_model_preds_to_figshare.py" in " ".join(upload_call)
    assert upload_call[-5:] == ("--models", *names, "--no-interactive")


def test_run_payload_refresh_scopes(run_cmd_calls: list[tuple[str, ...]]) -> None:
    """Targeted and complete refreshes pass explicit scopes and emit reports."""
    models = (Model["mace_mpa_0"], Model["mace_mp_0"])
    assert ingest.main([*(model.name for model in models), "--payloads-only"]) == 0
    *script_calls, report_call, test_call = run_cmd_calls
    assert len(script_calls) == len(ingest.PAYLOAD_SCRIPTS)
    assert any(
        "scripts/site_payloads/per_element_errors.py" in cmd for cmd in script_calls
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
    steps = [("Geo-opt analysis", True, True, "scripts/evals/geo_opt.py")]
    ingest.run_model_steps(
        "evals", steps, Model["mace_mpa_0"], checks, energy_only=False
    )
    expected = ("uv", "run", "--with-editable", ".", "scripts/evals/geo_opt.py")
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


TODAY = dt.datetime.now(dt.UTC).date().isoformat()


@pytest.mark.parametrize(
    ("lifecycle", "dates", "expected", "expected_added"),
    [
        ("pending  # copied from the template", "", "active", TODAY),
        ("pending", "  benchmark_added:\n", "active", TODAY),
        ("pending", "  benchmark_added: '2026-01-02'\n", "active", "2026-01-02"),
        ("superseded", "  benchmark_added:\n", "superseded", None),
    ],
)
def test_activate_pending_only_flips_pending_lifecycle(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    lifecycle: str,
    dates: str,
    expected: str,
    expected_added: str | None,
) -> None:
    """Ingestion activates and dates pending submissions, leaving other lifecycles."""
    model = Model["mace_mpa_0"]
    yaml_path = tmp_path / "model.yml"
    yaml_path.write_text(
        f"model_key: x\ndates:\n{dates or '  paper_published: 2026-01-01\n'}"
        f"lifecycle: {lifecycle}\nnotes:\n  lifecycle: pending\n"
    )
    monkeypatch.setattr(
        type(model), "yaml_path", property(lambda _self: str(yaml_path))
    )
    monkeypatch.delitem(vars(model), "metadata", raising=False)
    ingest.activate_pending(model)
    assert model.metadata["lifecycle"] == expected
    assert model.metadata["dates"].get("benchmark_added") == expected_added
    assert model.metadata["notes"] == {"lifecycle": "pending"}  # nested key untouched


def test_main_activates_pending_models_only_after_validation(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Full ingestion activates the model between validation and its eval steps."""
    calls: list[str] = []

    def record(name: str, result: object = None) -> Callable[..., object]:
        return lambda *_args, **_kwargs: calls.append(name) or result

    monkeypatch.setattr(ingest, "check_submission", record("check", result=False))
    monkeypatch.setattr(ingest, "activate_pending", record("activate"))
    monkeypatch.setattr(ingest, "run_model_steps", record("steps"))
    monkeypatch.setattr(ingest, "run_payload_refresh", record("payloads"))
    assert ingest.main(["mace-mpa-0"]) == 0
    assert calls == ["check", "activate", "steps", "steps", "payloads"]


SIDECAR_NAME = (
    f"{Model['mace_mpa_0'].artifact_dir}/2026-01-02-phonons-kappa-103-phonons.json.gz"
)
URL_REF = {"name": SIDECAR_NAME, "url": "https://example.com/x"}


@pytest.mark.parametrize(
    ("lifecycle", "refs", "sidecar", "expected"),
    [
        ("active", {"phonon_file": URL_REF}, [], ("ok", "found in YAML", False)),
        ("pending", {}, [], ("fail", "required in", False)),
        ("exempt", {}, [], ("skip", "run predates sidecars", False)),
        ("pending", {"force_file": URL_REF}, [], ("fail", "required in", False)),
        ("pending", {"phonon_file": URL_REF}, [3, 3], ("ok", "v3 (2)", True)),
        (
            "pending",
            {"harmonic": {"phonon_file": {"name": SIDECAR_NAME}}},  # on disk
            [3, 3],
            ("ok", "v3 (2)", True),
        ),
        ("pending", {"phonon_file": URL_REF}, [3, 2], ("fail", "schema {2, 3}", True)),
        ("pending", {"phonon_file": URL_REF}, "corrupt", ("fail", "BadGzipFile", True)),
        (
            "pending",
            {"phonon_file": URL_REF},
            {"mp-0": 3},
            ("fail", "not a JSON", True),
        ),
    ],
)
def test_kappa_requires_v3_harmonic_sidecar(
    monkeypatch: pytest.MonkeyPatch,
    artifact_cache: Path,
    lifecycle: str,
    refs: dict[str, object],
    sidecar: list[int] | dict[str, int] | str,
    expected: tuple[str, str, bool],
) -> None:
    """Kappa needs a phonon_file unless exempt; pending sidecars must be schema v3."""
    model = Model["mace_mpa_0"]
    if lifecycle == "exempt":
        monkeypatch.setattr(ingest, "SIDECAR_EXEMPT_MODELS", {model.key})
    monkeypatch.setitem(
        model.metadata, "lifecycle", "active" if lifecycle == "exempt" else lifecycle
    )
    kappa_103 = model.metadata["metrics"]["phonons"]["kappa_103"]
    for key in ("phonon_file", "force_file", "harmonic"):
        monkeypatch.delitem(kappa_103, key, raising=False)
    for key, ref in refs.items():
        monkeypatch.setitem(kappa_103, key, ref)
    sidecar_path = artifact_cache / SIDECAR_NAME
    sidecar_path.parent.mkdir(parents=True)
    if sidecar == "corrupt":
        sidecar_path.write_text("not gzip")
    else:
        records = [
            {"material_id": f"mp-{idx}", "schema_version": version}
            for idx, version in enumerate(sidecar)
        ]
        with gzip.open(sidecar_path, mode="wt", encoding="utf-8") as file:
            json.dump(sidecar if isinstance(sidecar, dict) else records, file)
    # the real resolver must find the sidecar in the artifact cache (no download)
    reads: list[str | None] = []
    resolve_sidecar = Model.kappa_103_phonon_path.fget
    monkeypatch.setattr(
        Model,
        "kappa_103_phonon_path",
        property(lambda self: reads.append(resolve_sidecar(self)) or reads[-1]),
    )
    checks = ingest.Checklist()
    ingest.check_submission(model, checks)
    status = {"ok": ingest.PASS, "fail": ingest.FAIL, "skip": ingest.SKIP}
    sidecar_msgs = [
        (state, msg) for state, msg in checks.results if "Harmonic phonon" in msg
    ]
    assert len(sidecar_msgs) == 1, sidecar_msgs
    assert sidecar_msgs[0][0] == status[expected[0]]
    assert expected[1] in sidecar_msgs[0][1], sidecar_msgs
    # expected[2]: whether the check had to open the sidecar file
    assert reads == ([artifact_path(SIDECAR_NAME)] if expected[2] else [])


def test_sidecar_exempt_models_lack_phonon_file() -> None:
    """Exemptions cover only active kappa runs without phonon_file."""
    for key in ingest.SIDECAR_EXEMPT_MODELS:
        model = Model.from_ref(key)
        assert model.is_active, key
        sidecars = kappa_sidecar_section(model.metrics)
        assert sidecars.get("pred_file"), key  # a kappa run exists
        # a rerun that adds a phonon_file must also drop its exemption
        assert "phonon_file" not in sidecars, key
