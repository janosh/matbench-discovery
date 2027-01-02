"""Tests for the model submission-ingestion checklist without running evaluations."""

import datetime as dt
import gzip
import hashlib
import io
import json
import os
import subprocess
import tarfile
import zlib
from importlib import import_module
from pathlib import Path
from typing import Any
from unittest.mock import MagicMock

import numpy as np
import pytest
from pymatgen.core import Lattice, Structure

import scripts.ingest_model as ingest
from matbench_discovery import artifact_path, file_digest, json_ready
from matbench_discovery.calculators import CALCULATORS
from matbench_discovery.enums import Model
from matbench_discovery.md import REFERENCE_THERMOSTATS
from matbench_discovery.model_yaml import (
    artifact_filename,
    round_trip_yaml,
)
from matbench_discovery.phonons.force_sets import (
    merge_force_set_files,
    write_force_set_file,
)
from matbench_discovery.relaxed_structures import geo_index_path, write_geo_opt_file
from scripts.md_pack_rollouts import pack
from tests.utils import (
    make_force_set,
    make_harmonic_record,
    noise_rollout,
    patch_model_metadata,
)

PACKED_ROLLOUT = pack(io.BytesIO(noise_rollout(2)), time_step_fs=1)[0]


def msgs(checks: ingest.Checklist, status: str) -> list[str]:
    """Return checklist messages with the requested status."""
    return [msg for stat, msg in checks.results if stat == status]


# the real ones, before fixtures stub them out for check_submission
clear_dry_run_outputs = ingest.clear_dry_run_outputs
check_raw_files = ingest.check_raw_files
pytestmark = pytest.mark.usefixtures("shared_runner_calls")


@pytest.fixture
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
    monkeypatch.setattr(ingest, "clear_dry_run_outputs", lambda _model_dir: None)
    return calls


@pytest.fixture
def no_artifact_reads(monkeypatch: pytest.MonkeyPatch) -> None:
    """Skip the checks that read (or download) a pending submission's files."""
    files = ("run_provenance", "harmonic_sidecar", "phonon_displacement", "raw_files")
    for name in files:
        monkeypatch.setattr(ingest, f"check_{name}", lambda *_args: None)


@pytest.fixture
def run_cmd_calls(monkeypatch: pytest.MonkeyPatch) -> list[tuple[str, ...]]:
    """Patch ingest.run_cmd and return captured commands."""
    calls: list[tuple[str, ...]] = []

    def fake_run_cmd(*cmd: str) -> bool:
        calls.append(cmd)
        return True

    monkeypatch.setattr(ingest, "run_cmd", fake_run_cmd)
    return calls


@pytest.mark.parametrize(
    ("model_key", "python"), [("mace_mpa_0", "3.14"), ("grace_1l_oam", "3.13")]
)
def test_stack_resolves_on_the_python_that_runs_it(
    monkeypatch: pytest.MonkeyPatch, model_key: str, python: str
) -> None:
    """Runner models resolve runner_deps on 3.14, TF workers their whole YAML stack."""
    compiled: list[tuple[str, list[str]]] = []

    def fake_run(command: list[str], **kwargs: str) -> None:
        if command[:3] == ["uv", "pip", "compile"]:
            python_version = command[command.index("--python-version") + 1]
            compiled.append((python_version, kwargs["input"].splitlines()))

    monkeypatch.setattr(ingest.subprocess, "run", fake_run)
    ingest.check_submission(Model[model_key], ingest.Checklist())
    spec = CALCULATORS[model_key]
    yaml_deps = list(Model[model_key].metadata["environment"]["dependencies"])
    expected = yaml_deps if spec.worker_python else list(spec.runner_deps())
    assert compiled == [(python, expected)]
    assert any(dep.startswith("tensorflow") for dep in expected) == bool(
        spec.worker_python
    )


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
    runners = [
        f"{ingest.ROOT}/scripts/run_{task}.py"
        for task in ("discovery", "phonons", "diatomics")
    ]
    assert [command[-4] for command in shared_runner_calls] == runners
    assert all(map(os.path.isfile, runners))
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


def test_ingestion_evaluates_every_task_check_scores() -> None:
    """Ingestion re-scores the tasks --check scores, with the eval scripts' scorers."""
    # MD was once left out of ingestion
    assert {step[-1] for step in ingest.EVAL_STEPS} == {
        f"scripts/evals/{task}.py" for task in ingest.CHECK_SCORERS
    }
    for task in ("phonons", "md"):
        eval_score = import_module(f"scripts.evals.{task}").score
        assert ingest.CHECK_SCORERS[task] is eval_score


def test_clear_dry_run_outputs(tmp_path: Path) -> None:
    """Dry-run shards and artifacts go (harmonic subdirs too), real outputs stay."""
    tmp_path /= "model[1]"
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
        (tmp_path / rel_path).write_text("x", encoding="utf-8")
    clear_dry_run_outputs(str(tmp_path))
    assert [rel for rel in (*stale, *kept) if (tmp_path / rel).exists()] == kept
    assert not any((tmp_path / rel).parent.exists() for rel in stale)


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


@pytest.mark.usefixtures("no_artifact_reads")
@pytest.mark.parametrize(
    ("model_name", "lifecycle", "status"),
    [
        ("alignn", "superseded", ingest.SKIP),  # energy-only, predates the runner
        ("alignn", "pending", ingest.FAIL),
        ("gxtnet_s_oam", "deprecated", ingest.SKIP),  # unreleased weights
        ("matris_v050_mptrj", "superseded", ingest.SKIP),  # unreleased weights
        ("mace_mp_0", "superseded", ingest.FAIL),  # released weights
    ],
)
def test_models_without_calculator(
    monkeypatch: pytest.MonkeyPatch, model_name: str, lifecycle: str, status: str
) -> None:
    """Models need a calculator for the shared runners unless nobody can run them."""
    model = Model[model_name]
    monkeypatch.setitem(model.metadata, "lifecycle", lifecycle)
    monkeypatch.delitem(ingest.CALCULATORS, model_name, raising=False)
    checks = ingest.Checklist()
    energy_only = ingest.check_submission(model, checks)
    unsupported = {
        msg.split()[0]: stat
        for stat, msg in checks.results
        if "shared runner unsupported" in msg
    }
    expected = {"discovery": status}
    if not energy_only:
        expected |= {"phonons": status, "diatomics": ingest.SKIP}
    assert unsupported == expected


@pytest.mark.parametrize(
    "error", [subprocess.CalledProcessError(1, ["uv", "run"]), OSError("unavailable")]
)
def test_subprocess_errors_fail_checklist(
    monkeypatch: pytest.MonkeyPatch, error: Exception
) -> None:
    """Failing runner dry runs and stack resolution become checklist failures."""
    monkeypatch.setattr(ingest.subprocess, "run", MagicMock(side_effect=error))
    checks = ingest.Checklist()
    ingest.check_submission(Model["mace_mpa_0"], checks)
    assert msgs(checks, ingest.FAIL) == [
        f"model stack doesn't resolve for linux x86_64: {error}",
        *(
            f"Invalid shared {task} runner configuration: {error}"
            for task in ("discovery", "phonons", "diatomics")
        ),
    ]


def test_energy_only_model_skips_force_tasks() -> None:
    """targets=E models skip geo-opt/phonons/diatomics instead of failing."""
    energy_only_model = next(
        model for model in Model if model.metadata["targets"] == "E"
    )
    checks = ingest.Checklist()
    assert ingest.check_submission(energy_only_model, checks) is True
    assert not msgs(checks, ingest.FAIL)
    skips = "\n".join(msgs(checks, ingest.SKIP))
    assert skips.count("not required: energy-only (no forces)") == 4
    assert skips.count("skipped (targets=E") == 2  # phonons + diatomics runners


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
    monkeypatch.delitem(discovery, "run_info_file")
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
    uv_run = ("uv", "run", "--with-editable", ".")
    assert report_call == (*uv_run, "scripts/summarize_payload_changes.py")
    test_args = ("--with", "pytest", "pytest", "tests/site/test_fig_payloads.py", "-q")
    assert test_call == (*uv_run, *test_args)
    run_cmd_calls.clear()
    ingest.run_payload_refresh(ingest.Checklist())
    *payload_calls, _report_call, _test_call = run_cmd_calls
    assert len(payload_calls) == len(ingest.PAYLOAD_SCRIPTS)
    assert all(command[-1] == "--full-roster" for command in payload_calls)


def test_run_model_steps_appends_model_args(
    run_cmd_calls: list[tuple[str, ...]], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Model steps run against the editable project with --models, failures recorded."""
    checks = ingest.Checklist()
    steps = [("Geo-opt analysis", True, "scripts/evals/geo_opt.py")]
    ingest.run_model_steps(
        "evals", steps, Model["mace_mpa_0"], checks, energy_only=False
    )
    expected = ("uv", "run", "--with-editable", ".", "scripts/evals/geo_opt.py")
    assert run_cmd_calls == [(*expected, "--models", "mace_mpa_0")]
    assert checks.n_failed == 0
    monkeypatch.setattr(ingest, "run_cmd", lambda *_cmd: False)
    steps = [("Diatomic metrics", True, "scripts/evals/diatomics.py")]
    ingest.run_model_steps(
        "evals", steps, Model["mace_mpa_0"], checks, energy_only=False
    )
    assert msgs(checks, ingest.FAIL) == ["Diatomic metrics failed"]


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
    asset_names = ["asset.json.gz", "modes.json.gz", "parity.json.gz"]
    folders = [f"{kind}-parity" for kind in ("energy", "kappa", "symmetry")]
    for folder in folders:
        manifest_path = tmp_path / f"site/src/lib/parity/{folder}-manifest.json"
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    asset_paths = [
        tmp_path / f"site/static/{folder}/assets/{name}"
        for folder in folders
        for name in asset_names
    ]
    for asset_path in asset_paths:
        asset_path.parent.mkdir(parents=True, exist_ok=True)
        asset_path.write_bytes(asset_bytes)
    # manifests and assets resolve against ROOT, never the caller's cwd
    monkeypatch.setattr(ingest, "ROOT", str(tmp_path))
    published: dict[str, str] = {}

    def view_release(command: tuple[str, ...], *, cwd: str) -> str:
        """List the published assets of the repo gh finds in ROOT."""
        assert command == ("gh", "release", "view", "v1.0.0", "--json", "assets")
        assert cwd == str(tmp_path)
        assets = [{"name": name, "digest": sha} for name, sha in published.items()]
        return json.dumps({"assets": assets})

    monkeypatch.setattr(ingest.subprocess, "check_output", view_release)
    assert ingest.main(["--publish-parity"]) == 0
    assert run_cmd_calls == [
        (
            *("gh", "release", "upload", "v1.0.0"),
            *(f"site/static/{folder}/assets/{name}" for name in asset_names),
        )
        for folder in folders
    ]
    assert all("--clobber" not in command for command in run_cmd_calls)

    for asset_path in asset_paths:
        asset_path.write_bytes(b"corrupt")
    run_cmd_calls.clear()
    assert ingest.main(["--publish-parity"]) == 1
    assert not run_cmd_calls

    published |= dict.fromkeys(asset_names, f"sha256:{entry['sha256']}")
    run_cmd_calls.clear()
    assert ingest.main(["--publish-parity"]) == 0
    assert not run_cmd_calls

    published[entry["asset"]] = "sha256:conflict"
    assert ingest.main(["--publish-parity"]) == 1
    missing_gh = MagicMock(side_effect=FileNotFoundError("gh"))
    monkeypatch.setattr(ingest.subprocess, "check_output", missing_gh)
    assert ingest.main(["--publish-parity"]) == 1
    assert not run_cmd_calls


TODAY = dt.datetime.now(dt.UTC).date().isoformat()


@pytest.mark.parametrize(
    ("lifecycle", "dates", "expected", "expected_added"),
    [
        ("pending  # copied from the template", "", "active", TODAY),
        ("pending", "  benchmark_added:\n", "active", TODAY),
        ("pending", "  benchmark_added: '2026-01-02'\n", "active", TODAY),
        ("superseded", "  benchmark_added:\n", "superseded", None),
    ],
)
def test_activate_pending_only_flips_pending_lifecycle(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    lifecycle: str,
    dates: str,
    expected: str,
    expected_added: str | None,
) -> None:
    """Ingestion activates and dates pending submissions only, other keys untouched."""
    model = Model["mace_mpa_0"]
    yaml_path = tmp_path / "model.yml"
    yaml_path.write_text(
        f"model_key: x\ndates:\n{dates or '  paper_published: 2026-01-01\n'}"
        f"lifecycle: {lifecycle}\nnotes:\n  lifecycle: pending\n"
        "test_set_informed: []\n",
        encoding="utf-8",
    )
    # Evaluation may have cached a stale lifecycle.
    patch_model_metadata(
        monkeypatch, model, {"lifecycle": "pending"}, yaml_path=str(yaml_path)
    )
    monkeypatch.setattr(ingest, "SITE_FIG_DATA", str(tmp_path))
    payload = tmp_path / "figure.jsonl"
    payload.write_bytes(b"old")
    monkeypatch.setattr(
        ingest, "run_payload_refresh", lambda *_args: payload.write_bytes(b"new")
    )
    ingest.refresh_model_payloads(model, ingest.Checklist())
    assert payload.read_bytes() == b"new"
    assert model.metadata["lifecycle"] == expected
    assert model.metadata["dates"].get("benchmark_added") == expected_added
    assert model.metadata["notes"] == {"lifecycle": "pending"}  # nested key untouched
    assert model.metadata["test_set_informed"] == []  # a reviewed "none" stays


@pytest.mark.parametrize("raises", [True, False])
def test_failed_payloads_keep_pending(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, raises: bool
) -> None:
    """Restore the payloads, post-evaluation YAML and cached lifecycle on failure."""
    model = Model["mace_mpa_0"]
    tmp_path /= "site[1]"
    tmp_path.mkdir()
    monkeypatch.setattr(ingest, "SITE_FIG_DATA", str(tmp_path))
    payload = tmp_path / "figure.jsonl"
    payload.write_bytes(b"old")
    # the votes manifest lives outside the figure payloads
    monkeypatch.setattr(ingest, "ROOT", str(tmp_path))
    manifest = tmp_path / "site/src/lib/parity/symmetry-parity-manifest.json"
    manifest.parent.mkdir(parents=True)
    explorer = (tmp_path / "relaxation-transitions.json.gz", manifest)
    for old_file in explorer:
        old_file.write_bytes(b"old votes")
    path = tmp_path / "model.yml"
    original = b"lifecycle: pending # new\ndates: {}\nmetrics: {md: 42}\n"
    path.write_bytes(original)
    patch_model_metadata(monkeypatch, model, yaml_path=str(path))
    checks = ingest.Checklist()

    def fail_refresh(checks: ingest.Checklist, models: tuple[Model]) -> None:
        assert models == (model,)
        assert model.metadata["lifecycle"] == "active"
        assert model.metadata["dates"]["benchmark_added"] == TODAY
        payload.write_bytes(b"partial")
        for old_file in explorer:
            old_file.write_bytes(b"partial votes")
        if raises:
            raise OSError("payload failure")
        checks.fail("payload failure")

    monkeypatch.setattr(ingest, "run_payload_refresh", fail_refresh)
    if raises:
        with pytest.raises(OSError, match="payload failure"):
            ingest.refresh_model_payloads(model, checks)
    else:
        ingest.refresh_model_payloads(model, checks)
        assert checks.n_failed == 1
    assert path.read_bytes() == original
    assert payload.read_bytes() == b"old"
    assert [path.read_bytes() for path in explorer] == [b"old votes"] * 2
    assert model.metadata["lifecycle"] == "pending"


ARCHIVE_STEPS = [
    *("check", "convert", "evals", "figures"),
    *("archive", "payloads", "publish"),
]


@pytest.mark.parametrize(
    ("flags", "failure", "expected_calls"),
    [
        ([], None, ["check", "convert", "evals", "figures", "payloads"]),
        (["--check"], None, ["check", "check-convert", "score"]),
        # parity assets are published after the payload refresh that writes some
        (["--archive"], None, ARCHIVE_STEPS),
        # an invalid submission stops before evals that would only add noise
        ([], "check", ["check"]),
        (["--check"], "check", ["check"]),
        # a failed step prevents activation (payloads) and all later publication
        *(
            (["--archive"], step, ARCHIVE_STEPS[: ARCHIVE_STEPS.index(step) + 1])
            for step in ("evals", "figures", "archive", "payloads")
        ),
    ],
)
def test_main_stops_at_first_failed_step(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    flags: list[str],
    failure: str | None,
    expected_calls: list[str],
) -> None:
    """Steps run in order until one fails; --check only scores valid submissions."""
    calls: list[str] = []

    def step(name: str, checks: ingest.Checklist) -> None:
        calls.append(name)
        if name == failure:
            checks.fail(f"bad {name}")

    def prepare(_model: Model, *, check: bool) -> int:
        calls.append("check-convert" if check else "convert")
        return 42

    def run_steps(_title: str, steps: object, *args: object, **_kwargs: object) -> None:
        checks = args[-1]
        assert isinstance(checks, ingest.Checklist)
        step("evals" if steps == ingest.EVAL_STEPS else "figures", checks)

    monkeypatch.setattr(ingest.figshare, "load_figshare_token", lambda: "token")
    monkeypatch.setattr(ingest, "prepare_geometry", prepare)
    monkeypatch.setattr(ingest, "run_model_steps", run_steps)
    for name, func in {
        "check": "check_submission",
        "score": "score_in_memory",
        "archive": "run_archive",
        "payloads": "refresh_model_payloads",
        "publish": "publish_parity_assets",
    }.items():
        monkeypatch.setattr(ingest, func, lambda *args, name=name: step(name, args[-1]))
    assert ingest.main(["mace-mpa-0", *flags]) == (failure is not None)
    assert calls == expected_calls
    # the summary lists each failure, not just their count
    summary = capsys.readouterr().out.split("SUMMARY")[1]
    assert (f"Failed:  1\n    bad {failure}\n" in summary) is (failure is not None)


@pytest.mark.parametrize(
    ("key_path", "value", "failure"),
    [
        (("metrics", "md"), "see paper", "AttributeError: 'str' object has no"),
        (("metrics", "phonons", "kappa_103"), ["x"], "AttributeError: 'list' object"),
        (("license",), "MIT", "TypeError: string indices must be"),
    ],
)
def test_check_fails_schema_invalid_yaml(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    key_path: tuple[str, ...],
    value: object,
    failure: str,
) -> None:
    """A YAML that breaks the checklist itself is a failed check, not a crash."""
    section = Model["mace_mpa_0"].metadata
    for key in key_path[:-1]:
        section = section[key]
    monkeypatch.setitem(section, key_path[-1], value)
    monkeypatch.setattr(
        ingest, "score_in_memory", lambda *_args: pytest.fail("scored invalid YAML")
    )
    assert ingest.main(["mace-mpa-0", "--check"]) == 1
    assert failure in capsys.readouterr().out.split("SUMMARY")[1]


@pytest.mark.parametrize("case", ["indexed", "check", "convert"])
def test_score_in_memory(
    case: str,
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
    run_cmd_calls: list[tuple[str, ...]],
) -> None:
    """Geometry is verified or converted (installed only without --check), then
    --check scores each submitted task (geo-opt on a subset), recording errors.
    """
    from scripts.evals import geo_opt

    model = Model["mace_mpa_0"]

    def raise_malformed(_model: Model) -> dict[str, object]:
        raise TypeError("string indices must be integers")  # no check anticipates it

    # the real diatomics scorer flattens what the eval script would write
    eval_scores = {
        "metrics": {"H": {"force_mae": 1.0}, "He": {"force_mae": 2.0}},
        "run_metadata": {},
        "vib_freq_coverage": {"n_valid": 1, "n_eligible": 2},
    }
    monkeypatch.setattr(ingest.eval_diatomics, "score", lambda _model: eval_scores)
    scorers = {
        "discovery": lambda _model: {"F1": 0.123456, "missing": 0},
        "phonons": raise_malformed,
        "md": lambda _model: pytest.fail("scored a task without predictions"),
        "diatomics": ingest.score_diatomics,
        "geo_opt": ingest.score_geo_opt,
    }
    monkeypatch.setattr(ingest, "CHECK_SCORERS", scorers)
    url = "https://figshare.com/files/1"
    basename = "2026-07-01-geo-opt.jsonl.gz"
    structure = Structure(Lattice.cubic(3), ["Cu"], [[0, 0, 0]])
    row = dict(material_id="wbm-1-1", energy=0.1, structure=structure.as_dict())

    def ref(name: str) -> dict[str, str]:
        return dict(name=name, url=url, md5=file_digest(artifact_path(name), "md5"))

    name = f"{model.artifact_dir}/{basename}"
    source = artifact_cache / name
    # the file whose size, plus its index's, prepare_geometry reports
    expected = source if case == "indexed" else artifact_cache / "expected" / basename
    geo: dict[str, object]
    if case == "indexed":
        write_geo_opt_file(str(source), [row])
        geo = dict(format_version=2, index_file=ref(geo_index_path(name)))
    else:
        source.parent.mkdir(parents=True)
        source.write_bytes(gzip.compress(json.dumps(row).encode()))
        # scores of the original, which a conversion invalidates
        stale = dict(analysis_file=dict(name="stale.parquet", url=url, md5="a" * 32))
        geo = {"analysis_input_md5": "b" * 32, "rmsd_auc": 0.5}
        geo |= dict.fromkeys(("symprec=1e-2", "symprec=1e-5"), stale)
        ingest.compact_geo_opt_file(str(source), str(expected), source_url=url)
    geo["pred_file"] = ref(name)
    data = round_trip_yaml.load(Path(model.yaml_path))
    del data["metrics"]["md"]  # no predictions: skipped
    data["metrics"]["geo_opt"] = geo
    yaml_file = artifact_cache / "model.yml"

    def write_metadata() -> None:
        """Dump as UTF-8, which Windows doesn't default to."""
        with open(yaml_file, mode="w", encoding="utf-8") as file:
            round_trip_yaml.dump(data, file)

    write_metadata()
    patch_model_metadata(monkeypatch, model, yaml_path=str(yaml_file))
    original = yaml_file.read_bytes()

    def with_index(stream: Path) -> tuple[Path, Path]:
        return stream, Path(geo_index_path(str(stream)))

    size = ingest.prepare_geometry(model, check=case == "check")
    assert size == sum(path.stat().st_size for path in with_index(expected))
    conversion = source.parent / "indexed" / file_digest(str(source)) / basename
    if case == "convert":
        assert "metadata" not in vars(model)  # reloaded from the rewritten YAML
        streams = with_index(conversion)
        assert [path.read_bytes() for path in streams] == [
            path.read_bytes() for path in with_index(expected)
        ]
        installed: dict[str, object] = {}
        for key, stream in zip(("pred_file", "index_file"), streams, strict=True):
            rel_name = stream.relative_to(artifact_cache).as_posix()
            md5 = file_digest(str(stream), "md5")
            installed[key] = dict(name=rel_name, md5=md5, size=stream.stat().st_size)
        installed["format_version"] = 2  # last, as in every model YAML
        assert list(model.metrics["geo_opt"].items()) == list(installed.items())
        assert set(source.parent.iterdir()) == {source, source.parent / "indexed"}
    else:
        assert yaml_file.read_bytes() == original
    if case == "check":  # converted outside the artifact cache
        assert list(source.parent.iterdir()) == [source]
    structs = {"wbm-1-1": structure}
    refs = {
        prec: geo_opt.symmetry.analyze_symmetry(structs, symprec=prec, pbar=False)
        for prec in geo_opt.SYMPRECS
    }
    for frame in refs.values():
        frame["init_spg_num"] = frame.spg_num
    monkeypatch.setattr(geo_opt.wbm_symmetry, "load_reference", lambda: refs)
    monkeypatch.setattr(geo_opt, "load_dft_structs", lambda _ids: structs)
    checks = ingest.Checklist()
    ingest.score_in_memory(model, checks)
    assert msgs(checks, ingest.FAIL) == [
        "phonons scoring failed: TypeError: string indices must be integers"
    ]
    assert msgs(checks, ingest.PASS) == [
        "discovery scored: F1=0.1235, missing=0",
        "diatomics scored: curves=2, force_mae=1.5, vib_freq_fits=1/2",
        f"geo_opt scored: max_structures={ingest.GEO_OPT_CHECK_SIZE}",
    ]
    assert not run_cmd_calls
    assert not list(artifact_cache.rglob("*.parquet"))
    monkeypatch.setattr(geo_opt, "load_dft_structs", lambda _ids: {})
    checks = ingest.Checklist()
    ingest.score_in_memory(model, checks)
    failure = "geo_opt scoring failed: ValueError: No reference structure"
    assert any(msg.startswith(failure) for msg in msgs(checks, ingest.FAIL))
    if case != "convert":
        return
    converted = yaml_file.read_bytes()
    # a rerun verifies the registered conversion, a reconversion reuses its install
    for yaml_bytes in (converted, original):
        yaml_file.write_bytes(yaml_bytes)
        vars(model).pop("metadata", None)
        assert ingest.prepare_geometry(model, check=False) == size
        assert yaml_file.read_bytes() == converted
    conversion.write_bytes(b"tampered")
    yaml_file.write_bytes(original)
    vars(model).pop("metadata", None)
    with pytest.raises(ValueError, match=r"Stale conversion .+ of "):
        ingest.prepare_geometry(model, check=False)
    assert yaml_file.read_bytes() == original
    conversion.unlink()

    convert = ingest.compact_geo_opt_file

    def reregister(*args: str, **kwargs: str | None) -> dict[str, Any]:
        """Another run re-registers the submission while it converts."""
        data["metrics"]["geo_opt"]["pred_file"]["size"] = 1
        write_metadata()
        return convert(*args, **kwargs)

    monkeypatch.setattr(ingest, "compact_geo_opt_file", reregister)
    vars(model).pop("metadata", None)
    with pytest.raises(RuntimeError, match="geometry changed during conversion"):
        ingest.prepare_geometry(model, check=False)
    assert round_trip_yaml.load(yaml_file) == data

    # new submissions need the energies, to rescore them with other corrections
    monkeypatch.setattr(Model, "geo_opt_path", str(source))
    del row["energy"]
    source.write_bytes(gzip.compress(json.dumps(row).encode()))
    assert ingest.prepare_geometry(model, check=True)
    monkeypatch.setitem(model.metadata, "lifecycle", "pending")
    row["structure"] = {"properties": {"energy": 1.0}}  # is not where it belongs
    source.write_bytes(gzip.compress(json.dumps(row).encode()))
    with pytest.raises(ValueError, match=r"1 rows of .+ lack energy"):
        ingest.prepare_geometry(model, check=False)


@pytest.mark.usefixtures("no_artifact_reads")
@pytest.mark.parametrize(
    ("model_name", "task", "section", "expected"),
    [
        ("mace_mpa_0", "md", None, (ingest.FAIL, "md.pred_file) missing", True)),
        # diatomics used to be optional although CI requires it
        ("mace_mpa_0", "diatomics", None, (ingest.FAIL, "missing in", True)),
        (
            "mace_mpa_0",
            "md",
            {"status": "not_available", "reason": "NVT unstable"},
            (ingest.SKIP, "md.pred_file) not required: NVT unstable", False),
        ),
        # pending submissions can't waive a task without a reason
        (
            "mace_mpa_0",
            "md",
            {"status": "not_available"},
            (ingest.FAIL, "not_available requires a reason", False),
        ),
        # missing like CI sees it, but a TASK_BACKFILL gap
        ("mobius_oam", "md", "keep", (ingest.SKIP, "missing: known gap", True)),
    ],
)
def test_check_submission_requires_every_task(
    monkeypatch: pytest.MonkeyPatch,
    *,
    model_name: str,
    task: str,
    section: dict[str, str] | str | None,
    expected: tuple[str, str, bool],
) -> None:
    """Ingestion holds submissions to the every-task rule CI applies to active ones."""
    model = Model[model_name]
    if section is None:
        monkeypatch.delitem(model.metadata["metrics"], task)
    elif section != "keep":
        monkeypatch.setitem(model.metadata["metrics"], task, section)
    if isinstance(section, dict) and "reason" not in section:
        monkeypatch.setitem(model.metadata, "lifecycle", "pending")
    checks = ingest.Checklist()
    ingest.check_submission(model, checks)
    task_msgs = [
        (status, msg)
        for status, msg in checks.results
        if msg.startswith(f"{task} pred")
    ]
    assert len(task_msgs) == 1, task_msgs
    assert task_msgs[0][0] == expected[0]
    assert expected[1] in task_msgs[0][1]
    assert (task in ingest.missing_task_preds(model)) is expected[2]


PUBLIC_RULE = "code and weights must be public"


@pytest.mark.usefixtures("no_artifact_reads")
@pytest.mark.parametrize(
    ("lifecycle", "key", "value", "topic", "expected"),
    [
        ("pending", "repo", None, f"repo: {PUBLIC_RULE}", ingest.FAIL),
        ("active", "checkpoint_url", None, f"url: {PUBLIC_RULE}", ingest.FAIL),
        (
            "pending",
            "license",
            {"code": "MIT", "checkpoint": "unreleased"},
            f"license.checkpoint: {PUBLIC_RULE}",
            ingest.FAIL,
        ),
        ("deprecated", "checkpoint_url", None, PUBLIC_RULE, None),
        ("pending", "test_set_informed", None, PUBLIC_RULE, None),
        # submissions must answer test_set_informed, if only as []
        ("pending", "test_set_informed", None, "test_set_informed", ingest.FAIL),
        ("pending", "test_set_informed", [], "test_set_informed", ingest.PASS),
        ("pending", "test_set_informed", {}, "test_set_informed", ingest.FAIL),
        (
            "pending",
            "test_set_informed",
            [{"tasks": ["phonons"]}],
            "test_set_informed",
            ingest.PASS,
        ),
        # omission reads as "none" once reviewed
        ("active", "test_set_informed", None, "test_set_informed", None),
    ],
)
def test_submissions_meet_metadata_rules(
    monkeypatch: pytest.MonkeyPatch,
    *,
    lifecycle: str,
    key: str,
    value: object,
    topic: str,
    expected: str | None,
) -> None:
    """The checklist names what isn't public or answered about a submission."""
    model = Model["mace_mpa_0"]
    monkeypatch.setitem(model.metadata, "lifecycle", lifecycle)
    monkeypatch.setitem(model.metadata, key, value)
    checks = ingest.Checklist()
    ingest.check_submission(model, checks)
    statuses = [status for status, msg in checks.results if topic in msg]
    assert statuses == ([expected] if expected else [])


# local labels compare as their release: torch 2.10.0+cu126 satisfies ==2.10.0+cu128
# no run records the CUDA-only wheel: CPU runs rightly lack it
RUN_PINS = [
    *("mace-torch>=0.3.16", "torch==2.10.0+cu128", "ase==3.23.0"),
    "cuequivariance-ops-torch-cu12==0.6.1",
]
RUN_VERSIONS = {
    "python": "3.14.7",
    "torch": "2.10.0+cu126",
    "mace-torch": "0.3.16",
    "ase": "3.29.0",  # runner-provided: its YAML pin (3.23.0) is provenance only
    "numpy": "2.5.4",
}
# a model worker's environment is the YAML's alone: every pin applies, runner-provided
# packages (ase) included, and only Python stays provenance
WORKER_VERSIONS = {
    "python": "3.11.9",
    "torch": "2.10.0",
    "mace-torch": "0.3.16",
    "ase": "3.23.0",
}
ALL_PINS_ABSENT = "worker_versions lack YAML-pinned ['ase', 'mace-torch', 'torch']"


def run_info(versions: object, worker_versions: object = None) -> str:
    """Run-info JSON recording the runner's and optionally a worker's versions."""
    worker = {} if worker_versions is None else {"worker_versions": worker_versions}
    return json.dumps({"run_metadata": {"versions": versions} | worker})


@pytest.mark.parametrize(
    ("model_name", "diatomics_versions", "discovery_versions", "errors"),
    [
        # runner-provided packages may differ across tasks, CUDA builds of one
        # release too
        (
            "mace_mpa_0",
            RUN_VERSIONS | {"numpy": "2.5.5", "torch": "2.10.0+cu128"},
            RUN_VERSIONS,
            [],
        ),
        (
            "mace_mpa_0",
            RUN_VERSIONS | {"mace-torch": "0.3.17.dev3+g1a2b3c4.d20261201"},
            RUN_VERSIONS | {"mace-torch": "0.3.17.dev3+g1a2b3c4.d20261201"},
            ["mace-torch 0.3.17.dev3+g1a2b3c4.d20261201 is a dirty build"] * 2,
        ),
        (
            "mace_mpa_0",
            RUN_VERSIONS | {"Mace_Torch": "1.2"},
            None,
            ["duplicate versions for mace-torch"],
        ),
        (  # versioneer marks them .dirty; runner-provided packages are checked too
            "mace_mpa_0",
            RUN_VERSIONS | {"ase": "3.29.0+2.g1a2b3c4.dirty"},
            RUN_VERSIONS,
            ["ase 3.29.0+2.g1a2b3c4.dirty is a dirty build"],
        ),
        (
            "mace_mpa_0",
            RUN_VERSIONS | {"torch": "2.9.1"},
            RUN_VERSIONS | {"torch": "2.9.1"},
            ["torch 2.9.1 violates YAML pin torch==2.10.0"] * 2,
        ),
        (
            "mace_mpa_0",
            RUN_VERSIONS | {"mace-torch": "0.3.17"},
            RUN_VERSIONS,
            ["mace-torch differs across tasks"],
        ),
        # Python is provenance only: tasks may run on the contributor's and on the
        # shared runners' Python
        ("mace_mpa_0", RUN_VERSIONS | {"python": "3.12.13"}, RUN_VERSIONS, []),
        (  # a run-info that omits the model's own packages proves nothing about them
            "mace_mpa_0",
            {"python": "3.14.7", "numpy": "2.5.4", "ase": "3.29.0"},
            RUN_VERSIONS,
            ["diatomics.pred_file versions lack YAML-pinned ['mace-torch', 'torch']"],
        ),
        (
            "mace_mpa_0",
            {},
            RUN_VERSIONS,
            ["diatomics.pred_file records no package versions"],
        ),
        (
            "mace_mpa_0",
            "{",
            RUN_VERSIONS,
            ["diatomics.pred_file unreadable: JSONDecodeError"],
        ),
        (
            "mace_mpa_0",
            run_info(["torch"]),
            RUN_VERSIONS,
            ["diatomics.pred_file records no package versions"],
        ),
        (
            "mace_mpa_0",
            run_info({"torch": 2.1}),
            RUN_VERSIONS,
            ["diatomics.pred_file has non-string versions for ['torch']"],
        ),
        (
            "mace_mpa_0",
            run_info({"torch": "2.10.0"}, ["ase"]),
            RUN_VERSIONS,
            ["diatomics.pred_file has non-mapping worker_versions"],
        ),
        # worker models: the runner's own versions (ase 3.29.0) aren't held to pins
        ("m3gnet", run_info(RUN_VERSIONS, WORKER_VERSIONS), None, []),
        (
            "m3gnet",
            run_info(RUN_VERSIONS, WORKER_VERSIONS | {"ase": "3.22.1"}),
            None,
            ["ase 3.22.1 violates YAML pin ase==3.23.0"],
        ),
        ("m3gnet", run_info(RUN_VERSIONS), None, [ALL_PINS_ABSENT]),
        (  # worker Python is provenance only too, so it may differ across tasks
            "m3gnet",
            run_info(RUN_VERSIONS, WORKER_VERSIONS),
            run_info(RUN_VERSIONS, WORKER_VERSIONS | {"python": "3.12.1"}),
            [],
        ),
        *(  # paths are private, URLs and units aren't paths
            (
                "mace_mpa_0",
                json.dumps(
                    {"run_metadata": {"versions": RUN_VERSIONS, "dataset_path": path}}
                ),
                RUN_VERSIONS,
                [f"diatomics.pred_file has local paths, keep only file names: {found}"]
                if found
                else [],
            )
            for path, found in (
                ("/home/me/data/wbm.zip", ["/home/me/data/wbm.zip"]),
                ("warning:\n/home/me/wbm.zip:3", ["/home/me/wbm.zip"]),
                ("mace @ file:///home/me/mace", ["/home/me/mace"]),
                ("no /Users/Jo Doe/Box (Lab)/a.py", ["/Users/Jo Doe/Box (Lab)/a.py"]),
                (r"C:\Jane Doe\wbm.zip 1", [r"C:\\Jane Doe\\wbm.zip"]),
                ("C:/Users/me/wbm.zip", ["C:/Users/me/wbm.zip"]),
                ("wbm.zip https://figshare.com/files/1 s3://data/a/b 1 / eV/A", []),
            )
        ),
        ("mace_mpa_0", None, None, []),  # no run-info files: skipped
    ],
)
def test_check_run_provenance(
    monkeypatch: pytest.MonkeyPatch,
    artifact_cache: Path,
    *,
    model_name: str,
    diatomics_versions: dict[str, str] | str | None,
    discovery_versions: dict[str, str] | str | None,
    errors: list[str],
) -> None:
    """Run versions must be clean, satisfy all YAML pins and agree across tasks."""
    model = Model[model_name]
    metrics: dict[str, object] = {}
    for task, versions, ref_key, ext in (
        ("diatomics", diatomics_versions, "pred_file", "diatomics.json.gz"),
        ("discovery", discovery_versions, "run_info_file", "discovery-run-info.json"),
    ):
        if versions is None:
            continue
        name = f"{model.artifact_dir}/2026-12-01-{ext}"
        path = artifact_cache / name
        path.parent.mkdir(parents=True, exist_ok=True)
        # a str is the file's raw (corrupt) content
        raw = (versions if isinstance(versions, str) else run_info(versions)).encode()
        path.write_bytes(gzip.compress(raw) if ext.endswith(".gz") else raw)
        metrics[task] = {ref_key: {"name": name}}
    monkeypatch.setitem(model.metadata, "metrics", metrics)
    monkeypatch.setitem(model.metadata["environment"], "dependencies", RUN_PINS)
    checks = ingest.Checklist()
    ingest.check_run_provenance(model, checks)
    failures = msgs(checks, ingest.FAIL)
    assert len(failures) == len(errors), failures
    for error in errors:
        assert any(error in failure for failure in failures), (error, failures)
    if not errors:
        (status, msg), *_ = checks.results
        n_files = (diatomics_versions is not None) + (discovery_versions is not None)
        assert (status, msg.split(": ")[1]) == (
            (ingest.PASS, f"{n_files} run-info files match the YAML environment")
            if n_files
            else (ingest.SKIP, "no run-info files to check")
        )


@pytest.mark.parametrize("task", ["discovery", "phonons.kappa_103"])
def test_missing_run_info(monkeypatch: pytest.MonkeyPatch, task: str) -> None:
    """A prediction alone supplies no package versions for these tasks."""
    model = Model["mace_mpa_0"]
    section = {"pred_file": URL_REF}
    metrics = (
        {"discovery": section}
        if task == "discovery"
        else {"phonons": {"kappa_103": section}}
    )
    monkeypatch.setitem(model.metadata, "metrics", metrics)
    checks = ingest.Checklist()
    ingest.check_run_provenance(model, checks)
    assert any(
        f"{task}.run_info_file required" in msg for msg in msgs(checks, ingest.FAIL)
    )


@pytest.mark.parametrize(
    ("pins", "message"),
    [
        (["Mace_Torch==1.0", "mace-torch>=0.9"], "duplicate dependency mace-torch"),
        (["mace-torch>=0.9", "Mace.Torch==1.0"], "duplicate dependency mace-torch"),
        (["torch>=2.5.1+cu126"], "unparsable environment.dependencies pin"),
    ],
)
def test_invalid_dependency_pins(
    monkeypatch: pytest.MonkeyPatch, pins: list[str], message: str
) -> None:
    """Reject duplicate package aliases in either order and report invalid pins."""
    model = Model["mace_mpa_0"]
    monkeypatch.setitem(model.metadata["environment"], "dependencies", pins)
    checks = ingest.Checklist()
    ingest.check_run_provenance(model, checks)
    [failure] = msgs(checks, ingest.FAIL)
    assert f"Run provenance: {message}" in failure
    if len(pins) == 1:
        assert pins[0] in failure


def valid_sidecar_record() -> dict[str, Any]:
    """Build a compact FC2 and thermal curves for a two-cell supercell."""
    record = make_harmonic_record()
    record["mesh"] = {
        "numbers": [3, 1, 1],
        "q_points": [[0, 0, 0], [1 / 3, 0, 0]],
        "weights": [1, 2],
    }
    record["fc2"] = {
        "unitcell": {
            "symbols": ["Na", "Cl"],
            "cell": np.eye(3),
            "masses": [22.99, 35.45],
            "scaled_positions": [[0, 0, 0], [0.5, 0.5, 0.5]],
        },
        "primitive_matrix": np.eye(3),
        "nac_params": None,
        "symprec": 1e-5,
        "frequency_factor": 15.63,
        "supercell_matrix": np.diag([2, 1, 1]),
        "force_constants": np.zeros((2, 4, 3, 3)),
    }
    thermal = record["thermal_properties"]
    thermal["n_modes"] = 18  # 3 q-points, 2 atoms, 3 directions
    thermal["temperatures"] = np.arange(0, 1001, 10)
    for field in ("free_energy", "entropy", "heat_capacity"):
        thermal[field] = np.zeros(101)
    return record


@pytest.mark.parametrize(
    ("section", "key", "value", "message"),
    [
        ("thermal_properties", "n_modes", 0.1, "mode counts"),
        ("thermal_properties", "n_modes", 36, "mode counts"),
        ("mesh", "numbers", [2, 1, 1], "mode counts"),
        ("mesh", "weights", [1, 1], "mode counts"),
        ("mesh", "weights", [0, 3], "mode counts"),
        ("mesh", "weights", [3], "mode counts"),
        ("fc2", "primitive_matrix", np.zeros((3, 3)), "reconstruction settings"),
        ("fc2", "frequency_factor", 0, "reconstruction settings"),
        ("primitive", "symbols", "Na", "invalid primitive symbols"),
        ("thermal_properties", "n_modes_excluded", False, "mode counts"),
        ("fc2", "force_constants", np.zeros((2, 1, 3, 3)), "finite force_constants"),
        ("fc2", "force_constants", np.zeros((2, 2, 3, 3)), "finite force_constants"),
        ("fc2", "supercell_matrix", np.diag([1, 0, 1]), "invalid supercell size"),
    ],
)
def test_harmonic_dimensions(
    section: str, key: str, value: object, message: str
) -> None:
    """Check compact FC2 against the actual supercell even when bands failed."""
    record = valid_sidecar_record()
    del record["band_path"]
    record["errors"]["band_path"] = {"message": "failed"}
    ingest.validate_harmonic_records([record])
    record[section][key] = value
    with pytest.raises(ValueError, match=message):
        ingest.validate_harmonic_records([record])


SIDECAR_NAME = (
    f"{Model['mace_mpa_0'].artifact_dir}/2026-01-02-phonons-kappa-103-phonons.json.gz"
)
URL_REF = {"name": SIDECAR_NAME, "url": "https://example.com/x"}


@pytest.mark.usefixtures("no_artifact_reads")
def test_check_submission_survives_malformed_artifacts(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Any exception from reading a contributor file is a failed check, not a crash."""
    model = Model["mace_mpa_0"]
    monkeypatch.setitem(model.metadata, "lifecycle", "pending")

    def corrupt(*_args: object) -> None:
        raise zlib.error("invalid block type")  # neither an OSError nor a ValueError

    monkeypatch.setattr(ingest, "cost_provenance_problems", corrupt)
    monkeypatch.setattr(ingest, "check_run_provenance", corrupt)
    checks = ingest.Checklist()
    ingest.check_submission(model, checks)
    failures = msgs(checks, ingest.FAIL)
    for label in ("Cost provenance: unreadable artifact", "Run provenance"):
        assert f"{label}: error: invalid block type" in failures
    # later checks still ran
    assert any("uses shared runner" in msg for msg in msgs(checks, ingest.PASS))


@pytest.mark.parametrize(
    ("lifecycle", "refs", "sidecar", "expected"),
    [
        ("active", {"phonon_file": URL_REF}, [], ("ok", "found in YAML", False)),
        ("active", {}, [], ("fail", "required in", False)),
        # records override a valid v4 one (thermal curves, standard units), None
        # drops a key
        ("pending", {"phonon_file": URL_REF}, [{}, {}], ("ok", "v4 (2)", True)),
        *(
            (
                "pending",
                {"phonon_file": URL_REF},
                [{}, override],
                ("fail", message, True),
            )
            for override, message in (
                ({"material_id": "mp-0"}, "unique, nonempty material IDs"),
                ({"thermal_properties": {}}, "lack thermal_properties"),
                ({"thermal_properties": {"temperatures": [0]}}, "invalid thermal grid"),
                ({"fc2": {"force_constants": []}}, "finite supercell_matrix"),
                ({"band_path": "invalid"}, "no band-path segments"),
                ({"band_path": None}, "missing band_path"),
                ({"schema_version": 3}, "schema {3, 4}"),
                (
                    {"thermal_properties": None},
                    "1 of 2 records lack thermal_properties",
                ),
            )
        ),
        (
            "pending",
            {"harmonic": {"phonon_file": {"name": SIDECAR_NAME}}},  # on disk
            [{}, {}],
            ("ok", "v4 (2)", True),
        ),
        *(
            ("pending", {"phonon_file": URL_REF}, sidecar, ("fail", message, True))
            for sidecar, message in (
                (
                    [{"units": {"mesh.frequencies": "cm^-1"}}, {}],
                    "1 of 2 records lack HARMONIC_UNITS",
                ),
                (b"not gzip", "BadGzipFile"),
                # gzip header, then an invalid deflate block: zlib.error, not an OSError
                (
                    b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff" + b"\xff" * 16,
                    "unreadable: error: Error -3",
                ),
                ({"mp-0": 3}, "not a JSON"),
            )
        ),
    ],
)
def test_kappa_requires_v4_harmonic_sidecar(
    monkeypatch: pytest.MonkeyPatch,
    artifact_cache: Path,
    *,
    lifecycle: str,
    refs: dict[str, object],
    sidecar: list[dict[str, object]] | dict[str, int] | bytes,
    expected: tuple[str, str, bool],
) -> None:
    """Kappa needs a phonon_file; pending sidecars need v4, thermal curves and units."""
    model = Model["mace_mpa_0"]
    monkeypatch.setitem(model.metadata, "lifecycle", lifecycle)
    kappa_103 = model.metadata["metrics"]["phonons"]["kappa_103"]
    for key in ("phonon_file", "force_file", "harmonic"):
        monkeypatch.delitem(kappa_103, key, raising=False)
    for key, ref in refs.items():
        monkeypatch.setitem(kappa_103, key, ref)
    sidecar_path = artifact_cache / SIDECAR_NAME
    sidecar_path.parent.mkdir(parents=True)
    if isinstance(sidecar, bytes):  # written as is
        sidecar_path.write_bytes(sidecar)
    else:
        valid = valid_sidecar_record()
        if isinstance(sidecar, list):  # a dict is written as is
            sidecar = [
                {
                    key: val
                    for key, val in (
                        valid | {"material_id": f"mp-{idx}"} | entry
                    ).items()
                    if val is not None
                }
                for idx, entry in enumerate(sidecar)
            ]
        with gzip.open(sidecar_path, mode="wt", encoding="utf-8") as file:
            json.dump(json_ready(sidecar), file)
    # the real resolver must find the sidecar in the artifact cache (no download)
    reads: list[str | None] = []
    resolve_sidecar = Model.kappa_103_phonon_path.fget
    monkeypatch.setattr(
        Model,
        "kappa_103_phonon_path",
        property(lambda self: reads.append(resolve_sidecar(self)) or reads[-1]),
    )
    # these read run-info files, which a pending submission would download from Figshare
    for name in ("run_provenance", "phonon_displacement"):
        monkeypatch.setattr(ingest, f"check_{name}", lambda *_args: None)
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


@pytest.mark.usefixtures("no_artifact_reads")
@pytest.mark.parametrize(
    ("lifecycle", "broken", "expected"),
    [
        ("pending", None, None),
        ("active", "md.rollout_file", None),  # older models lack some
        ("merged", "md.rollout_file", "md.rollout_file missing or of the wrong type"),
        ("pending", "no MD", None),
        *(
            ("pending", path, f"{path} missing or of the wrong type")
            for path in ingest.RAW_FILES
        ),
        ("pending", "wrong type", "md.rollout_file missing or of the wrong type"),
        ("pending", "mp-2", "'mp-2' not in"),
        ("pending", "fc2", "no FC2 forces for mp-2"),
        ("pending", "fc3", "no FC3 forces for mp-1"),
        ("pending", "harmonic", "no harmonic phonons for ['mp-2']"),
        ("pending", "other model's CSV", "no ['metrics CSV']"),
        ("pending", "cut off", "unreadable bulkAg_600K_Kapil-nvt-mace_mpa_0.extxyz"),
        *(
            ("pending", name, f"no ['{name}']")
            for name in (
                "bulkAg_600K_Kapil-nvt-mace_mpa_0.extxyz.mdz",
                "bulkAg_600K_Kapil-nvt-mace_mpa_0-run-info.json",
                "metrics CSV",
            )
        ),
    ],
)
def test_submissions_need_raw_files(
    monkeypatch: pytest.MonkeyPatch,
    artifact_cache: Path,
    lifecycle: str,
    broken: str | None,
    expected: str | None,
) -> None:
    """Submissions come with the force sets of all materials that have phonons, the
    harmonic phonons and all MD trajectories.
    """
    monkeypatch.setattr(ingest, "check_raw_files", check_raw_files)
    model = Model["mace_mpa_0"]
    metrics = model.metadata["metrics"]
    if lifecycle == "merged":  # the rule outlives the pending state
        monkeypatch.setitem(
            model.metadata["dates"], "benchmark_added", ingest.RAW_FILES_SINCE
        )
        lifecycle = "active"
    monkeypatch.setitem(model.metadata, "lifecycle", lifecycle)
    monkeypatch.delitem(metrics["phonons"]["kappa_103"], "harmonic", raising=False)
    folder = artifact_cache / model.artifact_dir
    folder.mkdir(parents=True)
    names = {
        path: artifact_filename("2026-01-02", role)
        for path, role in (
            *ingest.RAW_FILES.items(),
            ("phonons.kappa_103.pred_file", "phonons_kappa_103"),
        )
    }
    if broken == "wrong type":
        names["md.rollout_file"] = artifact_filename("2026-01-02", "md_metrics")
    for path, name in names.items():
        section = metrics["md"] if "md" in path else metrics["phonons"]["kappa_103"]
        ref = {"name": f"{model.artifact_dir}/{name}"}
        monkeypatch.setitem(
            section, path.rsplit(".", 1)[1], None if path == broken else ref
        )

    if broken == "no MD":
        status = {"status": "not_available", "reason": "too slow"}
        monkeypatch.setitem(metrics, "md", status)

    # mp-2 has imaginary modes, so no FC3 forces, and mp-3 no phonons
    kappa = {"mp-1": np.eye(3), "mp-2": None, "mp-3": None}
    rows = [
        {"material_id": mat_id, "kappa_tot_rta": val, "ph_freqs": [[1.0]]}
        for mat_id, val in kappa.items()
    ]
    del rows[2]["ph_freqs"]
    with gzip.open(folder / names["phonons.kappa_103.pred_file"], "wt") as file:
        json.dump(json_ready(rows), file)
    shards = {mat_id: f"{artifact_cache}/{mat_id}.h5" for mat_id in ("mp-1", "mp-2")}
    for mat_id, shard in shards.items():
        missing = ["fc3"] if mat_id == "mp-2" or broken == "fc3" else []
        if mat_id == "mp-2" and broken == "fc2":
            missing.append("fc2")
        no_forces = {f"{order}_forces": None for order in missing}
        write_force_set_file(shard, make_force_set(1) | no_forces)
    harmonic = [{"material_id": mat_id} for mat_id in shards]
    phonon_path = folder / names["phonons.kappa_103.phonon_file"]
    with gzip.open(phonon_path, "wt") as file:
        json.dump(harmonic[:1] if broken == "harmonic" else harmonic, file)
    shards.pop(broken, None)
    merge_force_set_files(
        f"{folder}/{names['phonons.kappa_103.force_file']}", list(shards.items())
    )
    members = [
        f"{system}-nvt-{model.name}{suffix}"
        for system in REFERENCE_THERMOSTATS
        for suffix in (".extxyz.mdz", "-run-info.json")
    ]
    if broken != "metrics CSV":
        owner = "orb_v3" if broken == "other model's CSV" else model.name
        members.append(f"2026-01-02-{owner}-md-metrics.csv.gz")
    with tarfile.open(folder / names["md.rollout_file"], "w") as tar:
        for name in members:
            content = PACKED_ROLLOUT if name.endswith(".mdz") else b"{}"
            if name == broken:
                content = b""  # empty members don't count
            elif broken == "cut off" and name.startswith("bulkAg"):
                content = content[:-1]
            info = tarfile.TarInfo(name)
            info.size = len(content)
            tar.addfile(info, io.BytesIO(content))

    checks = ingest.Checklist()
    ingest.check_submission(model, checks)
    failures = [msg for msg in msgs(checks, ingest.FAIL) if "test_set" not in msg]
    assert len(failures) == (expected is not None), failures
    assert (expected or "") in "".join(failures)


NO_REF, NOT_CACHED = "no run_info_file", "not cached"


@pytest.mark.parametrize(
    ("lifecycle", "run_info", "expected"),
    [
        # shared-runner settings, flat run_metadata and author-script top level
        ("active", {"run_metadata": {"settings": {"dx": 0.03}}}, ("ok", "0.03 Å")),
        ("active", {"run_metadata": {"dx": 0.03}}, ("ok", "0.03 Å")),
        ("pending", {"dx": 0.03}, ("ok", "records the YAML's 0.03 Å")),
        ("active", {"dx": 0.01}, ("fail", "ran at 0.01 Å, YAML pins 0.03 Å")),
        # conflicting layouts: settings beat flat run_metadata, which beats top level
        (
            "active",
            {"run_metadata": {"settings": {"dx": 0.03}, "dx": 0.01}, "dx": 0.01},
            ("ok", "0.03 Å"),
        ),
        ("active", {"run_metadata": {"dx": 0.03}, "dx": 0.01}, ("ok", "0.03 Å")),
        ("active", {"run_metadata": {}}, ("skip", "records no displacement_distance")),
        ("active", NOT_CACHED, ("skip", "not in the cache dir")),
        ("active", NO_REF, ("skip", "kappa_103 has no run_info_file")),
        # a pending submission's run-info must resolve (download), never skip
        ("pending", {}, ("fail", "records no displacement_distance")),
        ("pending", NOT_CACHED, (FileNotFoundError, "no URL to fetch it")),
    ],
)
def test_check_phonon_displacement(
    monkeypatch: pytest.MonkeyPatch,
    artifact_cache: Path,
    lifecycle: str,
    run_info: dict[str, object] | str,
    expected: tuple[str | type[Exception], str],
) -> None:
    """Kappa prediction run-info must record the YAML's displacement_distance."""
    model = Model["mace_mpa_0"]
    monkeypatch.setitem(model.metadata, "lifecycle", lifecycle)
    kappa_103 = model.metadata["metrics"]["phonons"]["kappa_103"]
    monkeypatch.delitem(kappa_103, "run_info_file", raising=False)
    name = f"{model.artifact_dir}/2026-01-01-phonons-kappa-103-run-info.json"
    if run_info != NO_REF:
        monkeypatch.setitem(kappa_103, "run_info_file", {"name": name})
    if isinstance(run_info, dict):
        path = artifact_cache / name
        path.parent.mkdir(parents=True)
        content = json.dumps(run_info).replace('"dx"', '"displacement_distance"')
        path.write_text(content, encoding="utf-8")
    checks = ingest.Checklist()
    want_state, want_msg = expected
    if isinstance(want_state, type):
        with pytest.raises(want_state, match=want_msg):
            ingest.check_phonon_displacement(model, checks)
        return
    ingest.check_phonon_displacement(model, checks)
    status = {"ok": ingest.PASS, "fail": ingest.FAIL, "skip": ingest.SKIP}
    [(state, msg)] = checks.results
    assert state == status[want_state], msg
    assert msg.startswith("Phonon displacement: "), msg
    assert want_msg in msg, msg
