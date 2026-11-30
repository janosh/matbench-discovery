"""Model-submission ingestion pipeline.

The checklist reads the model YAML through the Model enum's metadata API instead of
grep/sed, making it testable (tests/scripts/test_ingest_model.py) and robust to YAML
formatting.

Usage (works from any directory; subprocesses run from the repo root):
    uv run --with-editable . scripts/ingest_model.py <model>  # checks+evals+payloads
    uv run --with-editable . scripts/ingest_model.py <model> --archive  # + uploads
    uv run --with-editable . scripts/ingest_model.py --payloads-only --full-roster
    uv run --with-editable . scripts/ingest_model.py <models...> --payloads-only

Off Linux the shared-runner dry runs need Docker (e.g. colima), see on_linux.

Ingesting a model PR: after review run `<model> --archive` and push the result onto the
PR as one commit. It validates the submission, runs all evals, archives the prediction
files to the project's Figshare articles (rewriting the YAML URLs), publishes the
parity assets to the GitHub release, regenerates every site payload and sets
`lifecycle: active`. `--archive` needs a Figshare token in `$FIGSHARE_TOKEN` or a
`figshare_token=` line in site/.env; `--publish-parity` needs `gh` with release write
access.

Regenerate and commit payloads in any PR that changes their format or the roster:
- tests/site/test_fig_payloads.py fails on roster drift: `<model> --payloads-only` after
  adding or updating an active model, `--payloads-only --full-roster` after removing,
  aborting, deprecating or superseding one.
- Payloads hash the Python sources that computed them (ignoring comments, docstrings
  and formatting), so editing such a source also needs `--payloads-only --full-roster`.
- Parity assets live on the GitHub release: run
  site/scripts/generate-{energy,kappa}-parity-assets.py, then `--publish-parity`, and
  commit both manifests.
- Data-page payloads come from scripts/export_data_fig_payloads.py instead.
"""

import argparse
import gzip
import hashlib
import itertools
import json
import os
import platform
import shlex
import shutil
import subprocess
import sys
from collections import Counter
from collections.abc import Sequence
from functools import partialmethod

from matbench_discovery import DEFAULT_CACHE_DIR, ROOT, repo_relative_path
from matbench_discovery.calculators import CALCULATORS
from matbench_discovery.data import (
    file_ref_name,
    file_ref_url,
    iter_file_refs,
    kappa_sidecar_key,
    kappa_sidecar_section,
    make_file_ref,
    round_trip_yaml,
    task_coverage,
    update_yaml_file,
    validate_artifact_path,
)
from matbench_discovery.discovery import ARCHIVED_DISCOVERY_MODELS, RelaxationSettings
from matbench_discovery.enums import Model
from matbench_discovery.hpc import cost_provenance_problems
from matbench_discovery.phonons import force_sets
from matbench_discovery.phonons.harmonic import HARMONIC_SCHEMA_VERSION
from matbench_discovery.phonons.pipeline import (
    KappaSettings,
    phonon_artifact_from_force_sets,
)
from matbench_discovery.remote import figshare

LINUX_IMAGE = "python:3.14-trixie"  # has gcc for source builds


def on_linux(command: Sequence[str], *, amd64: bool) -> list[str]:
    """The command as is on Linux, else in LINUX_IMAGE (model stacks ship Linux wheels
    only) with the checkout, data cache and Hugging Face login at their host paths.
    Native arch unless amd64 (x86-only project locks; QEMU lacks AVX for x86 jaxlib),
    always explicit since a tag may hold an image pulled for the other arch.
    """
    if sys.platform == "linux":
        return list(command)
    hf_home = os.getenv("HF_HOME", os.path.expanduser("~/.cache/huggingface"))
    volumes = (
        *(f"{path}:{path}" for path in (ROOT, DEFAULT_CACHE_DIR)),
        f"{hf_home}:/root/.cache/huggingface",
        "mbd-linux-cache:/root/.cache",  # uv and pip caches
    )
    native = "arm64" if platform.machine().lower() in ("arm64", "aarch64") else "amd64"
    install = 'pip install -q --root-user-action=ignore uv cmake && exec "$@"'
    return [
        *(
            "docker",
            "run",
            "--rm",
            "--init",
            "--platform",
            f"linux/{'amd64' if amd64 else native}",
        ),
        *(arg for volume in volumes for arg in ("--volume", volume)),
        *("--workdir", ROOT, "--env", f"MBD_CACHE_DIR={DEFAULT_CACHE_DIR}"),
        *("--env", "HF_TOKEN", "--env", "HUGGING_FACE_HUB_TOKEN"),  # by name: off argv
        *(LINUX_IMAGE, "sh", "-c", install, "sh", *command),
    ]


PASS, FAIL, SKIP = "✓", "✗", "○"
# task_coverage statuses that mean the task has results worth checking artifacts for
COVERED_STATUSES = frozenset({"complete", "partial"})
# kappa runs from before harmonic sidecars that stored no force sets to derive one from;
# a run_kappa.py --harmonic-only rerun would add theirs
SIDECAR_EXEMPT_MODELS = frozenset(
    {"alignn-ff-mptrj", "equiformer-v3-mp", "equiformer-v3-oam", "prophet-oame-mbd"}
)
# each entry is the `uv run` argument string for one payload script
PAYLOAD_SCRIPTS = (
    "scripts/model_figs/roc_curves_models.py",
    "scripts/model_figs/hull_dist_box_plot.py",
    "scripts/model_figs/cumulative_metrics.py",
    "scripts/model_figs/rolling_hull_dist_mae_models.py",
    "scripts/model_figs/tiles_hist_classified_stable_models.py",
    "scripts/model_figs/single_model_per_element_errors.py",
    "scripts/model_figs/kappa_103_analysis.py",
    "scripts/evals/geo_opt.py",
)
# (label, skipped for energy-only models, fatal on failure, `uv run` args).
EVAL_STEPS = (
    ("Discovery metrics", False, True, "scripts/evals/discovery.py"),
    ("Kappa metrics", True, True, "scripts/evals/kappa.py"),
    ("Geo-opt analysis", True, True, "scripts/analyze_geo_opt.py"),
    ("Diatomic metrics", True, False, "scripts/evals/diatomic_metrics.py"),
)
FIG_STEPS = (
    (
        "Energy parity assets",
        False,
        True,
        "site/scripts/generate-energy-parity-assets.py",
    ),
    (
        "Kappa parity assets",
        True,
        True,
        "site/scripts/generate-kappa-parity-assets.py",
    ),
)


class Checklist:
    """Collects pass/fail/skip results and renders a summary."""

    def __init__(self) -> None:
        """Start with no recorded results."""
        self.results: list[tuple[str, str]] = []

    def record(self, status: str, msg: str) -> None:
        """Append a (status, message) result and print it to the console."""
        self.results.append((status, msg))
        suffix = " (skipped/optional)" if status == SKIP else ""
        print(f"  {status} {msg}{suffix}")

    ok = partialmethod(record, PASS)
    fail = partialmethod(record, FAIL)
    skip = partialmethod(record, SKIP)

    @property
    def n_failed(self) -> int:
        """Number of recorded results with FAIL status."""
        return sum(status == FAIL for status, _ in self.results)

    def summary(self) -> str:
        """Render the passed/failed/skipped counts as a multi-line summary string."""
        counts = Counter(status for status, _ in self.results)
        return (
            f"  {PASS} Passed:  {counts[PASS]}\n"
            f"  {FAIL} Failed:  {counts[FAIL]}\n"
            f"  {SKIP} Skipped: {counts[SKIP]}"
        )


def banner(text: str) -> None:
    """Print text between two horizontal rules to delimit a pipeline stage."""
    print(f"\n{'━' * 78}\n{text}\n{'━' * 78}")


def run_cmd(*cmd: str) -> bool:
    """Run a command from ROOT, streaming output; return True on zero exit."""
    print(f">> {' '.join(cmd)}")
    return subprocess.run(cmd, check=False, cwd=ROOT).returncode == 0


def uv_run_args(args: str) -> tuple[str, ...]:
    """``uv run`` args running a shell-quoted command against the editable project."""
    return ("uv", "run", "--with-editable", ".", *shlex.split(args))


def sidecar_on_hand(ref: object) -> bool:
    """Whether a phonon_file ref points at a sidecar: archived (URL) or on disk. A
    name-only ref whose file is gone (e.g. derived on another machine) does not.
    """
    name = file_ref_name(ref)
    return bool(file_ref_url(ref) or (name and os.path.isfile(f"{ROOT}/{name}")))


def materials_needing_sidecar(model: Model) -> set[str]:
    """Materials of a kappa run that need a sidecar record: those that reached FC2
    (has_imag_ph_modes set) minus the run's recorded harmonic failures.
    """
    import pandas as pd

    if (preds_path := model.kappa_103_path) is None:  # narrows the type
        raise ValueError("kappa_103 has no pred_file")
    preds = pd.read_json(preds_path).set_index("material_id")
    phonon_errors = preds.get("phonon_errors", pd.Series(dtype=object))
    harmonic_failed = {
        material_id
        for material_id, errors in phonon_errors.items()
        if isinstance(errors, dict) and "harmonic" in errors
    }
    reached_fc2 = preds.index[preds["has_imag_ph_modes"].notna()]
    return set(map(str, reached_fc2)) - harmonic_failed


def check_harmonic_sidecar(model: Model, checks: Checklist) -> None:
    """Require a schema-v3 harmonic sidecar (FC2 for new phonon metrics without
    rerunning the model, band modes for the site): shipped as ``phonon_file`` or
    derived from ``force_file`` by derive_harmonic_sidecar. Of the active models only
    SIDECAR_EXEMPT_MODELS may lack both. A pending submission's sidecar (downloaded
    if archived) must cover materials_needing_sidecar. Its records are read up to the
    first non-v3 one, streamed line by line in write_json_records' layout, so a
    ~1.4 GB v2 sidecar (full FC2) from the shared runner is never parsed whole.
    """
    label = "Harmonic phonon sidecar (phonons.kappa_103.phonon_file)"
    sidecars = kappa_sidecar_section(model.metrics)
    has_forces = bool(sidecars.get("force_file"))
    if not sidecar_on_hand(sidecars.get("phonon_file")):
        if has_forces:
            checks.ok(f"{label} will be derived from force_file")
        elif model.key in SIDECAR_EXEMPT_MODELS:
            checks.skip(f"{label} missing: run predates sidecars, rerun to add it")
        else:
            checks.fail(f"{label} or force_file required in {model.yaml_path}")
        return
    if model.metadata["lifecycle"] != "pending":
        checks.ok(f"{label} found in YAML")
        return
    material_ids: set[str] = set()
    try:  # a missing, corrupt or md5-mismatched file is a failed check, not a crash
        if (sidecar_path := model.kappa_103_phonon_path) is None:  # narrows the type
            raise ValueError("no file name")
        with gzip.open(sidecar_path, mode="rt", encoding="utf-8") as file:
            first_lines = file.readline(), file.readline()
            if first_lines[0] == "[\n" and first_lines[1].startswith("{"):
                lines = itertools.chain(first_lines[1:], file)  # streamed
                records = (
                    json.loads(line.rstrip().removesuffix(","))
                    for line in lines
                    if line.startswith("{")
                )
            else:  # any other layout of the JSON array (e.g. one line) is read whole
                file.seek(0)
                records = json.load(file)
            for record in records:
                if (version := record.get("schema_version")) != HARMONIC_SCHEMA_VERSION:
                    fix = (
                        "remove phonon_file so ingestion derives it from force_file"
                        if has_forces
                        else "rerun kappa with the current shared runner"
                    )
                    checks.fail(
                        f"{label} has schema v{version}, needs "
                        f"v{HARMONIC_SCHEMA_VERSION}: {fix}"
                    )
                    return
                material_ids.add(record["material_id"])
        missing = sorted(materials_needing_sidecar(model) - material_ids)
    except (OSError, EOFError, KeyError, ValueError) as exc:
        checks.fail(f"{label} unreadable: {type(exc).__name__}: {exc}")
        return
    if missing:
        checks.fail(
            f"{label} lacks {len(missing)} materials that reached FC2 without a "
            f"harmonic failure, e.g. {missing[0]}"
        )
    else:
        checks.ok(
            f"{label} uses schema v{HARMONIC_SCHEMA_VERSION} "
            f"({len(material_ids)} records)"
        )


def derive_harmonic_sidecar(model: Model, checks: Checklist) -> None:
    """Write the harmonic sidecar from force_file when none is on hand and register
    its phonon_file ref in force_file's section, so --archive uploads it with the other
    predictions and submitters never need to ship one. Materials may only lack
    harmonic data where the run itself had none (materials_needing_sidecar).
    """
    sidecars = kappa_sidecar_section(model.metrics)
    if not sidecars.get("force_file") or sidecar_on_hand(sidecars.get("phonon_file")):
        return
    try:
        if (force_path := model.kappa_103_force_path) is None:  # narrows the type
            raise ValueError("force_file has no file name")
        sidecar_path = force_path.removesuffix("-forces.h5") + "-phonons.json.gz"
        # make_file_ref validates the artifact name before refits are written
        sidecar_ref = make_file_ref(repo_relative_path(sidecar_path))
        errors = phonon_artifact_from_force_sets(force_path, sidecar_path)
        derived = set(force_sets.material_ids(force_path)) - set(errors)
        if missing := sorted(materials_needing_sidecar(model) - derived):
            first = missing[0]
            raise ValueError(  # a refit error, or a force set missing from the file
                f"no harmonic data for {len(missing)} materials that had it in the "
                f"run, e.g. {first}: {errors.get(first, 'no force set')}"
            )
    except Exception as exc:  # noqa: BLE001 - a failed check, not a traceback
        checks.fail(f"Deriving harmonic sidecar from force_file failed: {exc}")
        return
    section = f"metrics.phonons.{kappa_sidecar_key(model.metrics)}"
    update_yaml_file(model.yaml_path, section, {"phonon_file": sidecar_ref})
    vars(model).pop("metadata", None)  # drop the cached metadata
    note = f", {len(errors)} without harmonic data as in the run" if errors else ""
    checks.ok(f"Harmonic phonon sidecar derived from force_file{note}")


def clear_dry_run_outputs(model_dir: str) -> list[str]:
    """Delete a model's earlier dry-run shards and artifacts so the runner dry runs
    smoke-test the current code: resuming a complete dry-run shard tests nothing and a
    stale kappa manifest fails on its source hash. Returns the deleted paths.
    """
    import glob

    paths = [
        *glob.glob(f"{model_dir}/**/*-dry-run-shards", recursive=True),
        *glob.glob(f"{model_dir}/**/dry-run", recursive=True),
    ]
    for path in paths:
        shutil.rmtree(path)
    return paths


def check_submission(
    model: Model,
    checks: Checklist,
    *,
    validate_runner: bool = True,
) -> bool:
    """Validate the checklist and return whether the model predicts energy only.

    ``validate_runner=False`` limits trusted CI to submitted metadata and artifacts.
    """
    banner("STEP 1: Checking PR checklist requirements")
    yaml_path = model.yaml_path
    if os.path.isfile(yaml_path):
        checks.ok(f"Model YAML file exists: {yaml_path}")
    else:
        checks.fail(f"Model YAML file not found at: {yaml_path}")
    metadata = model.metadata
    metrics_by_task = model.metrics
    expected_artifact_dir = f"models/{model.family}/{metadata['model_key']}"
    try:
        artifact_refs = list(iter_file_refs(metrics_by_task, ("metrics",)))
    except ValueError as exc:
        checks.fail(str(exc))
        artifact_refs = []
    for key_path, artifact_path in artifact_refs:
        try:
            validate_artifact_path(artifact_path, expected_artifact_dir)
        except ValueError as exc:
            checks.fail(f"Invalid {'.'.join(map(str, key_path))}: {exc}")
    # inference cost must be tagged and match the artifact it claims to come from
    if cost_problems := cost_provenance_problems(metrics_by_task, ROOT):
        for problem in cost_problems:
            checks.fail(f"Cost provenance: metrics.{problem}")
    else:
        checks.ok("Cost blocks match their local artifacts (or are author_reported)")

    # E = energy only (no forces -> no relaxation, phonons or diatomics)
    energy_only = metadata.get("targets") == "E"
    discovery = metrics_by_task.get("discovery")
    if isinstance(discovery, dict) and file_ref_url(discovery.get("pred_file")):
        checks.ok("Prediction file URL found in YAML (discovery.pred_file.url)")
    else:
        checks.fail(f"No discovery.pred_file.url found in {yaml_path}")

    # (task, label, optional). phonons pred file nests under kappa_103.
    force_tasks = (
        ("geo_opt", "Relaxed structures file (geo_opt.pred_file)", False),
        ("phonons", "Phonon predictions (phonons.kappa_103.pred_file)", False),
        ("diatomics", "Diatomics predictions (diatomics.pred_file)", True),
    )
    for task, label, optional in force_tasks:
        if energy_only:
            checks.skip(f"{label} check skipped (targets=E, no forces)")
            continue
        status, reason = task_coverage(metadata, task)
        if status not in COVERED_STATUSES:
            suffix = f": {reason}" if reason else ""
            checks.skip(f"{label} declared {status!r}{suffix}")
            continue
        task_metrics = metrics_by_task.get(task)
        if task == "phonons" and isinstance(task_metrics, dict):
            task_metrics = task_metrics.get("kappa_103")
        if isinstance(task_metrics, dict) and task_metrics.get("pred_file"):
            checks.ok(f"{label} found in YAML")
        else:
            record = checks.skip if optional else checks.fail
            location = "YAML" if optional else yaml_path
            record(f"{label} not found in {location}")

    if not energy_only and task_coverage(metadata, "phonons")[0] in COVERED_STATUSES:
        check_harmonic_sidecar(model, checks)

    if not validate_runner:
        return energy_only
    clear_dry_run_outputs(f"{ROOT}/{model.artifact_dir}")

    calc_spec = CALCULATORS.get(model.name)
    if calc_spec is not None and calc_spec.project is None and calc_spec.deps:
        # CPU hosts dry-run CPU builds, so also resolve the YAML's CUDA stack as-is
        command = [
            *("uv", "pip", "compile", "-q", "-o", os.devnull, "-", "--python-version"),
            *("3.14", "--python-platform", "x86_64-manylinux_2_28"),
            *(f"--find-links={url}" for url in calc_spec.find_links),
            *(f"--extra-index-url={url}" for url in calc_spec.extra_index_url),
        ]
        stack = "\n".join(calc_spec.runner_deps())
        try:
            subprocess.run(command, check=True, cwd=ROOT, input=stack, text=True)
        except (subprocess.CalledProcessError, OSError) as exc:
            checks.fail(f"model stack doesn't resolve for linux x86_64: {exc}")
        else:
            checks.ok("model stack resolves for linux x86_64")
    phonons_available = task_coverage(metadata, "phonons")[0] in COVERED_STATUSES
    for task in ("discovery", "kappa", "diatomics"):
        if energy_only and task != "discovery":
            checks.skip(f"{task} test script check skipped (targets=E, no forces)")
            continue
        if task == "discovery" and (
            reason := ARCHIVED_DISCOVERY_MODELS.get(model.name)
        ):
            checks.skip(f"discovery is archived: {reason}")
            continue
        if task == "discovery" and calc_spec is None:
            checks.fail(
                "discovery model is not registered with the shared runner: add an "
                "ASE calculator to matbench_discovery/calculators.py, or discuss "
                "non-ASE inference with the maintainers first (see contributing.md)"
            )
            continue

        if task == "kappa" and not phonons_available:
            checks.skip("kappa shared runner check skipped (phonons unavailable)")
            continue

        if calc_spec is None:
            record = checks.fail if task == "kappa" else checks.skip
            record(
                f"{task} shared runner unsupported: no registered calculator for "
                f"{model.name}"
            )
            continue
        runner = f"{ROOT}/models/run_{task}.py"
        try:
            if not os.path.isfile(runner):
                raise ValueError(f"shared runner not found: {runner}")
            if not (task == "kappa" and calc_spec.requires_checkpoint):
                # the runner relaunches itself in the model's env
                command = ["uv", "run", runner, "--model", model.name, "--dry-run"]
                amd64 = calc_spec.project is not None
                subprocess.run(on_linux(command, amd64=amd64), check=True, cwd=ROOT)
            if task == "discovery":
                RelaxationSettings.from_model(model.name)
            elif task == "kappa":
                KappaSettings.from_model(model.name)
        except (
            subprocess.CalledProcessError,
            OSError,
            TypeError,
            ValueError,
        ) as exc:
            checks.fail(f"Invalid shared {task} runner configuration: {exc}")
        else:
            checks.ok(f"{task} uses shared runner: models/run_{task}.py")

    return energy_only


def run_model_steps(
    title: str,
    steps: Sequence[tuple[str, bool, bool, str]],
    model: Model,
    checks: Checklist,
    *,
    energy_only: bool,
) -> None:
    """Run model-specific commands, recording each result."""
    banner(title)
    model_args = ("--models", model.name)
    for label, needs_forces, fatal, args in steps:
        if needs_forces and energy_only:
            checks.skip(f"{label} skipped (targets=E, no forces)")
        elif run_cmd(*uv_run_args(args), *model_args):
            checks.ok(f"{label} completed")
        elif fatal:
            checks.fail(f"{label} failed")
        else:
            checks.skip(f"{label} skipped (no data or failed)")


def run_archive(model: Model, checks: Checklist) -> None:
    """Archive model predictions to project Figshare articles for longevity."""
    banner("STEP 4: Archiving prediction files")
    if run_cmd(
        *uv_run_args("scripts/upload_model_preds_to_figshare.py"),
        *("--models", model.name, "--no-interactive"),
    ):
        checks.ok("Prediction files archived to project figshare articles")
    else:
        checks.fail("Figshare archival failed")


def release_asset_digests() -> dict[str, str | None]:
    """Return each shared GitHub release asset's SHA-256 digest."""
    gh_path = shutil.which("gh")
    if gh_path is None:
        raise FileNotFoundError("GitHub CLI executable 'gh' not found")
    output = subprocess.check_output(
        (gh_path, "release", "view", "v1.0.0", "--json", "assets"),
        text=True,
    )
    return {
        asset["name"]: asset.get("digest") for asset in json.loads(output)["assets"]
    }


def publish_parity_assets(checks: Checklist) -> None:
    """Publish new parity assets without overwriting immutable release objects."""
    banner("Publishing parity assets")
    try:
        published = release_asset_digests()
    except (
        OSError,
        subprocess.CalledProcessError,
        json.JSONDecodeError,
        KeyError,
    ) as exc:
        checks.fail(f"Reading published parity assets failed: {exc}")
        return
    for parity_type in ("energy", "kappa"):
        assets_dir = f"site/static/{parity_type}-parity/assets"
        manifest_path = f"{ROOT}/site/src/lib/parity/{parity_type}-parity-manifest.json"
        with open(manifest_path, encoding="utf-8") as file:
            manifest = json.load(file)
        entries = [
            manifest["base"],
            # each model maps asset kind (parity/modes) to its metadata
            *(
                asset
                for kinds in manifest["model_assets"].values()
                for asset in kinds.values()
            ),
            *manifest.get("structure_bundles", ()),
        ]
        pending: list[str] = []
        conflicts: list[str] = []
        for entry in entries:
            name = entry["asset"]
            # relative: run_cmd uploads from ROOT, and gh names assets by basename
            asset_path = f"{assets_dir}/{name}"
            expected_digest = f"sha256:{entry['sha256']}"
            actual_digest = published.get(name)
            if name not in published and os.path.isfile(f"{ROOT}/{asset_path}"):
                with open(f"{ROOT}/{asset_path}", "rb") as file:
                    actual_digest = (
                        f"sha256:{hashlib.file_digest(file, 'sha256').hexdigest()}"
                    )
            if actual_digest != expected_digest:
                conflicts.append(name)
            elif name not in published:
                pending.append(asset_path)
        if conflicts:
            checks.fail(
                f"{parity_type} parity assets missing locally or conflict with "
                f"immutable release objects: {', '.join(conflicts)}"
            )
        elif not pending:
            checks.ok(
                f"All {len(entries)} {parity_type} parity assets already published"
            )
        elif run_cmd("gh", "release", "upload", "v1.0.0", *sorted(pending)):
            checks.ok(f"{len(pending)} parity assets from {assets_dir} published")
        else:
            checks.fail(f"Publishing parity assets from {assets_dir} failed")


def run_payload_refresh(
    checks: Checklist,
    models: Sequence[Model] = (),
) -> None:
    """Refresh site/src/figs/*.jsonl plus route-local JSONL payloads, then test.

    With models given, payload scripts splice only those freshly computed entries into
    the committed payloads. Without models, they regenerate the full active roster.
    """
    suffix = f" for {', '.join(model.name for model in models)}" if models else ""
    banner(f"Refreshing multi-model site figure payloads{suffix}")
    payload_args = (
        ("--models", *(model.name for model in models))
        if models
        else ("--full-roster",)
    )
    for script in PAYLOAD_SCRIPTS:
        if not run_cmd(*uv_run_args(script), *payload_args):
            checks.fail(f"{script} failed")
            return
    if not run_cmd(*uv_run_args("scripts/summarize_payload_changes.py")):
        checks.fail("Payload change report failed")
        return
    if run_cmd(*uv_run_args("--with pytest pytest tests/site/test_fig_payloads.py -q")):
        checks.ok("Multi-model payloads regenerated + shape tests passed")
    else:
        checks.fail("Payload shape tests failed after regeneration")


def activate_pending(model: Model) -> None:
    """Set a pending submission's lifecycle to active, since ingestion is what adds
    its site payloads; other lifecycles are left alone.
    """
    if model.metadata["lifecycle"] != "pending":
        return
    with open(model.yaml_path, encoding="utf-8") as file:
        metadata = round_trip_yaml.load(file)
    metadata["lifecycle"] = "active"
    with open(model.yaml_path, mode="w", encoding="utf-8") as file:
        round_trip_yaml.dump(metadata, file)
    vars(model).pop("metadata", None)  # drop the cached pending metadata


def main(argv: Sequence[str] | None = None) -> int:
    """Validate, evaluate, archive or refresh payloads for model submissions."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "models",
        nargs="*",
        type=Model.from_ref,
        help="Model enum names (multiple allowed with --payloads-only)",
    )
    mode_group = parser.add_mutually_exclusive_group()
    for mode in (
        "archive",
        "archive-only",
        "payloads-only",
        "publish-parity",
    ):
        mode_group.add_argument(f"--{mode}", action="store_true")
    parser.add_argument("--full-roster", action="store_true")
    args = parser.parse_args(argv)

    if args.full_roster and (not args.payloads_only or args.models):
        parser.error("--full-roster requires --payloads-only without models")
    if args.publish_parity and args.models:
        parser.error("--publish-parity does not accept models")

    checks = Checklist()
    models: list[Model] = args.models
    if len(models) > 1 and not args.payloads_only:
        parser.error("multiple models are supported only with --payloads-only")
    model = models[0] if models else None
    if model and (args.archive or args.archive_only):
        try:  # fail before hours of evals, not at upload time
            figshare.load_figshare_token()
        except ValueError as exc:
            parser.error(str(exc))
    if args.payloads_only:
        if not models and not args.full_roster:
            parser.error("full payload refresh requires --full-roster")
        run_payload_refresh(checks, models)
    elif args.publish_parity:
        publish_parity_assets(checks)
    elif model is None:
        parser.error("model is required unless --payloads-only")
    elif args.archive_only:
        run_archive(model, checks)
    else:
        banner(f"Ingesting model submission: {model.name}")
        energy_only = check_submission(model, checks)
        if not checks.n_failed and not energy_only:  # kappa parity assets read it
            derive_harmonic_sidecar(model, checks)
        if not checks.n_failed:  # evals and payloads only cover active models
            activate_pending(model)
        run_model_steps(
            "STEP 2: Running evaluation scripts", EVAL_STEPS, model, checks,
            energy_only=energy_only,
        )  # fmt: skip
        run_model_steps(
            "STEP 3: Generating per-model figures", FIG_STEPS, model, checks,
            energy_only=energy_only,
        )  # fmt: skip
        if args.archive and not checks.n_failed:
            run_archive(model, checks)
            publish_parity_assets(checks)
        elif args.archive:
            checks.skip("Archival skipped because validation failed")
        if not checks.n_failed:
            run_payload_refresh(checks, (model,))

    banner("SUMMARY")
    print(checks.summary())
    if checks.n_failed:
        print(
            "\n⚠️  Some checks failed. Please review the PR checklist:\n"
            "   https://github.com/janosh/matbench-discovery/blob/main/"
            ".github/PULL_REQUEST_TEMPLATE/new_model.md"
        )
        return 1
    print("\n✅ All required checks passed!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
