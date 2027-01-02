"""Model-submission ingestion pipeline.

The checklist reads the model YAML through the Model enum's metadata API instead of
grep/sed, making it testable (tests/scripts/test_ingest_model.py) and robust to YAML
formatting.

Usage (works from any directory; subprocesses run from the repo root):
    uv run --with-editable . scripts/ingest_model.py <model> --check  # contributors
    uv run --with-editable . scripts/ingest_model.py <model>  # checks+evals+payloads
    uv run --with-editable . scripts/ingest_model.py <model> --archive  # + uploads
    uv run --with-editable . scripts/ingest_model.py --payloads-only --full-roster
    uv run --with-editable . scripts/ingest_model.py <models...> --payloads-only
    uv run --with-editable . scripts/ingest_model.py <models...> --archive-only

Off Linux the shared-runner dry runs need Docker (e.g. colima), see on_linux.

Contributors validate a submission with `<model> --check`: the checklist, then every
submitted task scored in memory (geo-opt on a GEO_OPT_CHECK_SIZE subset). It writes
nothing to the repo: no metrics, lifecycle flip, parity assets or payloads.

Ingesting a model PR: after review run `<model> --archive` and push the result onto the
PR as one commit. It validates the submission, converts unindexed relaxed structures
to the indexed format (pointing the YAML at the conversion), runs all evals, archives
the prediction files to the project's Figshare articles (rewriting the YAML URLs),
publishes the parity assets to the GitHub release, regenerates every site payload and
sets `lifecycle: active`. `--archive` needs a Figshare token in `$FIGSHARE_TOKEN`,
`--publish-parity` needs `gh` with release write access.

Bulk maintenance (backfills, rescoring, re-archiving several models): every archive run
publishes a new version of each task article it changes, and Figshare caps the versions
per article (figshare.MAX_ARTICLE_VERSIONS). So never loop `<model> --archive` over
models: run `<model>` for each, then archive all of them in one `<models...>
--archive-only` run, which publishes each task article once.

Regenerate and commit payloads in any PR that changes their format or the roster:
- tests/site/test_fig_payloads.py fails on roster drift: `<model> --payloads-only` after
  adding or updating an active model, `--payloads-only --full-roster` after removing,
  aborting, deprecating or superseding one.
- Payloads hash the Python sources that computed them (ignoring comments, docstrings
  and formatting), so editing such a source also needs `--payloads-only --full-roster`.
- Parity assets live on the GitHub release and hash their sources too: run
  site/scripts/generate-{energy,kappa}-parity-assets.py and
  scripts/site_payloads/relaxations.py, then `--publish-parity`, and commit the
  manifests. Publish right before opening the PR: each deploy of main deletes assets
  that neither main nor an open PR names.
- Data-page payloads come from scripts/site_payloads/data_page.py instead.
"""

import argparse
import datetime as dt
import glob
import gzip
import io
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import traceback
from collections import Counter, defaultdict
from collections.abc import Callable, Generator, Mapping, Sequence
from contextlib import ExitStack, contextmanager
from functools import partialmethod
from typing import Any

from packaging.requirements import InvalidRequirement, Requirement
from packaging.specifiers import SpecifierSet
from packaging.utils import canonicalize_name

from matbench_discovery import (
    DEFAULT_CACHE_DIR,
    ROOT,
    SITE_FIG_DATA,
    artifact_path,
    atomic_output_path,
    file_digest,
)
from matbench_discovery.calculators import (
    CALCULATORS,
    cpu_requirement,
    runner_provided_packages,
)
from matbench_discovery.cost import COST_SECTIONS, cost_provenance_problems
from matbench_discovery.discovery import ARCHIVED_DISCOVERY_MODELS
from matbench_discovery.enums import Key, Model, TestSubset
from matbench_discovery.md import REFERENCE_THERMOSTATS
from matbench_discovery.metrics.diatomics import diatomic_metric_means
from matbench_discovery.model_yaml import (
    ARTIFACT_SUFFIXES,
    FORCE_TASKS,
    file_lock,
    file_ref_name,
    file_ref_url,
    iter_file_refs,
    kappa_sidecar_section,
    make_file_ref,
    register_geometry,
    round_trip_yaml,
    task_coverage,
    validate_artifact_path,
)
from matbench_discovery.phonons import read_kappa_json
from matbench_discovery.phonons.force_sets import load_force_set
from matbench_discovery.phonons.harmonic import (
    HARMONIC_SCHEMA_VERSION,
    HARMONIC_UNITS,
    validate_harmonic_records,
)
from matbench_discovery.phonons.pipeline import PhononSettings
from matbench_discovery.relaxed_structures import (
    GEO_OPT_SCHEMA,
    compact_geo_opt_file,
    geo_index_path,
    geo_index_ref,
    verify_geo_opt_file,
)
from matbench_discovery.remote import figshare
from matbench_discovery.remote.download import resolve_verified_file
from matbench_discovery.runs import LOCAL_PATH
from scripts.evals import diatomics as eval_diatomics
from scripts.evals import discovery as eval_discovery
from scripts.evals import md as eval_md
from scripts.evals import phonons as eval_phonons
from scripts.md_pack_rollouts import cut, read_head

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
    native = "arm64" if platform.machine().lower() in {"arm64", "aarch64"} else "amd64"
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
TASKS = ("discovery", *sorted(FORCE_TASKS))
# declared task statuses (metrics.<task>.status + reason) exempt from submitting it
EXEMPT_STATUSES = frozenset({"not_applicable", "not_available"})
# files needed next to a pred_file to rescore a changed metric without rerunning the
# model, and their ARTIFACT_SUFFIXES role. The other tasks' pred_files hold every
# energy, structure or curve
RAW_FILES = {
    "phonons.kappa_103.force_file": "phonons_kappa_103_forces",
    "phonons.kappa_103.phonon_file": "phonons_kappa_103_phonons",
    "md.rollout_file": "md_rollouts",
}
RAW_FILES_SINCE = "2026-12-27"  # models added earlier may lack some
# known gaps of active models; backfill with scripts/run_<task>.py
TASK_BACKFILL = frozenset(
    {
        ("alignn_ff_mptrj", "diatomics"),
        ("alignn_ff_mptrj", "md"),
        ("mobius_oam", "diatomics"),
        ("mobius_oam", "md"),
    }
)
# local version of a build with uncommitted changes: setuptools-scm/hatch-vcs
# +g1a2b3c.d20260101 (after commits since the last tag) or +d20260101 (on the tag),
# versioneer +2.g1a2b3c.dirty
DIRTY_BUILD = re.compile(r"[+.](d\d{8}|dirty)$")
GEO_OPT_CHECK_SIZE = 1_000  # relaxed structures --check analyzes (all are parsed)
# each entry is the `uv run` argument string for one payload script
PAYLOAD_SCRIPTS = (
    "scripts/site_payloads/roc_models.py",
    "scripts/site_payloads/box_hull_dist_errors.py",
    "scripts/site_payloads/cumulative_precision_recall.py",
    "scripts/site_payloads/rolling_mae_vs_hull_dist.py",
    "scripts/site_payloads/hist_clf_pred_hull_dist.py",
    "scripts/site_payloads/per_element_errors.py",
    "scripts/site_payloads/kappa_103_analysis.py",
    "scripts/site_payloads/geo_opt_symmetry_rmsd.py",
    "scripts/site_payloads/symmetry_sensitivity.py",
    "scripts/site_payloads/relaxations.py",
)
# (label, skipped for energy-only models, `uv run` args); failures are fatal, while
# models without the task's predictions are skipped by the eval scripts themselves
EVAL_STEPS = (
    ("Discovery metrics", False, "scripts/evals/discovery.py"),
    ("Phonons metrics", True, "scripts/evals/phonons.py"),
    ("Geo-opt analysis", True, "scripts/evals/geo_opt.py"),
    ("Diatomic metrics", True, "scripts/evals/diatomics.py"),
    ("MD metrics", True, "scripts/evals/md.py"),
)
FIG_STEPS = (
    ("Energy parity assets", False, "site/scripts/generate-energy-parity-assets.py"),
    ("Kappa parity assets", True, "site/scripts/generate-kappa-parity-assets.py"),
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

    @contextmanager
    def guard(self, label: str) -> Generator[None]:
        """Record any exception raised in the block as a failure that keeps its type
        and message: contributor files can be malformed in ways no check anticipates.
        """
        try:
            yield
        except Exception as exc:  # noqa: BLE001 - a failed check, never a crash
            traceback.print_exc()  # unanticipated, so keep the full context
            self.fail(f"{label}: {type(exc).__name__}: {exc}")

    @property
    def n_failed(self) -> int:
        """Number of recorded results with FAIL status."""
        return sum(status == FAIL for status, _ in self.results)

    def summary(self) -> str:
        """Render the passed/failed/skipped counts as a multi-line summary string."""
        counts = Counter(status for status, _ in self.results)
        failures = "".join(
            f"\n    {msg}" for status, msg in self.results if status == FAIL
        )
        return (
            f"  {PASS} Passed:  {counts[PASS]}\n"
            f"  {FAIL} Failed:  {counts[FAIL]}{failures}\n"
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
    """``uv run`` args running space-separated args against the editable project."""
    return ("uv", "run", "--with-editable", ".", *args.split())


def task_files(model: Model, task: str) -> dict[str, Any]:
    """The section with a task's file refs (phonons nest theirs under kappa_103)."""
    section = model.metrics.get(task) or {}
    return (section.get("kappa_103") or {}) if task == "phonons" else section


def missing_task_preds(model: Model) -> list[str]:
    """TASKS the model lacks predictions for although it must submit them: every
    task not declared not_applicable or not_available (metrics.<task>.status with a
    reason). CI holds active models to the same rule (tests/models/test_registry.py),
    allowing only the known gaps in TASK_BACKFILL.
    """
    return [
        task
        for task in TASKS
        if task_coverage(model.metadata, task)[0] not in EXEMPT_STATUSES
        and not task_files(model, task).get("pred_file")
    ]


def needs_raw_files(model: Model) -> bool:
    """Whether RAW_FILES are required: of submissions, also once they are merged."""
    added = model.metadata["dates"]["benchmark_added"] or ""
    return model.metadata["lifecycle"] == "pending" or added >= RAW_FILES_SINCE


def missing_raw_files(model: Model) -> list[str]:
    """RAW_FILES that a submission's predictions come without, or of another type."""
    missing = []
    for path, role in RAW_FILES.items() if needs_raw_files(model) else ():
        task, *_, key = path.split(".")
        files = task_files(model, task)
        sidecars = kappa_sidecar_section(model.metrics) if task == "phonons" else files
        name = file_ref_name(sidecars.get(key)) or ""
        if files.get("pred_file") and not name.endswith(f"-{ARTIFACT_SUFFIXES[role]}"):
            missing.append(path)
    return missing


def check_raw_files(model: Model, checks: Checklist) -> None:
    """Check that a submission's force sets and harmonic phonons cover all materials
    with phonons, and its MD archive what run_md.py --rescore reads for each system.
    """
    label = "Force sets and harmonic phonons (phonons.kappa_103)"
    with checks.guard(label):
        if (
            (force_path := model.kappa_103_force_path)
            and (phonon_path := model.kappa_103_phonon_path)
            and model.kappa_103_path
        ):
            with gzip.open(phonon_path, mode="rt", encoding="utf-8") as file:
                harmonic_ids = {record["material_id"] for record in json.load(file)}
            df_kappa = read_kappa_json(model.kappa_103_path)
            df_kappa = df_kappa.dropna(subset="ph_freqs")
            has_kappa = df_kappa["kappa_tot_rta"].notna()
            if missing := sorted(set(df_kappa.index) - harmonic_ids):
                raise ValueError(f"no harmonic phonons for {missing}")
            for material_id in df_kappa.index:  # raises if it's not in the file
                forces = load_force_set(force_path, material_id)
                orders = ("fc2", "fc3") if has_kappa[material_id] else ("fc2",)
                for order in orders:
                    if forces[f"{order}_forces"] is None:
                        raise ValueError(f"no {order.upper()} forces for {material_id}")
            checks.ok(f"{label} cover all {len(df_kappa)} materials with phonons")

    label = "MD trajectories (md.rollout_file)"
    with checks.guard(label):
        if tar_path := model.md_rollout_path:
            with tarfile.open(tar_path) as tar:
                contents = {
                    os.path.basename(info.name): file.read()
                    for info in tar
                    if info.size and (file := tar.extractfile(info))
                }
            for name, content in contents.items():
                try:
                    if name.endswith("-run-info.json"):
                        json.loads(content)
                    elif name.endswith(".extxyz.mdz"):
                        meta, _, _, head_size = read_head(content)
                        cut(content[head_size:], [*map(sum, meta["sizes"]["chunks"])])
                except Exception as exc:
                    raise ValueError(f"unreadable {name}") from exc
            missing_files = {
                f"{system}-nvt-{model.name}{suffix}"
                for system in REFERENCE_THERMOSTATS
                for suffix in (".extxyz.mdz", "-run-info.json")
            } - contents.keys()
            if not any(
                f"-{model.name}-md-metrics" in name and name.endswith(".csv.gz")
                for name in contents
            ):
                missing_files.add("metrics CSV")
            if missing_files:
                raise ValueError(f"no {sorted(missing_files)}: see md_pack_rollouts.py")
            checks.ok(f"{label} cover all {len(REFERENCE_THERMOSTATS)} systems")


def check_run_provenance(model: Model, checks: Checklist) -> None:
    """Check the package versions a pending submission's runs recorded (run_metadata
    of each task's run-info, read or downloaded): no dirty builds, every YAML
    environment pin recorded (CUDA-only wheels aside) and satisfied, one version of
    each model package across tasks, and no local paths, as the files get published.
    A worker model (CalcSpec.worker_python) is held to all its pins by the worker's own
    environment (worker_versions). Other models are held to the pins of packages the
    shared runners don't provide themselves (runner_provided_packages) by versions. The
    Python version is provenance only: a submission's tasks may run on the contributor's
    Python and on the shared runners' Python.
    """
    label = "Run provenance"
    # local labels (+cu126) name builds of one release, not other code, so pins and
    # versions compare without them
    try:
        pins: dict[str, SpecifierSet] = {}
        for requirement in model.metadata["environment"]["dependencies"]:
            req = Requirement(requirement)
            name = canonicalize_name(req.name)
            if name in pins:
                checks.fail(
                    f"{label}: duplicate dependency {name}, combine its constraints"
                )
                return
            pins[name] = SpecifierSet(
                ",".join(
                    f"{spec.operator}{spec.version.split('+')[0]}"
                    for spec in req.specifier
                )
            )
    except InvalidRequirement as exc:
        checks.fail(f"{label}: unparsable environment.dependencies pin: {exc}")
        return
    calc_spec = CALCULATORS.get(model)
    version_key = (
        "worker_versions" if calc_spec and calc_spec.worker_python else "versions"
    )
    # a worker's environment is the YAML's alone, so nothing in it is provided
    exempt = {"python"}
    if version_key == "versions":
        exempt |= runner_provided_packages()
    problems: list[str] = []
    model_versions: defaultdict[str, dict[str, str]] = defaultdict(dict)
    n_files = 0
    for section_path, ref_key in COST_SECTIONS.items():
        if section_path == "md":  # a per-system CSV without package versions
            continue
        section: object = model.metrics
        for key in section_path.split("."):
            section = section.get(key) if isinstance(section, dict) else None
        ref = section.get(ref_key) if isinstance(section, dict) else None
        source = f"{section_path}.{ref_key}"
        if not (name := file_ref_name(ref)):
            if isinstance(section, dict) and section.get("pred_file"):
                problems.append(f"{source} required with predictions")
            continue
        n_files += 1
        try:
            path = resolve_verified_file(
                artifact_path(name),
                url=file_ref_url(ref),
                label=source,
                md5=ref.get("md5") if isinstance(ref, dict) else None,
            )
            with (gzip.open if path.endswith(".gz") else open)(
                path, mode="rt", encoding="utf-8"
            ) as file:
                text = file.read()
                run_metadata = json.loads(text).get("run_metadata") or {}
                recorded = {
                    key: run_metadata.get(key, {})
                    for key in ("versions", "worker_versions")
                }
        except (OSError, EOFError, ValueError, AttributeError) as exc:
            problems.append(f"{source} unreadable: {type(exc).__name__}: {exc}")
            continue
        if paths := sorted(set(LOCAL_PATH.findall(text))):
            problems.append(f"{source} has local paths, keep only file names: {paths}")
        if not isinstance(recorded["versions"], dict) or not recorded["versions"]:
            problems.append(f"{source} records no package versions")
            continue
        if not isinstance(recorded["worker_versions"], dict):
            problems.append(f"{source} has non-mapping worker_versions")
            continue
        if bad := [
            package
            for versions in recorded.values()
            for package, version in versions.items()
            if not isinstance(version, str)
        ]:
            problems.append(f"{source} has non-string versions for {bad}")
            continue
        problems += [
            f"{source}: {package} {version} is a dirty build (uncommitted changes), "
            "rerun from a commit or release"
            for versions in recorded.values()
            for package, version in versions.items()
            if DIRTY_BUILD.search(version)
        ]
        compared: dict[str, str] = {}
        for name, version in recorded[version_key].items():
            package = canonicalize_name(name)
            if package in compared:
                problems.append(f"{source}: duplicate {version_key} for {package}")
            elif package not in exempt:
                compared[package] = version
        # CUDA-only wheels (*-cu12) are rightly absent from a CPU run's environment
        if absent := sorted(
            package
            for package in pins.keys() - compared.keys() - exempt
            if cpu_requirement(package)
        ):
            problems.append(f"{source} {version_key} lack YAML-pinned {absent}")
        for package, version in compared.items():
            model_versions[package][section_path] = version.split("+")[0]
            pin = pins.get(package)
            if pin is not None and not pin.contains(version, prereleases=True):
                problems.append(
                    f"{source}: {package} {version} violates YAML pin {package}{pin}"
                )
    for package, by_section in model_versions.items():
        if len(set(by_section.values())) > 1:
            problems.append(f"{package} differs across tasks: {by_section}")
    for problem in problems:
        checks.fail(f"{label}: {problem}")
    if not n_files:
        checks.skip(f"{label}: no run-info files to check")
    elif not problems:
        checks.ok(f"{label}: {n_files} run-info files match the YAML environment")


def check_harmonic_sidecar(model: Model, checks: Checklist) -> None:
    """Require the schema-v4 harmonic sidecar the shared phonons runner writes as
    ``phonon_file`` (FC2 for new phonon metrics without rerunning the model, band
    modes for the site). A pending submission's sidecar (downloaded if archived) is
    read to check its schema.
    """
    label = "Harmonic phonon sidecar (phonons.kappa_103.phonon_file)"
    if not kappa_sidecar_section(model.metrics).get("phonon_file"):
        checks.fail(f"{label} required in {model.yaml_path}")
        return
    if model.metadata["lifecycle"] != "pending":
        checks.ok(f"{label} found in YAML")
        return
    # a missing, corrupt or md5-mismatched file is a failed check, not a crash
    with checks.guard(f"{label} unreadable"):
        if (sidecar_path := model.kappa_103_phonon_path) is None:  # narrows the type
            raise ValueError("no file name")
        with gzip.open(sidecar_path, mode="rt", encoding="utf-8") as file:
            records = json.load(file)
        if not isinstance(records, list) or not all(
            isinstance(record, dict) for record in records
        ):
            raise ValueError("not a JSON array of records")
        versions = {record.get("schema_version") for record in records}
        n_no_thermal = sum(not record.get("thermal_properties") for record in records)
        n_bad_units = sum(record.get("units") != HARMONIC_UNITS for record in records)
        if versions != {HARMONIC_SCHEMA_VERSION}:
            checks.fail(
                f"{label} has schema {versions}, needs v{HARMONIC_SCHEMA_VERSION} "
                "(rerun phonons with the shared runner)"
            )
        elif n_bad_units:
            checks.fail(
                f"{label}: {n_bad_units} of {len(records)} records lack "
                "HARMONIC_UNITS as units"
            )
        elif n_no_thermal:
            checks.fail(
                f"{label}: {n_no_thermal} of {len(records)} records lack "
                "thermal_properties (see their errors)"
            )
        else:
            validate_harmonic_records(records)
            checks.ok(
                f"{label} uses schema v{HARMONIC_SCHEMA_VERSION} ({len(records)})"
            )


def check_phonon_displacement(model: Model, checks: Checklist) -> None:
    """Require the kappa_103 prediction run-info to record the YAML's
    displacement_distance, so the YAML never claims a protocol its predictions
    weren't run with (harmonic sidecars are checked when the runner writes them).
    Pending submissions' run-info is downloaded if needed, others' only read from the
    cache dir.
    """
    label = "Phonon displacement"
    expected = PhononSettings.from_model(model).displacement_distance
    kappa_103 = (model.metrics.get("phonons") or {}).get("kappa_103") or {}
    ref = kappa_103.get("run_info_file") or {}
    if not (name := file_ref_name(ref)):
        checks.skip(f"{label}: kappa_103 has no run_info_file to check")
        return
    path = artifact_path(name)
    if model.metadata["lifecycle"] == "pending":
        path = resolve_verified_file(
            path, url=file_ref_url(ref), label=label, md5=ref.get("md5")
        )
    elif not os.path.isfile(path):
        checks.skip(f"{label}: {name} not in the cache dir")
        return
    with open(path, encoding="utf-8") as file:
        run_info = json.load(file)
    # shared-runner settings, flat run_metadata, or older author scripts' top level
    run_metadata = run_info.get("run_metadata") or {}
    recorded = (run_metadata.get("settings") or {}).get(
        "displacement_distance",
        run_metadata.get(
            "displacement_distance", run_info.get("displacement_distance")
        ),
    )
    if recorded is None:
        report = (
            checks.fail if model.metadata["lifecycle"] == "pending" else checks.skip
        )
        report(f"{label}: {name} records no displacement_distance")
    elif recorded == expected:
        checks.ok(f"{label}: kappa_103 run-info records the YAML's {expected} Å")
    else:
        checks.fail(f"{label}: kappa_103 ran at {recorded} Å, YAML pins {expected} Å")


def clear_dry_run_outputs(model_dir: str) -> None:
    """Delete a model's earlier dry-run shards and artifacts so the runner dry runs
    smoke-test the current code: resuming a complete dry-run shard tests nothing and a
    stale phonon manifest fails on its source hash.
    """
    for pattern in ("*-dry-run-shards", "dry-run"):
        for path in glob.glob(f"{glob.escape(model_dir)}/**/{pattern}", recursive=True):
            shutil.rmtree(path)


def check_submission(model: Model, checks: Checklist) -> bool:
    """Validate the checklist and return whether the model predicts energy only."""
    banner("STEP 1: Checking PR checklist requirements")
    yaml_path = model.yaml_path
    metadata = model.metadata
    metrics_by_task = model.metrics
    expected_artifact_dir = f"models/{model.family}/{metadata['model_key']}"
    try:
        artifact_refs = list(iter_file_refs(metrics_by_task, ("metrics",)))
    except ValueError as exc:
        checks.fail(str(exc))
        artifact_refs = []
    for key_path, ref_name in artifact_refs:
        try:
            validate_artifact_path(ref_name, expected_artifact_dir)
        except ValueError as exc:
            checks.fail(f"Invalid {'.'.join(map(str, key_path))}: {exc}")
    energy_only = metadata.get("targets") == "E"
    if checks.n_failed:  # don't read artifacts from invalid paths
        return energy_only
    if metadata["lifecycle"] in {"pending", "active"}:
        closed = [key for key in ("repo", "checkpoint_url") if not metadata.get(key)]
        closed += [
            f"license.{key}"
            for key in ("code", "checkpoint")
            if metadata["license"][key] == "unreleased"
        ]
        if closed:  # the schema says the same less clearly
            checks.fail(
                f"{', '.join(closed)}: code and weights must be public under licenses "
                "that allow research use (see contributing.md)"
            )

    discovery = metrics_by_task.get("discovery")
    if isinstance(discovery, dict) and file_ref_url(discovery.get("pred_file")):
        checks.ok("Prediction file URL found in YAML (discovery.pred_file.url)")
    else:
        checks.fail(f"No discovery.pred_file.url found in {yaml_path}")

    missing_tasks = missing_task_preds(model)
    for task in sorted(FORCE_TASKS):
        status, reason = task_coverage(metadata, task)
        section = "phonons.kappa_103" if task == "phonons" else task
        label = f"{task} predictions ({section}.pred_file)"
        if task_files(model, task).get("pred_file"):
            checks.ok(f"{label} found in YAML")
        elif (model.name, task) in TASK_BACKFILL:
            checks.skip(f"{label} missing: known gap, backfill with run_{task}.py")
        elif task in missing_tasks:
            checks.fail(
                f"{label} missing in {yaml_path}: submit every task, or declare "
                f"metrics.{task}.status not_applicable/not_available with a reason"
            )
        elif not reason and metadata["lifecycle"] == "pending":
            checks.fail(f"{label}: {status} requires a reason")
        else:
            checks.skip(f"{label} not required: {reason or status}")

    if metadata["lifecycle"] == "pending":
        if isinstance(metadata.get("test_set_informed"), list):
            checks.ok("test_set_informed answered")
        else:
            checks.fail(
                "test_set_informed missing: list the evidence that test sets informed "
                "the model, or set `test_set_informed: []` (see contributing.md)"
            )
        with checks.guard("Run provenance"):
            check_run_provenance(model, checks)
    if missing := missing_raw_files(model):
        checks.fail(
            f"{', '.join(missing)} missing or of the wrong type: rescoring needs them "
            "(see contributing.md)"
        )
    elif metadata["lifecycle"] == "pending":
        check_raw_files(model, checks)

    # Check costs after resolving run-info, including on an initially cold cache.
    with checks.guard("Cost provenance: unreadable artifact"):
        if cost_problems := cost_provenance_problems(metrics_by_task):
            for problem in cost_problems:
                checks.fail(f"Cost provenance: metrics.{problem}")
        else:
            checks.ok(
                "Cost blocks match their local artifacts (or were timed separately)"
            )

    phonons_available = task_coverage(metadata, "phonons")[0] in COVERED_STATUSES
    if not energy_only and phonons_available:
        check_harmonic_sidecar(model, checks)
        # unreleased models without phonon settings (MatRIS v0.5.0) have nothing to pin
        if metadata.get("hyperparams", {}).get("evaluation", {}).get("phonons"):
            with checks.guard("Phonon displacement"):
                check_phonon_displacement(model, checks)

    clear_dry_run_outputs(artifact_path(model.artifact_dir))

    calc_spec = CALCULATORS.get(model)
    if calc_spec is not None and calc_spec.project is None and calc_spec.deps:
        # CPU hosts dry-run CPU builds, so also resolve the YAML's CUDA stack as-is;
        # worker models resolve their whole YAML stack on the worker's Python
        python, stack = (
            (calc_spec.worker_python, calc_spec.deps)
            if calc_spec.worker_python
            else ("3.14", calc_spec.runner_deps())
        )
        command = [
            *("uv", "pip", "compile", "-q", "-o", os.devnull, "-", "--python-version"),
            *(python, "--python-platform", "x86_64-manylinux_2_28"),
            *(f"--find-links={url}" for url in calc_spec.find_links),
        ]
        try:
            subprocess.run(
                command, check=True, cwd=ROOT, input="\n".join(stack), text=True
            )
        except (subprocess.CalledProcessError, OSError) as exc:
            checks.fail(f"model stack doesn't resolve for linux x86_64: {exc}")
        else:
            checks.ok("model stack resolves for linux x86_64")
    for task in ("discovery", "phonons", "diatomics"):
        if energy_only and task != "discovery":
            checks.skip(f"{task} test script check skipped (targets=E, no forces)")
            continue
        if task == "discovery" and (
            reason := ARCHIVED_DISCOVERY_MODELS.get(model.name)
        ):
            checks.skip(f"discovery is archived: {reason}")
            continue
        if task == "phonons" and not phonons_available:
            checks.skip("phonons shared runner check skipped (task unavailable)")
            continue

        if calc_spec is None:
            # nobody but the authors can run unreleased weights, and the leaderboard's
            # energy-only models predate the shared runner
            exempt = (
                task == "diatomics"
                or metadata["license"]["checkpoint"] == "unreleased"
                or (energy_only and metadata["lifecycle"] != "pending")
            )
            (checks.skip if exempt else checks.fail)(
                f"{task} shared runner unsupported: {model.name} has no ASE calculator "
                "in matbench_discovery/calculators.py. Discuss non-ASE inference with "
                "the maintainers first (see contributing.md)"
            )
            continue
        # the runner relaunches itself in the model's env
        runner = f"{ROOT}/scripts/run_{task}.py"
        command = ["uv", "run", runner, "--model", model.name, "--dry-run"]
        amd64 = calc_spec.project is not None
        try:
            subprocess.run(on_linux(command, amd64=amd64), check=True, cwd=ROOT)
        except (subprocess.CalledProcessError, OSError) as exc:
            checks.fail(f"Invalid shared {task} runner configuration: {exc}")
        else:
            checks.ok(f"{task} uses shared runner: scripts/run_{task}.py")

    return energy_only


def run_model_steps(
    title: str,
    steps: Sequence[tuple[str, bool, str]],
    model: Model,
    checks: Checklist,
    *,
    energy_only: bool,
) -> None:
    """Run model-specific commands, recording each result."""
    banner(title)
    model_args = ("--models", model.name)
    for label, needs_forces, args in steps:
        if needs_forces and energy_only:
            checks.skip(f"{label} skipped (targets=E, no forces)")
        elif run_cmd(*uv_run_args(args), *model_args):
            checks.ok(f"{label} completed")
        else:
            checks.fail(f"{label} failed")


def score_discovery(model: Model) -> dict[str, float]:
    """Unique-prototype leaderboard metrics and the full test set's count of missing
    predictions, of the scores the eval script writes.
    """
    metrics = eval_discovery.score(model)
    uniq_protos = metrics[TestSubset.uniq_protos]
    return {key: uniq_protos[key] for key in ("F1", "DAF", "MAE", "RMSE")} | {
        "missing": metrics[TestSubset.full_test_set][Key.missing_preds]
    }


def prepare_geometry(model: Model, *, check: bool) -> int:
    """Verify indexed predictions, or convert a submission to the indexed format and
    report the size of the stream and its index. A full run installs the conversion
    next to the original under indexed/<source sha256>/ and points the YAML at it,
    which drops any scores of the original. --check converts into a temp dir.
    """
    if (path := model.geo_opt_path) is None:
        raise ValueError(f"{model.label} has no metrics.geo_opt.pred_file")
    if needs_raw_files(model):
        with gzip.open(path) as file:  # compact_record checks the values
            if n_missing := sum("energy" not in json.loads(line) for line in file):
                raise ValueError(f"{n_missing} rows of {path} lack energy")
    geo = model.metrics["geo_opt"]
    # geo_opt_index_path also downloads and checks the sidecar; the walrus narrows it.
    if geo_index_ref(geo) and (index_path := model.geo_opt_index_path):
        verify_geo_opt_file(path)
        return os.path.getsize(path) + os.path.getsize(index_path)
    pred = geo["pred_file"]
    directory, _, basename = pred["name"].rpartition("/")
    # on the artifact cache's filesystem, so installing is an atomic hard link
    tmp_parent = None if check else os.path.dirname(path)
    with tempfile.TemporaryDirectory(dir=tmp_parent) as tmp_dir:
        out = f"{tmp_dir}/{basename}"
        index = compact_geo_opt_file(path, out, source_url=file_ref_url(pred))
        files = {"pred_file": out, "index_file": geo_index_path(out)}
        size = sum(map(os.path.getsize, files.values()))
        if check:
            return size
        folder = f"{directory}/indexed/{index['source_sha256']}"
        os.makedirs(artifact_path(folder), exist_ok=True)
        refs: dict[str, object] = {}
        for key, src in files.items():
            name = f"{folder}/{os.path.basename(src)}"
            try:
                os.link(src, artifact_path(name))
            except FileExistsError:  # installed by a rerun or a concurrent ingest
                if file_digest(artifact_path(name)) != file_digest(src):
                    raise ValueError(f"Stale conversion {name} of {path}") from None
            md5, n_bytes = figshare.get_file_hash_and_size(src)
            refs[key] = make_file_ref(name, size=n_bytes, md5=md5)
        refs["format_version"] = GEO_OPT_SCHEMA
        # Scores of the original no longer describe the referenced bytes.
        register_geometry(model.yaml_path, refs, expected_pred=pred)
    vars(model).pop("metadata", None)
    print(f"Converted {pred['name']} into {folder}")
    return size


def score_geo_opt(model: Model) -> dict[str, object]:
    """Score a subset of the checked file without updating the cache or YAML."""
    from matbench_discovery.wbm_symmetry import load_reference
    from scripts.evals import geo_opt

    geo_opt.analyze_model(
        model, load_reference(), debug_mode=GEO_OPT_CHECK_SIZE, write_debug=False
    )
    return {"max_structures": GEO_OPT_CHECK_SIZE}


def score_diatomics(model: Model) -> dict[str, object]:
    """Number of scored diatomic curves, their mean metrics and the count of valid
    vibrational-frequency fits.
    """
    scores = eval_diatomics.score(model)
    coverage = scores["vib_freq_coverage"]
    return {
        "curves": len(scores["metrics"]),
        **diatomic_metric_means(scores["metrics"]),
        "vib_freq_fits": f"{coverage['n_valid']}/{coverage['n_eligible']}",
    }


# --check scorers of every task, which write nothing to the repo. Discovery, phonons,
# MD and diatomics call the function their eval script scores with, so the two
# cannot drift.
CHECK_SCORERS: dict[str, Callable[[Model], Mapping[str, object]]] = {
    "discovery": score_discovery,
    "geo_opt": score_geo_opt,
    "phonons": eval_phonons.score,
    "md": eval_md.score,
    "diatomics": score_diatomics,
}


def score_in_memory(model: Model, checks: Checklist) -> None:
    """Score every submitted task like the eval scripts but without writing metrics."""
    banner("STEP 2: Scoring predictions in memory (writes nothing to the repo)")
    for task, scorer in CHECK_SCORERS.items():
        with checks.guard(f"{task} scoring failed"):
            if not task_files(model, task).get("pred_file"):
                continue  # missing and required already failed the checklist
            shown = (
                f"{key}={value:.4g}" if isinstance(value, float) else f"{key}={value}"
                for key, value in scorer(model).items()
            )
            checks.ok(f"{task} scored: {', '.join(shown)}")


def run_archive(models: Sequence[Model], checks: Checklist) -> None:
    """Archive model predictions to project Figshare articles for longevity, in one
    upload run so each task article publishes one new version for all models.
    """
    banner("STEP 4: Archiving prediction files")
    if run_cmd(
        *uv_run_args("scripts/upload_model_preds_to_figshare.py"),
        *("--models", *(model.name for model in models), "--no-interactive"),
    ):
        checks.ok("Prediction files archived to project figshare articles")
    else:
        checks.fail("Figshare archival failed")


def release_asset_digests() -> dict[str, str | None]:
    """Return each shared GitHub release asset's SHA-256 digest."""
    command = ("gh", "release", "view", "v1.0.0", "--json", "assets")
    # gh picks the repo from the working directory
    assets = json.loads(subprocess.check_output(command, cwd=ROOT))["assets"]
    return {asset["name"]: asset.get("digest") for asset in assets}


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
    for parity_type in ("energy", "kappa", "symmetry"):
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
                actual_digest = f"sha256:{file_digest(f'{ROOT}/{asset_path}')}"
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
    """Refresh site/src/figs/*.jsonl, then test.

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


def refresh_model_payloads(model: Model, checks: Checklist) -> None:
    """Expose the active roster to payload subprocesses, rolling back on failure."""
    path = model.yaml_path

    def replace_yaml(content: bytes) -> None:
        """Keep the original file mode and invalidate the in-process roster."""
        with atomic_output_path(path) as tmp, open(tmp, "wb") as file:
            file.write(content)
            shutil.copymode(path, tmp)
        vars(model).pop("metadata", None)

    with (
        file_lock(SITE_FIG_DATA),
        file_lock(path),
        tempfile.TemporaryDirectory(dir=SITE_FIG_DATA) as backup,
        ExitStack() as rollback,
    ):
        # Snapshot after evaluation and archival, which can both update the YAML.
        with open(path, "rb") as file:
            original = file.read()
        metadata = round_trip_yaml.load(original)
        vars(model).pop("metadata", None)
        if metadata["lifecycle"] != "pending":
            run_payload_refresh(checks, (model,))
            return
        metadata["lifecycle"] = "active"
        # also replaces a date copied from another model's YAML
        today = dt.datetime.now(dt.UTC).date().isoformat()
        metadata["dates"]["benchmark_added"] = today
        active = io.StringIO()
        round_trip_yaml.dump(metadata, active)
        replace_yaml(active.getvalue().encode())
        rollback.callback(replace_yaml, original)
        # Every model's votes change when a model joins the roster.
        for pattern in (
            f"{glob.escape(SITE_FIG_DATA)}/*.jsonl",
            f"{glob.escape(SITE_FIG_DATA)}/relaxation-*.json.gz",
            f"{glob.escape(ROOT)}/site/src/lib/parity/symmetry-parity-manifest.json",
        ):
            for payload in glob.iglob(pattern):
                rollback.callback(os.replace, shutil.copy2(payload, backup), payload)
        run_payload_refresh(checks, (model,))
        if not checks.n_failed:
            rollback.pop_all()


def main(argv: Sequence[str] | None = None) -> int:
    """Validate, evaluate, archive or refresh payloads for model submissions."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "models",
        nargs="*",
        type=Model.from_ref,
        help="Model enum names (several with --payloads-only or --archive-only)",
    )
    mode_group = parser.add_mutually_exclusive_group()
    for mode in (
        "check",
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
    models = args.models
    if len(models) > 1 and not (args.payloads_only or args.archive_only):
        parser.error(
            "multiple models are supported only with --payloads-only or --archive-only"
        )
    model = models[0] if models else None
    if model and (args.archive or args.archive_only):
        try:  # fail before hours of evals, not at upload time
            figshare.load_figshare_token()
        except ValueError as exc:
            parser.error(str(exc))
    if args.payloads_only:
        if not models and not args.full_roster:
            parser.error("full payload refresh requires --full-roster")
        with file_lock(SITE_FIG_DATA):
            run_payload_refresh(checks, models)
    elif args.publish_parity:
        publish_parity_assets(checks)
    elif model is None:
        parser.error("model is required unless --payloads-only or --publish-parity")
    elif args.archive_only:
        run_archive(models, checks)
    else:
        banner(f"{'Checking' if args.check else 'Ingesting'} submission {model.name}")
        energy_only = False
        # a YAML that violates the schema (e.g. `license: MIT`) can break any check
        with checks.guard("PR checklist"):
            energy_only = check_submission(model, checks)
            if not checks.n_failed and task_files(model, "geo_opt").get("pred_file"):
                size = prepare_geometry(model, check=args.check)
                checks.ok(f"Indexed geometry ready ({size / 1e6:.1f} MB)")
        if args.check and not checks.n_failed:
            score_in_memory(model, checks)
        elif not checks.n_failed:  # evals of an invalid submission only add noise
            run_model_steps(
                "STEP 2: Running evaluation scripts", EVAL_STEPS, model, checks,
                energy_only=energy_only,
            )  # fmt: skip
            if not checks.n_failed:
                run_model_steps(
                    "STEP 3: Generating per-model figures", FIG_STEPS, model, checks,
                    energy_only=energy_only,
                )  # fmt: skip
            if args.archive and not checks.n_failed:
                run_archive((model,), checks)
            elif args.archive:
                checks.skip("Archival skipped because an eval or figure step failed")
            if not checks.n_failed:
                refresh_model_payloads(model, checks)
                # after the refresh, which writes the symmetry parity assets
                if args.archive and not checks.n_failed:
                    publish_parity_assets(checks)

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
