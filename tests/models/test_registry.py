"""Model metadata schema, identity, registry, and runner guardrails."""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tomllib
from contextlib import nullcontext
from datetime import date, timedelta
from functools import cache
from glob import glob
from pathlib import PurePath, PurePosixPath
from typing import Any
from urllib.parse import unquote

import pytest
import yaml
from jsonschema import Draft7Validator, FormatChecker
from packaging.requirements import Requirement

from matbench_discovery import PKG_DIR, ROOT, artifact_path, file_digest
from matbench_discovery.calculators import CALCULATORS
from matbench_discovery.cost import cost_provenance_problems
from matbench_discovery.datasets import load_datasets
from matbench_discovery.enums import MODEL_KEY_PATTERN, MODELS_DIR, Model
from matbench_discovery.md import REFERENCE_THERMOSTATS
from matbench_discovery.model_yaml import iter_file_refs, validate_artifact_path
from scripts.ingest_model import (
    TASK_BACKFILL,
    missing_raw_files,
    missing_task_preds,
)
from tests.utils import import_repo_script

with open(f"{ROOT}/tests/model-schema.yml", encoding="utf-8") as file:
    MODEL_SCHEMA: dict[str, Any] = yaml.safe_load(file)

DATASETS = load_datasets()
MODEL_YAML_PATHS = sorted(glob(f"{MODELS_DIR}/[!_]*/[!_]*.yml"))
HYPERPARAMS_SCHEMA = MODEL_SCHEMA["definitions"]["Hyperparams"]["properties"]
with open(f"{PKG_DIR}/data-files.yml", encoding="utf-8") as file:
    DATA_FILE_URLS = {
        entry["url"]
        for entry in yaml.safe_load(file).values()
        if isinstance(entry, dict) and "url" in entry
    }
DATA_FILE_URLS |= {
    dataset["download_url"]
    for dataset in DATASETS.values()
    if dataset.get("download_url")
}


def validate_against_schema(
    instance: object, schema: dict[str, Any], label: str
) -> None:
    """Raise AssertionError when instance fails schema validation."""
    # without a format checker, jsonschema ignores `format: date` and `format: email`
    validator = Draft7Validator(schema, format_checker=FormatChecker())
    errors = sorted(validator.iter_errors(instance), key=lambda err: list(err.path))
    assert not errors, f"Schema validation failed for {label}:\n" + "\n".join(
        f"  - {'.'.join(str(part) for part in error.path)}: {error.message}"
        for error in errors
    )


@cache
def validate_model_yaml(yaml_path: str) -> dict[str, Any]:
    """Validate a model YAML against tests/model-schema.yml, returning its metadata."""
    with open(yaml_path, encoding="utf-8") as file:
        metadata = yaml.safe_load(file)
    validate_against_schema(metadata, MODEL_SCHEMA, yaml_path)
    return metadata


@pytest.mark.parametrize("yaml_path", MODEL_YAML_PATHS)
def test_model_yaml_schema_and_identity(yaml_path: str) -> None:
    """Each model YAML passes schema checks and uses canonical identity/paths."""
    # the schema enforces model_key's kebab-case pattern, so only check the family dir
    metadata = validate_model_yaml(yaml_path)
    model_key = metadata["model_key"]
    family_dir = os.path.basename(os.path.dirname(yaml_path))
    assert re.fullmatch(r"[a-z0-9]+(?:_[a-z0-9]+)*", family_dir)
    assert os.path.normpath(yaml_path) == os.path.normpath(
        f"{MODELS_DIR}/{family_dir}/{model_key}.yml"
    )
    # checkpoint_url must not point at a benchmark/training data file
    assert metadata["checkpoint_url"] not in DATA_FILE_URLS
    expected_artifact_dir = f"models/{family_dir}/{model_key}"
    for _key_path, ref_name in iter_file_refs(metadata):
        validate_artifact_path(ref_name, expected_artifact_dir)


@pytest.mark.parametrize(
    ("directory", "valid"),
    [
        ("models/mace/mace-mp-0", True),
        ("models/mace/mace-mp-0/harmonic/nested", True),
        ("models/mace/mace-mp-0/harmonic/..", True),
        ("models/mace/mace-mp-0/../other", False),
        ("models/mace/mace-mp-0/harmonic/../../other", False),
        ("models/mace/mace-mp-0-extra", False),
        ("../models/mace/mace-mp-0", False),
        ("/models/mace/mace-mp-0", False),
        ("C:/models/mace/mace-mp-0", False),
        (r"models/mace/mace-mp-0/harmonic\..\..\other", False),
    ],
)
def test_artifact_path_containment(directory: str, valid: bool) -> None:
    """Allow nested artifacts without accepting paths outside the model directory."""
    with nullcontext() if valid else pytest.raises(ValueError, match="must live"):
        validate_artifact_path(
            f"{directory}/2026-09-05-phonons-kappa-103-phonons.json.gz",
            "models/mace/mace-mp-0",
        )


def test_modeling_tasks_align_with_schema() -> None:
    """modeling-tasks.yml validates; its keys match metrics and test-set evidence."""
    tasks_path = f"{PKG_DIR}/modeling-tasks.yml"
    schema_path = f"{ROOT}/tests/modeling-tasks-schema.yml"
    with open(tasks_path, encoding="utf-8") as file:
        modeling_tasks = yaml.safe_load(file)
    with open(schema_path, encoding="utf-8") as file:
        validate_against_schema(modeling_tasks, yaml.safe_load(file), tasks_path)
    metrics_schema = MODEL_SCHEMA["properties"]["metrics"]
    assert set(modeling_tasks) - {"cps"} == set(metrics_schema["properties"])
    evidence = MODEL_SCHEMA["definitions"]["TestSetEvidence"]["properties"]
    assert set(modeling_tasks) - {"cps"} == set(evidence["tasks"]["items"]["enum"])


def test_datasets_yaml_is_valid_and_packaged() -> None:
    """Dataset metadata validates and ships in wheels."""
    # load_datasets() reads it from the installed package, so the wheel must ship it.
    # uv_build wheels contain the whole module dir minus source-/wheel-exclude
    # (source-include only affects sdists), so check location and excludes.
    with open(f"{ROOT}/pyproject.toml", "rb") as file:
        backend = tomllib.load(file)["tool"]["uv"]["build-backend"]
    module_dir = os.path.join(ROOT, backend["module-root"], backend["module-name"])
    assert os.path.samefile(PKG_DIR, module_dir)
    # exclude globs use forward slashes; relpath gives backslashes on Windows
    rel_paths = [
        os.path.relpath(f"{PKG_DIR}/datasets.yml", base).replace(os.sep, "/")
        for base in (ROOT, os.path.join(ROOT, backend["module-root"]))
    ]
    excludes = backend.get("source-exclude", []) + backend.get("wheel-exclude", [])
    assert not [
        (rel_path, glob)
        for rel_path in rel_paths
        for glob in excludes
        if PurePosixPath(rel_path).full_match(glob)
        or PurePosixPath(rel_path).full_match(f"**/{glob}")
    ]
    with open(f"{ROOT}/tests/dataset-schema.yml", encoding="utf-8") as file:
        schema = yaml.safe_load(file)
    for key in ("person", "http_url", "license_enum"):
        schema["definitions"][key] = MODEL_SCHEMA["definitions"][key]
    validate_against_schema(
        {
            key: {
                field: value.isoformat() if isinstance(value, date) else value
                for field, value in dataset.items()
            }
            for key, dataset in DATASETS.items()
        },
        schema,
        "matbench_discovery/datasets.yml",
    )
    for dataset in DATASETS.values():
        assert set(dataset.get("contains", [])) <= set(DATASETS)
    slug_schema = schema["definitions"]["dataset"]["properties"]["slug"]
    for dataset_key, slug in (
        ("MP 2022", "mp-2022"),
        ("MAD-1.6", "mad-1.6"),
        ("MDR-MP PBE ω_q", "mdr-mp-pbe-ω-q"),
    ):
        validate_against_schema(slug, slug_schema, dataset_key)
    with pytest.raises(AssertionError, match="n_structures"):
        validate_against_schema({"MP 2022": {"n_structures": -1}}, schema, "MP 2022")


def test_relaxation_schema_matches_relaxation() -> None:
    """Both schemas' struct_optimizer and cell_filter enums accept exactly what
    relaxation resolves, except PreconLBFGS for phonons, which have no max_stress.
    """
    from matbench_discovery.relaxation import (
        CELL_FILTERS,
        CUSTOM_OPTIMIZER,
        NO_CELL_FILTER,
        OPTIMIZERS,
    )

    geo_opt = HYPERPARAMS_SCHEMA["evaluation"]["properties"]["geo_opt"]
    phonons = MODEL_SCHEMA["definitions"]["PhononSettings"]
    for schema, optimizers in (
        (geo_opt, {*OPTIMIZERS, CUSTOM_OPTIMIZER}),
        (phonons, OPTIMIZERS.keys() - {"PreconLBFGS"}),
    ):
        assert set(schema["properties"]["struct_optimizer"]["enum"]) == optimizers
        schema_values = schema["properties"]["cell_filter"]["enum"]
        assert set(schema_values) == {*CELL_FILTERS, NO_CELL_FILTER, None}


PRECON_NO_STRESS = {
    "struct_optimizer": "PreconLBFGS",
    "cell_filter": "FrechetCellFilter",
    "max_force": 0.02,
    "max_steps": 500,
}


@pytest.mark.parametrize(
    ("test_task", "lifecycle", "evaluation", "valid"),
    [
        ("IS2RE-SR", "pending", {"geo_opt": {"struct_optimizer": "custom"}}, True),
        ("IS2RE-SR", "pending", {}, False),
        # the flat layout from before the geo_opt block
        (
            "IS2RE-SR",
            "active",
            {"geo_opt": {"struct_optimizer": "custom"}, "max_force": 0.05},
            False,
        ),
        ("IS2RE", "active", {"phonon": {}}, False),  # misspelled task
        ("IS2RE-SR", "deprecated", {}, True),
        ("IS2RE", "active", {}, True),
        # ASE optimizers need all their settings, custom relaxations have none
        (
            "IS2RE-SR",
            "active",
            {"geo_opt": {"struct_optimizer": "FIRE", "max_steps": 5}},
            False,
        ),
        # PreconLBFGS needs a stress limit if the cell relaxes
        ("IS2RE-SR", "active", {"geo_opt": PRECON_NO_STRESS}, False),
        (
            "IS2RE-SR",
            "active",
            {"geo_opt": PRECON_NO_STRESS | {"max_stress": 0.1}},
            True,
        ),
        (
            "IS2RE-SR",
            "active",
            {"geo_opt": PRECON_NO_STRESS | {"cell_filter": None}},
            True,
        ),
        (
            "IS2RE-SR",
            "active",
            {"geo_opt": {"struct_optimizer": "custom", "max_steps": 5}},
            False,
        ),
    ],
)
def test_relaxing_models_state_their_settings(
    test_task: str, lifecycle: str, evaluation: dict[str, Any], valid: bool
) -> None:
    """The schema requires complete relaxation settings of models that relax."""
    metadata = Model["mace_mp_0"].metadata | {
        "test_task": test_task,
        "lifecycle": lifecycle,
        "hyperparams": {"evaluation": evaluation},
        "notes": {"evaluation": "Relaxed with its own procedure."},
    }
    validator = Draft7Validator(MODEL_SCHEMA)
    assert validator.is_valid(metadata) is valid
    # a custom relaxation must be described, ASE settings speak for themselves
    described = "custom" not in str(evaluation)
    assert validator.is_valid(metadata | {"notes": {}}) is (valid and described)


@pytest.mark.parametrize(
    "unreleased",
    [
        {"repo": None},
        {"checkpoint_url": None},
        {"license": {"code": "unreleased", "checkpoint": "MIT"}},
        {"license": {"code": "MIT", "checkpoint": "unreleased"}},
    ],
)
def test_leaderboard_models_are_public(unreleased: dict[str, Any]) -> None:
    """Submissions and active models need public code and weights, others don't."""
    validator = Draft7Validator(MODEL_SCHEMA)
    metadata = Model["mace_mp_0"].metadata | unreleased
    for lifecycle, valid in (
        ("pending", False),
        ("active", False),
        ("deprecated", True),
    ):
        assert validator.is_valid(metadata | {"lifecycle": lifecycle}) is valid


@pytest.mark.parametrize(
    ("section", "key", "valid", "invalid"),
    [
        (
            "architecture",
            "radial_basis",
            ["16 Bessel", "64 Gaussian(r_min=0, r_max=5)"],
            ["Bessel", "16", 16, "0 Bessel", "16 bessel", "Bessel 16", "8 Bessel()"],
        ),
        (
            "architecture",
            "envelope",
            ["Bump", "Polynomial(p=6)"],
            ["Polynomial(6)", "Polynomial - p=6", "poly_cut"],
        ),
        (
            "architecture",
            "channels",
            [128, "128x0e+64x1o", "128x0+64x1", ["128x0e", "128x0e+64x1o"]],
            [0, "128", "128x0e + 64x1o", "128x0e+", ["128x0e"], [128, 64]],
        ),
        ("architecture", "lmax", [], [3]),
        (
            "training",
            "optimizer",
            ["AdamW", "AdamW(weight_decay=1e-5) + Muon(weight_decay=0.001)"],
            ["adamw", "AdamW+Muon", "AdamW + ", "AdamW(wd)", "AdamW(a=1,b=2)"],
        ),
        (
            "training",
            "learning_rate_schedule",
            ["WSD", "ReduceLROnPlateau(factor=0.5, min_lr=1e-6)"],
            ["onecycle", "LinearLR - start_factor=1.0", "WSD(warmup, stable)"],
        ),
        (
            "training",
            "loss",
            ["MAE", "MAE, L2MAE", "MAE energy, Huber(delta=0.01/0.004) force"],
            ["l1", "MAE/L2MAE", "MAE forces", "MAE energy,", "MAE, L2MAE force"],
        ),
        (
            "training",
            "loss_weights",
            [{"energy": 1, "force": 0.0, "stress": 0.1}],
            [{}, {"forces": 1}, {"energy": "20"}, {"energy": -1}],
        ),
        (
            "training",
            "gradient_clip",
            ["100 norm", "0.5 value", "1e-4 norm"],
            [100, "100", "norm", "100 l2"],
        ),
        # PyYAML reads 1e-3 without a decimal point as a string
        ("training", "learning_rate", [0.001], ["1e-3", 0]),
        ("training", "weight_decay", [], [0.001]),
        ("upstream_config", "parity", [False], []),
        ("upstream_config", "weight_decay", [], [0.001]),
    ],
)
def test_shared_hyperparams_have_one_spelling(
    section: str, key: str, valid: list[Any], invalid: list[Any]
) -> None:
    """The schema takes only shared hyperparameter keys in their compact format."""
    schema = {"$ref": "#/definitions/Hyperparams"} | {
        "definitions": MODEL_SCHEMA["definitions"]
    }
    validator = Draft7Validator(schema)
    accepted = [
        value
        for value in valid + invalid
        if validator.is_valid({section: {key: value}})
    ]
    assert accepted == valid


def test_upstream_config_rejects_shared_hyperparams() -> None:
    """Every architecture and training key is banned from the free-form section."""
    banned = HYPERPARAMS_SCHEMA["upstream_config"]["propertyNames"]["not"]["enum"]
    shared = {
        *HYPERPARAMS_SCHEMA["architecture"]["properties"],
        *HYPERPARAMS_SCHEMA["training"]["properties"],
    }
    assert shared <= set(banned)


def test_model_registry_identity() -> None:
    """Model YAMLs, enum members, registries, and family dirs stay aligned."""
    yaml_paths = [
        yaml_path
        for yaml_path in MODEL_YAML_PATHS
        if validate_model_yaml(yaml_path).get("lifecycle") != "aborted"
    ]
    enum_paths = sorted(model.yaml_path for model in Model)
    assert sorted(map(os.path.normpath, yaml_paths)) == sorted(
        map(os.path.normpath, enum_paths)
    )

    model_keys = {model.key for model in Model}
    for model in Model:
        # canonical keys resolve back to their own member (CLI and site lookups)
        assert Model.from_ref(model.key) is model
        # derived from the YAML path, so this also pins file name and family
        assert model.artifact_dir == f"models/{model.family}/{model.key}"
        if model.metadata["lifecycle"] == "superseded":
            assert model.metadata["superseded_by"] in model_keys

    registry_keys = set(CALCULATORS)
    assert registry_keys - {"emt"} <= Model.__members__.keys()
    # pending submissions own their family directory before ingestion activates them
    active_families = {
        model.family
        for model in Model
        if model.metadata["lifecycle"] in {"pending", "active"}
    }
    # normpath: Windows globs may end in `\`; basename of a trailing-sep path is "".
    model_dir_families = {
        os.path.basename(os.path.normpath(path))
        for path in glob(f"{MODELS_DIR}/[!_]*/")
    }
    # Families intentionally without an active Model enum entry.
    inactive_only_families = {"alignn", "bowsr", "gnome", "gxtnet"}
    assert active_families | inactive_only_families == model_dir_families
    assert active_families.isdisjoint(inactive_only_families)


@pytest.mark.parametrize(
    ("model_key", "is_valid"),
    [
        ("model", True),
        ("model-1", True),
        ("model.1", True),
        ("Uppercase-model", False),
        ("model+plus", False),
        ("model..1", False),
        ("double--hyphen", False),
        ("equiformer_v3_mp", False),
        ("foo_bar", False),
    ],
)
def test_model_key_schema_requires_canonical_keys(
    model_key: str, is_valid: bool
) -> None:
    """Schema and Model registry accept only canonical lowercase kebab-case keys."""
    pattern = MODEL_SCHEMA["properties"]["model_key"]["pattern"]
    assert pattern == f"^{MODEL_KEY_PATTERN.pattern}$"
    assert bool(re.search(pattern, model_key)) is is_valid


def test_links_into_repo_exist() -> None:
    """Links to files on this repo's main branch point to files in this checkout, so
    moving a file can't break them.
    """
    link = r"https://github\.com/janosh/matbench-discovery/(blob|tree|raw)/main/"
    cmd = ("git", "grep", "-hoE", link + r"[^][ \"'`<>(){}$|#?]+")
    cmd += ("--", ":!changelog.md", ":!site/src/figs")
    links = subprocess.check_output(cmd, cwd=ROOT, encoding="utf-8").split()
    paths = {unquote(url.split("/main/")[1]).rstrip(".,/") for url in links}
    assert len(paths) > 10
    assert {path for path in paths if not os.path.exists(f"{ROOT}/{path}")} == set()


def test_no_per_model_scripts() -> None:
    """Models run through the shared runners, so only the baselines trained in this repo
    and the TensorFlow worker have scripts.
    """
    scripts = glob(f"{MODELS_DIR}/**/*.py", recursive=True)
    assert {
        PurePath(os.path.relpath(path, MODELS_DIR)).as_posix() for path in scripts
    } == {
        "alignn/train_alignn.py",
        "cgcnn/train_cgcnn.py",
        "tf_worker.py",
        "voronoi_rf/featurizer.py",
        "voronoi_rf/train_test_voronoi_rf.py",
        "voronoi_rf/voronoi_featurize_dataset.py",
        "wrenformer/train_wrenformer.py",
    }


@pytest.mark.parametrize(
    ("task", "model", "error"),
    [
        *(
            (task, "mace_mp_0", "--write-yaml is incompatible with --dry-run")
            for task in ("diatomics", "discovery", "md", "phonons")
        ),
        *(
            (task, "emt", "emt has no YAML")
            for task in ("diatomics", "discovery", "md")
        ),
        ("phonons", "emt", "see --list-models"),  # rejects emt in every mode
    ],
)
def test_shared_runners_reject_unusable_write_yaml(
    task: str,
    model: str,
    error: str,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Shared runners reject --write-yaml with --dry-run or the emt debug model."""
    runner = import_repo_script(f"run_{task}", f"scripts/run_{task}.py")
    argv = ["--model", model, "--write-yaml"]
    if model != "emt":
        argv.append("--dry-run")
    if task in {"discovery", "phonons"}:
        argv.append("--merge-shards")  # their YAML writes are merge-only
    monkeypatch.setattr(sys, "argv", [f"run_{task}", *argv])
    with pytest.raises(SystemExit, match="2"):
        runner.main()
    assert error in capsys.readouterr().err


def test_runnable_models_have_complete_shared_settings() -> None:
    """Every calculator-backed model has parseable relaxation and phonon settings."""
    from matbench_discovery.discovery import RelaxationSettings
    from matbench_discovery.phonons.pipeline import PhononSettings

    configured_models = {
        model.name
        for model in Model
        if model.metadata.get("hyperparams", {}).get("evaluation", {}).get("phonons")
    }
    unreleased = {
        model.name
        for model in Model
        if model.metadata["license"]["checkpoint"] == "unreleased"
    }
    # models without released weights keep the phonon settings they recorded
    assert set(CALCULATORS) - {"emt"} <= configured_models
    assert configured_models - set(CALCULATORS) <= unreleased
    for model_name in CALCULATORS:
        model = "emt" if model_name == "emt" else Model[model_name]
        assert isinstance(RelaxationSettings.from_model(model), RelaxationSettings)
    for model_name in configured_models:
        model = Model[model_name]
        assert isinstance(PhononSettings.from_model(model), PhononSettings)
        # explicit so a protocol-default change can't relabel recorded kappa runs
        phonon_settings = model.metadata["hyperparams"]["evaluation"]["phonons"]
        assert "displacement_distance" in phonon_settings, f"{model} must pin it"

    prediction_models = {
        model.name
        for model in Model
        if model.metrics.get("phonons", {}).get("kappa_103")
    }
    assert prediction_models - configured_models == {"matris_v050_mptrj"}


def test_overlapping_training_sets_are_flagged() -> None:
    """Models trained on a dataset with test_overlap flag those tasks."""
    unflagged = {}
    for model in Model:
        flagged = {
            task
            for entry in model.metadata.get("test_set_informed", [])
            for task in entry["tasks"]
        }
        for key in model.metadata["training_sets"]:
            if missing := set(DATASETS[key].get("test_overlap", [])) - flagged:
                unflagged[model.name, key] = missing
    assert not unflagged, f"add test_set_informed entries: {unflagged}"


def test_active_models_complete_every_task() -> None:
    """Active models submit every task by ingestion's rule (missing_task_preds)."""
    missing = {
        (model.name, task)
        for model in Model.active()
        for task in missing_task_preds(model)
    }
    assert missing == TASK_BACKFILL, (
        f"submit predictions for {sorted(missing - TASK_BACKFILL)}; "
        f"drop backfilled {sorted(TASK_BACKFILL - missing)} from TASK_BACKFILL"
    )


def test_submissions_follow_the_rules() -> None:
    """Pending submissions, and the YAML that contributing.md has them copy, cover every
    task and answer test_set_informed. Submissions also need raw files to rescore from.
    """
    with open(f"{ROOT}/contributing.md", encoding="utf-8") as file:
        [example] = re.findall(
            r"Copy a recent model YAML \(e\.g\. \[`(.+?)\.yml`\]", file.read()
        )
    for model in Model:
        missing = missing_raw_files(model)
        assert not missing, f"{model.name} lacks {missing}: see contributing.md"
        if model.metadata["lifecycle"] == "pending" or model.key == example:
            assert not missing_task_preds(model), f"{model.name} lacks predictions"
            informed = model.metadata.get("test_set_informed")
            assert isinstance(informed, list), f"{model.name}: see contributing.md"


@pytest.mark.parametrize("model", Model.active())
def test_active_model_metadata_policy(model: Model) -> None:
    """Active model metadata follows ordering and length policies."""
    training_sets = model.metadata["training_sets"]
    training_set_keys = set(training_sets)
    assert training_set_keys <= set(DATASETS), f"Invalid training set: {training_sets}"
    expected_order = [key for key in DATASETS if key in training_set_keys]
    assert training_sets == expected_order

    assert model.metadata["pr_url"], f"{model.label} lacks pr_url"
    assert model.metadata["dates"]["benchmark_added"], (
        f"{model.label} lacks benchmark_added"
    )
    assert 3 <= len(model.label) <= 50
    model_version = model.metadata["model_version"]
    assert model_version is None or 1 <= len(model_version) <= 40
    assert len(model.metadata["authors"]) <= 30


def test_active_discovery_models_have_runners() -> None:
    """Active models with forces run in the shared runner."""
    missing = {
        model.name
        for model in Model.active()
        if model.metrics.get("discovery", {}).get("pred_file")
        and model.metadata["targets"] != "E"
        and model.name not in CALCULATORS
    }
    assert not missing, f"discovery results but no shared runner: {missing}"


def test_environment_package_names_are_lowercase() -> None:
    """Dependency names use PEP 503's lowercase spelling (pip ignores case)."""
    uppercase = {
        model.name: name
        for model in Model
        for dep in (model.metadata.get("environment") or {}).get("dependencies", [])
        if (name := Requirement(dep).name) != name.lower()
    }
    assert not uppercase, f"lowercase these package names: {uppercase}"


@pytest.mark.parametrize("model", list(Model), ids=lambda model: model.name)
def test_yaml_cost_matches_local_artifact(model: Model) -> None:
    """YAML cost blocks equal their local artifact's recorded cost (no downloads)."""
    problems = cost_provenance_problems(model.metrics)
    assert not problems, f"{model.name} YAML cost vs artifact:\n" + "\n".join(problems)
    # an estimated cost's YAML comment names the timed part it extrapolates from, or
    # the measured time if a run on a shared GPU allows no estimate
    with open(model.yaml_path, encoding="utf-8") as file:
        for line in file:
            if not re.search(r"source:\s*['\"]?estimated", line):
                continue
            timed = re.search(
                r"# extrapolated from (1,000 sampled structures"
                r"(, incl\. compilation)? \(±\d+(\.\d)?%\)"
                r"|the first 4,000 of 20,000 steps)$",
                line,
            )
            assert timed or re.search(r"# measured [\d.]+ s on a shared GPU$", line)
            # fails on a cost split over lines, which could hide its run time
            cost = yaml.safe_load(line)["cost"]
            assert ("run_time_sec" in cost) is bool(timed), line


def definition_errors(definition: str, instance: dict[str, Any]) -> list[str]:
    """Error messages of ``instance`` against one model-schema definition."""
    schema = MODEL_SCHEMA["definitions"][definition] | {
        "definitions": MODEL_SCHEMA["definitions"]
    }
    return [err.message for err in Draft7Validator(schema).iter_errors(instance)]


@pytest.mark.parametrize(
    ("definition", "invalid"),
    [
        ("DiscoveryMetricsSet", {"Precision": 57.6}),
        ("DiscoveryMetricsSet", {"MAE": -0.1}),
        ("DiscoveryMetricsSet", {"FP": -1}),
        ("GeoOptMetrics", {"rmsd_auc": 74}),
        ("MdMetrics", {"n_systems": 0}),
        ("DiatomicsMetrics", {"tortuosity": 0.5}),
        ("person", {"orcid": "https://example.com"}),
    ],
)
def test_schema_rejects_impossible_values(
    definition: str, invalid: dict[str, object]
) -> None:
    """Metrics out of their range and malformed people fail validation."""
    [(key, value)] = invalid.items()
    schema = MODEL_SCHEMA["definitions"][definition]["properties"][key]
    validator = Draft7Validator(schema | {"definitions": MODEL_SCHEMA["definitions"]})
    assert not validator.is_valid(value)


RUNNER_COST = (
    {"source": "runner", "hardware": "NVIDIA H200", "device": "cuda"}
    | {"dtype": "float64", "acceleration": ["cuequivariance"], "n_processes": 17}
    | {"run_time_sec": 1.5, "load_time_sec": 0.0}
    | {"max_rss_gb": 2.0, "max_gpu_mem_gb": 1.0}
)


@pytest.mark.parametrize(
    ("cost", "valid"),
    [
        (RUNNER_COST, True),
        ({"source": "author_reported", "hardware": "NVIDIA A100"}, True),
        ({"source": "estimated", "hardware": "NVIDIA A100", "run_time_sec": 1.0}, True),
        ({"source": "retimed", "hardware": "NVIDIA A100", "run_time_sec": 1.0}, True),
        ({"source": "retimed", "hardware": "NVIDIA A100"}, False),
        ({"source": "guessed", "hardware": "NVIDIA H200"}, False),
        # measured cost needs its tag and hardware
        ({"hardware": "NVIDIA H200", "run_time_sec": 1.0}, False),
        ({"source": "runner", "run_time_sec": 1.0}, False),
        ({**RUNNER_COST, "run_time_sec": 0}, False),
        ({**RUNNER_COST, "acceleration": ["warp_drive"]}, False),
    ],
)
@pytest.mark.parametrize(
    "definition", ["MdMetrics", "DiatomicsMetrics", "DiscoveryMetrics", "HarmonicRun"]
)
def test_cost_block_schema(
    cost: dict[str, object], valid: bool, definition: str
) -> None:
    """Cost mappings need a known source, hardware and positive run times."""
    instance = {"cost": cost}
    if definition == "HarmonicRun":
        instance |= {"phonon_file": {"name": "a"}, "run_info_file": {"name": "b"}}
    errors = definition_errors(definition, instance)
    assert (not errors) is valid, errors


KAPPA_METRICS = dict.fromkeys(
    ("κ_SRME", "κ_SRE", "κ_SRD", "κ_failure_rate", "imaginary_mode_rate"), 0.1
) | {"spectrum_w1": 0.2}


@pytest.mark.parametrize("missing", ["format_version", "index_file", "pred_file", None])
def test_geo_opt_schema_companions(missing: str | None) -> None:
    """An indexed geometry needs its version, index and prediction reference."""
    section = {
        "format_version": 2,
        "pred_file": {"name": "structures.jsonl.gz"},
        "index_file": {"name": "structures-index.json.gz"},
    }
    if missing:
        del section[missing]
    assert bool(definition_errors("GeoOptMetrics", section)) == bool(missing)
    assert definition_errors("GeoOptMetrics", section | {"pred_file": None})


def test_kappa_schema_rejects_duplicate_harmonic_refs() -> None:
    """Harmonic artifacts sit beside pred_file or in kappa_103.harmonic, never both."""
    harmonic = {
        "phonon_file": {"name": "a"},
        "run_info_file": {"name": "b"},
        "cost": {"source": "runner", "hardware": "NVIDIA H200"},
    }
    assert not definition_errors("KappaMetrics", KAPPA_METRICS | {"harmonic": harmonic})
    assert definition_errors(
        "KappaMetrics",
        KAPPA_METRICS | {"harmonic": harmonic, "phonon_file": {"name": "c"}},
    )


@pytest.mark.parametrize(
    ("notes", "valid"),
    [
        ({"description": "a", "training": "b", "evaluation": "c"}, True),
        ({"limitations": "a", "reproducibility": "b", "html": {"training": "c"}}, True),
        ({"data_leakage": "a"}, False),
        ({"description": "a", "long": "b"}, False),
        ({"training": 1}, False),
    ],
)
def test_notes_schema_allows_only_fixed_keys(
    notes: dict[str, object], valid: bool
) -> None:
    """Model notes accept only the fixed Markdown section keys."""
    errors = definition_errors("Notes", notes)
    assert (not errors) is valid, errors


@pytest.mark.parametrize(
    ("task_meta", "with_results", "valid"),
    [
        ({"status": "not_available", "reason": "weights unreleased"}, False, True),
        ({"status": "pending", "reason": "running"}, False, True),
        ({"status": "partial", "reason": "subset"}, True, True),
        # explicit status overrides inference, so it can't hide results
        ({"status": "pending", "reason": "running"}, True, False),
        ({"status": "partial"}, False, False),
        ({"status": "not_applicable", "reason": ""}, False, False),
        ({"reason": "orphaned note"}, False, False),
        # complete is derived from results, never declared
        ({"status": "complete", "reason": "done"}, False, False),
    ],
)
@pytest.mark.parametrize(
    ("definition", "results"),
    [
        ("DiscoveryMetrics", {"pred_file": {"name": "a"}}),
        ("GeoOptMetrics", {"pred_file": {"name": "a"}}),
        ("DiatomicsMetrics", {"pred_file": {"name": "a"}}),
        ("MdMetrics", {"pred_file": {"name": "a"}}),
        ("PhononMetrics", {"kappa_103": KAPPA_METRICS}),
    ],
)
def test_task_status_schema(
    task_meta: dict[str, str],
    with_results: bool,
    valid: bool,
    definition: str,
    results: dict[str, object],
) -> None:
    """Task status is a reasoned exception note; only partial sits beside results."""
    errors = definition_errors(
        definition, task_meta | (results if with_results else {})
    )
    assert (not errors) is valid, errors


def test_md_metrics_cover_the_scored_systems() -> None:
    """No model keeps MD metrics averaged over another set of reference systems."""
    stale = {
        model.name: md.get("n_systems")
        for model in Model
        if "pred_file" in (md := model.metrics.get("md") or {})
        and md.get("n_systems") != len(REFERENCE_THERMOSTATS)
    }
    assert not stale, f"re-evaluate MD of {len(stale)} models: {stale}"


@pytest.mark.parametrize("model", Model, ids=str)
def test_published_metrics_are_consistent(model: Model) -> None:
    """Metrics that determine each other agree, so no value was edited by hand, left
    over from an older evaluation or copied from another model.
    """
    discovery = model.metrics.get("discovery") or {}
    # stable and unstable WBM materials
    for subset, n_stable, n_unstable in (
        ("full_test_set", 42_688, 214_275),
        ("unique_prototypes", 32_805, 182_683),
    ):
        if not (metrics := discovery.get(subset)):
            continue
        true_pos, false_pos = metrics["TP"], metrics["FP"]
        assert true_pos + metrics["FN"] == n_stable, subset
        assert false_pos + metrics["TN"] == n_unstable, subset
        n_total = n_stable + n_unstable
        precision = true_pos / (true_pos + false_pos)
        derived = {
            "F1": 2 * true_pos / (n_stable + true_pos + false_pos),
            "DAF": precision * n_total / n_stable,
            "Precision": precision,
            "Recall": true_pos / n_stable,
            "Accuracy": (true_pos + metrics["TN"]) / n_total,
        }
        # published with 3 decimals
        published = {key: metrics[key] for key in derived}
        assert published == pytest.approx(derived, rel=0, abs=5.01e-4), subset
        # errors are capped at 5 eV/atom, so RMSE^2 <= 5 MAE. Missing ones count as 5
        mae, rmse = metrics["MAE"], metrics["RMSE"]
        assert mae <= rmse <= (5 * (mae + 5e-4)) ** 0.5 + 5e-4, subset
        assert mae >= 5 * metrics["missing_preds"] / n_total - 5e-4, subset

    geo_opt = model.metrics.get("geo_opt") or {}
    if geo_opt.get("pred_file"):
        assert geo_opt["analysis_input_md5"] == geo_opt["pred_file"]["md5"]
        assert (
            geo_opt["symprec=1e-2"]["analysis_file"]
            == geo_opt["symprec=1e-5"]["analysis_file"]
        )
    for symprec in ("symprec=1e-2", "symprec=1e-5"):
        if symmetry := geo_opt.get(symprec):
            changes = ("decrease", "match", "increase", "lateral")
            total = sum(symmetry[f"symmetry_{change}"] for change in changes)
            assert total == pytest.approx(1, rel=0, abs=2.01e-4), symprec  # 4 roundings
            n_structures = symmetry["n_structures"]
            assert symmetry["n_symmetry_changes"] <= n_structures <= 256_963
            # a match either recovers a change that DFT makes or preserves the start
            change_rate = symmetry["n_symmetry_changes"] / n_structures
            match = change_rate * symmetry["symmetry_recovery"]
            match += (1 - change_rate) * symmetry["symmetry_preservation"]
            assert symmetry["symmetry_match"] == pytest.approx(match, rel=0, abs=1.1e-4)

    # averages over PhononDB's 103 materials: |mean error| <= mean |error|, which the
    # spectral error bounds from above, and rates are material counts
    if kappa := (model.metrics.get("phonons") or {}).get("kappa_103"):
        assert abs(kappa["κ_SRD"]) <= kappa["κ_SRE"] <= kappa["κ_SRME"]
        n_failed = kappa["κ_failure_rate"] * 103
        assert n_failed == pytest.approx(round(n_failed), rel=0, abs=103 * 5.01e-5)
        assert kappa["imaginary_mode_rate"] <= kappa["κ_failure_rate"]

    # Wasserstein distances bound differences of means
    md_metrics = model.metrics.get("md") or {}
    if "pressure_mae" in md_metrics:
        assert md_metrics["pressure_mae"] <= md_metrics["pressure_wasserstein"]

    if coverage := (model.metrics.get("diatomics") or {}).get("pbe_vib_freq_coverage"):
        n_without = len(coverage["failed_elements"]) + len(coverage["missing_elements"])
        assert coverage["n_valid"] + n_without == coverage["n_eligible"]


def test_paper_dates_match_arxiv_ids() -> None:
    """A linked arXiv paper came out in the month of its ID, or up to 5 days before."""
    for model in Model:
        if not (
            match := re.search(r"/(\d\d)(\d\d)\.\d+", model.metadata["paper"] or "")
        ):
            continue
        year, month = 2000 + int(match[1]), int(match[2])
        published = date.fromisoformat(model.metadata["dates"]["paper_published"])
        # papers submitted on the last days of a month get the next month's ID
        months = {
            (day.year, day.month) for day in (published, published + timedelta(5))
        }
        assert (year, month) in months, f"{model.name}: {published} vs {match[0]}"


def test_checkpoints_and_people_are_told_apart() -> None:
    """No two models link the same weights, and ORCID iDs are valid (their last digit
    is an ISO 7064 checksum) and belong to one person.
    """
    model_by_checkpoint: dict[str, str] = {}
    name_by_orcid: dict[str, str] = {}
    for model in Model:
        url = model.metadata["checkpoint_url"]
        if url:
            assert model_by_checkpoint.setdefault(url, model.name) == model.name, url
        for person in (
            *model.metadata["authors"],
            *model.metadata.get("trained_by", []),
        ):
            if not (orcid := person.get("orcid")):
                continue
            *digits, check_digit = orcid.rsplit("/", maxsplit=1)[-1].replace("-", "")
            total = 0
            for digit in digits:
                total = (total + int(digit)) * 2
            assert "0123456789X"[(12 - total) % 11] == check_digit, orcid
            name = person["name"]
            assert name_by_orcid.setdefault(orcid, name) == name, orcid


@pytest.mark.parametrize("model", Model, ids=str)
def test_reproducibility_run_files_match_md5(model: Model) -> None:
    """Repro runs never reuse pred_file and local run files match size/md5."""
    for section in (model.metrics.get(task) or {} for task in ("diatomics", "md")):
        for run in (section.get("reproducibility") or {}).get("runs", []):
            ref = run["file"]
            assert ref["name"] != section["pred_file"]["name"]
            if os.path.isfile(abs_path := artifact_path(ref["name"])):
                actual = (os.path.getsize(abs_path), file_digest(abs_path, "md5"))
                assert actual == (ref["size"], ref["md5"]), abs_path
