"""Tests for the unified resumable PhononDB kappa pipeline."""

from __future__ import annotations

import functools
import gzip
import json
import os
import sys
from dataclasses import asdict, replace
from pathlib import Path
from types import ModuleType, SimpleNamespace
from typing import TYPE_CHECKING, Any, cast
from unittest.mock import Mock, create_autospec

import numpy as np
import pandas as pd
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.optimize import BFGS, FIRE, LBFGS, GoodOldQuasiNewton
from phono3py.api_phono3py import Phono3py

from matbench_discovery import atomic_write_json, file_digest
from matbench_discovery.calculators import CalcModel
from matbench_discovery.enums import Key, Model
from matbench_discovery.phonons import force_sets, harmonic, pipeline, relax
from matbench_discovery.phonons import thermal_conductivity as ltc
from matbench_discovery.phonons.adapters import PhononAdapter
from matbench_discovery.phonons.pipeline import (
    DRY_RUN_MAX_FC3_EVALUATIONS,
    KAPPA_PROTOCOL,
    PHONON_MANIFEST_FILE,
    KappaComputation,
    KappaRecord,
    PhononSettings,
    calc_kappa_for_structure,
    checkpoint_digest,
    kappa_source_paths,
    merge_kappa_shards,
    read_kappa_record,
    record_path,
    run_kappa_shard,
    stream_phonon_artifact,
    write_kappa_artifacts,
)
from matbench_discovery.relaxation import OPTIMIZERS, ExpPreconLBFGS, resolve_optimizer
from tests.utils import make_force_set, make_harmonic_record, patch_model_metadata

if TYPE_CHECKING:
    from ase.calculators.calculator import Calculator


class ComputationStub:
    """Return deterministic successful calculations while counting invocations."""

    def __init__(self) -> None:
        """Initialize an empty call log."""
        self.material_ids: list[str] = []
        self.settings: list[PhononSettings] = []
        self.max_fc3_evaluations: list[int | None] = []

    def __call__(
        self,
        *,
        atoms: Atoms,
        calculator: Calculator,
        settings: PhononSettings,
        adapter: PhononAdapter,
        log_file: str | None = None,
        max_fc3_evaluations: int | None = None,
    ) -> KappaComputation:
        """Return one normalized result and optional force sets."""
        del calculator, adapter, log_file
        material_id = str(atoms.info[Key.mat_id])
        self.material_ids.append(material_id)
        self.settings.append(settings)
        self.max_fc3_evaluations.append(max_fc3_evaluations)
        result = {
            str(Key.mat_id): material_id,
            str(Key.formula): atoms.get_chemical_formula(),
            str(Key.has_imag_ph_modes): False,
            str(Key.kappa_tot_rta): [[1, 2, 3, 4, 5, 6]],
            "errors": [],
            "error_traceback": [],
        }
        forces = make_force_set(len(atoms)) if settings.save_forces else None
        return KappaComputation(
            result=result,
            forces=forces,
            error=None,
            phonons=make_harmonic_record(len(atoms)),
        )


@pytest.fixture
def cu_atoms() -> Atoms:
    """Fcc Cu that dynamically stable EMT runs through every kappa stage in ~0.1 s."""
    atoms = bulk("Cu", "fcc", a=3.615)
    atoms.info |= {
        Key.mat_id: "mp-30",
        "fc2_supercell": 2 * np.eye(3),
        "fc3_supercell": np.eye(3),
        "q_point_mesh": (4, 4, 4),  # 64 regular-grid points vs 89 BZ-grid points
    }
    return atoms


def make_atoms_by_id() -> dict[str, Atoms]:
    """Build a small insertion-ordered structure mapping with varied costs."""
    atoms_by_id = {}
    for material_idx, n_atoms in enumerate((1, 4, 2, 3)):
        atoms = Atoms("H" * n_atoms, positions=np.zeros((n_atoms, 3)))
        material_id = f"mp-{material_idx}"
        atoms.info[Key.mat_id] = material_id
        atoms_by_id[material_id] = atoms
    return atoms_by_id


# per-process runtime provenance (load_calculator shape) of the stub
KAPPA_TEST_RUNTIME = (
    {"cost_source": "runner", "backend": "none", "device": "cpu"}
    | {"hardware": "test hardware", "acceleration": [], "load_time_sec": 2.0}
    | {"n_processes": 1, "versions": {"ase": "test"}}
)


@pytest.fixture
def shard_env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SimpleNamespace:
    """Provide a deterministic dataset, calculator, computation, and shard path."""
    dataset_path = f"{tmp_path}/phonondb.extxyz"
    with open(dataset_path, mode="w", encoding="utf-8") as file:
        file.write("test dataset identity")
    computation = ComputationStub()
    monkeypatch.setattr(pipeline, "calc_kappa_for_structure", computation)
    atoms_by_id = make_atoms_by_id()
    calculator = cast("Calculator", object())
    shard_dir = f"{tmp_path}/shards"

    def run(
        *,
        settings: PhononSettings,
        shard_index: int = 0,
        n_shards: int = 1,
        retry_failures: bool = False,
        dry_run: bool = False,
        checkpoint: str | None = None,
        dtype: str = "float64",
        model: CalcModel = "emt",
    ) -> tuple[KappaRecord, ...]:
        """Run one shard with the shared deterministic test environment."""
        return run_kappa_shard(
            calculator=calculator,
            model=model,
            atoms_by_id=atoms_by_id,
            dataset_path=dataset_path,
            shard_dir=shard_dir,
            shard_index=shard_index,
            n_shards=n_shards,
            settings=settings,
            retry_failures=retry_failures,
            dry_run=dry_run,
            checkpoint=checkpoint,
            dtype=dtype,
            device="cpu",
            runtime=KAPPA_TEST_RUNTIME,
        )

    return SimpleNamespace(
        dataset_path=dataset_path,
        atoms_by_id=atoms_by_id,
        computation=computation,
        calculator=calculator,
        shard_dir=shard_dir,
        run=run,
    )


def test_phonon_settings_validate_and_canonicalize(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Sparse versioned settings use defaults and keep exact ASE names."""
    model = Model["mace_mp_0"]
    raw_settings = {
        "protocol": KAPPA_PROTOCOL,
        "struct_optimizer": "GOQN",
        "cell_filter": "none",
    }

    def load_settings(kappa_settings: dict[str, str]) -> PhononSettings:
        """Read the settings from the model's YAML metadata."""
        evaluation = {"evaluation": {"phonons": kappa_settings}}
        patch_model_metadata(monkeypatch, model, {"hyperparams": evaluation})
        return PhononSettings.from_model(model)

    settings = load_settings(raw_settings)
    # defaults include the 0.03 Å PhononDB-PBE displacements and raw force sets
    assert settings == PhononSettings(
        struct_optimizer="GOQN",
        cell_filter=None,
        displacement_distance=0.03,
        temperatures=(300.0,),
        is_plusminus="auto",
        save_forces=True,
    )
    # manifests of finished runs store this digest
    assert PhononSettings().digest == (
        "56fd6a9572f34d73a02291773ad6cf0d8f2c59695002c4aed6c9c1807572991f"
    )

    # literal map: iterating OPTIMIZERS alone would pass a mix-up like "BFGS": FIRE
    expected = {
        "FIRE": FIRE,
        "BFGS": BFGS,
        "LBFGS": LBFGS,
        "PreconLBFGS": ExpPreconLBFGS,
        "GOQN": GoodOldQuasiNewton,
    }
    assert expected == OPTIMIZERS
    for name, optimizer_cls in expected.items():
        assert resolve_optimizer(name) is optimizer_cls
        if name != "PreconLBFGS":
            assert PhononSettings(struct_optimizer=name).struct_optimizer == name
    with pytest.raises(ValueError, match="PreconLBFGS needs max_stress"):
        PhononSettings(struct_optimizer="PreconLBFGS")

    with pytest.raises(ValueError, match="protocol must be"):
        load_settings({**raw_settings, "protocol": "phonondb-v0"})
    with pytest.raises(ValueError, match="mace_mp_0 has no verified"):
        load_settings({})


@pytest.mark.parametrize(
    ("settings", "adapter_name", "error_match"),
    [
        (PhononSettings(batch_size=2), "pet", None),
        (PhononSettings(max_atoms_per_batch=100), "equflash", None),
        (PhononSettings(batch_size=2), "standard", "batch_size is unsupported"),
        (
            PhononSettings(max_atoms_per_batch=100),
            "pet",
            "max_atoms_per_batch is unsupported",
        ),
        (
            PhononSettings(batch_size=2, max_atoms_per_batch=9),
            "equflash",
            "mutually exclusive",
        ),
    ],
)
def test_settings_reject_options_the_adapter_ignores(
    settings: PhononSettings, adapter_name: str, error_match: str | None
) -> None:
    """Batch sizes are only valid for adapters that batch."""
    validate = functools.partial(settings.validate_for_adapter, adapter_name)
    if error_match is None:
        validate()
        return
    with pytest.raises(ValueError, match=error_match):
        validate()


@pytest.mark.parametrize(
    ("field_name", "invalid_value", "exception_type", "error_match"),
    [
        ("displacement_distance", 0, ValueError, "positive and finite"),
        ("max_force", np.nan, ValueError, "positive and finite"),
        ("symprec", True, ValueError, "positive and finite"),
        ("temperatures", (), ValueError, "requires temperatures"),
        ("temperatures", (300, 600), ValueError, "requires temperatures"),
        ("max_steps", -1, ValueError, "max_steps must be an integer >= 0"),
        ("batch_size", True, ValueError, "batch_size must be an integer >= 1"),
        ("max_atoms_per_batch", 0, ValueError, "an integer >= 1"),
        # real ASE classes outside the validated registry are rejected too
        ("cell_filter", "UnitCellFilter", ValueError, "Unknown ASE cell filter"),
        ("struct_optimizer", "MDMin", ValueError, "Unknown ASE optimizer"),
        # names are exact: former case and short aliases are rejected
        ("struct_optimizer", "goqn", ValueError, "Unknown ASE optimizer"),
        ("struct_optimizer", "lbfgs", ValueError, "Unknown ASE optimizer"),
        ("struct_optimizer", "GoodOldQuasiNewton", ValueError, "Unknown ASE optimizer"),
        ("cell_filter", "exp", ValueError, "Unknown ASE cell filter"),
        ("cell_filter", "NONE", ValueError, "Unknown ASE cell filter"),
        ("relaxation_mode", "three-stage", ValueError, "must be one of"),
        ("is_plusminus", "sometimes", TypeError, "boolean or 'auto'"),
    ],
)
def test_phonon_settings_reject_invalid_values(
    field_name: str,
    invalid_value: object,
    exception_type: type[Exception],
    error_match: str,
) -> None:
    """Invalid scientific and execution settings fail before a run starts."""
    with pytest.raises(exception_type, match=error_match):
        replace(PhononSettings(), **{field_name: invalid_value})


@pytest.mark.parametrize(
    "platform",
    [
        "win32",
        # the POSIX cache keys on ctime, which Windows reports as creation time
        pytest.param(
            "linux", marks=pytest.mark.skipif(sys.platform == "win32", reason="POSIX")
        ),
    ],
)
def test_checkpoint_digest_hashes_artifact_bytes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, platform: str
) -> None:
    """Checkpoint digests follow file bytes via the POSIX cache or Windows hashing."""
    monkeypatch.setattr("matbench_discovery.phonons.pipeline.sys.platform", platform)
    checkpoint_path = f"{tmp_path}/model.pt"
    with open(checkpoint_path, mode="wb") as file:
        file.write(b"first checkpoint")
    first_digest = checkpoint_digest(checkpoint_path)
    assert first_digest == file_digest(checkpoint_path)
    cache_path = f"{checkpoint_path}.sha256.json"
    assert os.path.isfile(cache_path) is (platform != "win32")
    assert checkpoint_digest(checkpoint_path) == first_digest  # cache hit
    checkpoint_stat = os.stat(checkpoint_path)
    with open(checkpoint_path, mode="wb") as file:
        file.write(b"other checkpoint")
    os.utime(
        checkpoint_path,
        ns=(checkpoint_stat.st_atime_ns, checkpoint_stat.st_mtime_ns),
    )
    assert checkpoint_digest(checkpoint_path) == file_digest(checkpoint_path)
    assert checkpoint_digest(checkpoint_path) != first_digest
    assert checkpoint_digest("registry:model-v1") != checkpoint_digest(
        "registry:model-v2"
    )
    if platform != "win32":  # a corrupt cache raises instead of being rehashed
        with open(cache_path, mode="w", encoding="utf-8") as file:
            file.write("{not json")
        with pytest.raises(json.JSONDecodeError):
            checkpoint_digest(checkpoint_path)


@pytest.mark.parametrize("explicit_checkpoint", [False, True])
def test_generated_models_use_stable_registry_provenance(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, explicit_checkpoint: bool
) -> None:
    """Merge identity is the registry ID unless an explicit checkpoint is passed."""
    from matbench_discovery.calculators import CALCULATORS
    from scripts import run_phonons

    model = Model["nequip_mp_l_0_1"]
    # pin the runtime-compiled spec shape (no managed checkpoint) before
    # patching metadata, since resolving the lazy spec reads the real YAML
    monkeypatch.setitem(
        CALCULATORS, model.name, replace(CALCULATORS[model.name], auto_checkpoint=False)
    )
    registry_id = "https://example.com/models/synthetic-model-v1"
    patch_model_metadata(monkeypatch, model, {"checkpoint_url": registry_id})
    checkpoint_path = None
    if explicit_checkpoint:
        checkpoint_path = f"{tmp_path}/model.pt"
        with open(checkpoint_path, mode="wb") as file:
            file.write(b"checkpoint")
    assert run_phonons.resolved_artifact_identifier(model, checkpoint_path) == (
        os.path.abspath(checkpoint_path) if checkpoint_path else registry_id
    )


@pytest.mark.parametrize(
    ("argv", "expected_text"),
    [
        (
            ["--model", "mace_mp_0", "--checkpoint", "model.pt", "--print-cmd"],
            "--checkpoint model.pt",
        ),
        (["--model", "mace_mp_0", "--harmonic-only", "--print-cmd"], "--harmonic-only"),
        (
            [
                *("--model", "mace_mp_0", "--harmonic-only"),
                *("--merge-shards", "--write-yaml", "--print-cmd"),
            ],
            # harmonic reruns register their artifacts + cost under kappa_103.harmonic
            "--write-yaml --merge-shards --harmonic-only",
        ),
    ],
    ids=["explicit_checkpoint", "harmonic_only", "harmonic_only_write_yaml"],
)
def test_kappa_cli_checkpoint_and_mode_args(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    argv: list[str],
    expected_text: str,
) -> None:
    """The kappa CLI forwards checkpoint overrides and harmonic-only YAML flags."""
    from scripts import run_phonons

    monkeypatch.setattr(Model, "metrics", {})
    assert run_phonons.main(argv) == 0
    assert expected_text in capsys.readouterr().out
    full_run = {"phonons": {"kappa_103": {"force_file": {"name": "forces.h5"}}}}
    monkeypatch.setattr(Model, "metrics", full_run)
    harmonic_args = ["--model", "mace_mp_0", "--harmonic-only", "--print-cmd"]
    assert run_phonons.main(harmonic_args) == 0  # replaces nothing
    with pytest.raises(SystemExit):
        run_phonons.main([*harmonic_args, "--merge-shards", "--write-yaml"])
    assert "mace_mp_0 has a full run's force sets" in capsys.readouterr().err


@pytest.mark.parametrize("harmonic_only", [False, True])
def test_yaml_write_requires_verified_settings(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    harmonic_only: bool,
) -> None:
    """Merged runs register every file, but failed or overridden-protocol ones are
    refused before they replace any final artifact.
    """
    from matbench_discovery.metrics import phonons as phonon_metrics
    from scripts import run_phonons

    model = Model["mace_mp_0"]
    settings = PhononSettings.from_model(model)
    if harmonic_only:
        settings = replace(settings, harmonic_only=True, save_forces=True)
    run_metadata = {"n_failed": 0}
    manifest = SimpleNamespace(
        settings=settings, dataset_hash="hash", checkpoint_hash="hash"
    )
    merged_run: Any = SimpleNamespace(manifest=manifest, run_metadata=run_metadata)
    df_preds = pd.DataFrame()
    artifacts = pipeline.KappaArtifacts("pred", "info", "forces", "phonons", df_preds)
    writes: dict[str, Mock] = {
        name: Mock() for name in ("write_metrics_to_yaml", "write_harmonic_to_yaml")
    }
    for name, write in writes.items():
        monkeypatch.setattr(phonon_metrics, name, write)
    monkeypatch.setattr(phonon_metrics, "calc_kappa_metrics", lambda _df: {"srme": 1})

    run_phonons.write_yaml_results(model, artifacts, merged_run)
    paths = {"phonon_file": "phonons", "force_file": "forces", "run_info_file": "info"}
    if harmonic_only:
        writes["write_metrics_to_yaml"].assert_not_called()
        writes["write_harmonic_to_yaml"].assert_called_once_with(
            model, run_metadata=run_metadata, artifact_paths=paths
        )
    else:
        writes["write_harmonic_to_yaml"].assert_not_called()
        writes["write_metrics_to_yaml"].assert_called_once_with(
            model,
            {"srme": 1},
            run_metadata=run_metadata,
            artifact_paths={"pred_file": "pred", **paths},
            replace_author_reported=False,
        )

    mocks = {
        "DataFiles": Mock(),  # needs no dataset file
        "file_digest": Mock(return_value="hash"),
        "checkpoint_digest": Mock(return_value="hash"),
        "load_phonondb_atoms": Mock(return_value={}),
        "merge_kappa_shards": Mock(return_value=merged_run),
        "write_kappa_artifacts": Mock(side_effect=ValueError("validation passed")),
    }
    for name, mock in mocks.items():
        monkeypatch.setattr(run_phonons, name, mock)
    monkeypatch.setattr(Model, "metrics", {})
    argv = ["--model", model.name, "--merge-shards", "--write-yaml"]
    argv += ["--out-dir", str(tmp_path), *["--harmonic-only"][:harmonic_only]]
    manifest.settings = replace(settings, max_force=settings.max_force * 2)
    for n_failed, error in ((0, "overridden protocol"), (1, "failed records")):
        run_metadata["n_failed"] = n_failed
        with pytest.raises(SystemExit):
            run_phonons.main(argv)
        assert error in capsys.readouterr().err
    mocks["write_kappa_artifacts"].assert_not_called()

    # artifacts carry the date of the only earlier shard run
    out_dir = f"{tmp_path}/harmonic" if harmonic_only else str(tmp_path)
    shard_dir = Path(out_dir) / "2020-01-02-phonondb-kappa-103-shards"
    shard_dir.mkdir(parents=True)
    manifest.settings, run_metadata["n_failed"] = settings, 0
    with pytest.raises(SystemExit):
        run_phonons.main(argv)
    assert "validation passed" in capsys.readouterr().err
    assert mocks["merge_kappa_shards"].call_args.args == (str(shard_dir),)
    mocks["write_kappa_artifacts"].assert_called_once_with(
        merged_run, pred_file_path=f"{out_dir}/2020-01-02-phonons-kappa-103.json.gz"
    )


def test_dry_run_uses_and_merges_capped_protocol(shard_env: SimpleNamespace) -> None:
    """Dry runs execute and record the capped smoke-test protocol."""
    settings = PhononSettings(max_steps=300, relaxation_mode="none", save_forces=True)
    shard_env.run(settings=settings, dry_run=True)
    computation_stub = shard_env.computation
    assert {
        (run_settings.max_steps, run_settings.temperatures, run_settings.save_forces)
        for run_settings in computation_stub.settings
    } == {(2, (300.0,), False)}
    assert set(computation_stub.max_fc3_evaluations) == {DRY_RUN_MAX_FC3_EVALUATIONS}

    merged_run = merge_kappa_shards(
        shard_env.shard_dir,
        model="emt",
        expected_material_ids=tuple(shard_env.atoms_by_id),
    )
    assert merged_run.manifest.dry_run is True
    assert merged_run.manifest.settings.max_steps == 2
    assert merged_run.manifest.settings.save_forces is False


@pytest.mark.parametrize(
    ("has_imaginary_modes", "final_spg_num", "settings", "skipped"),
    [
        (False, 225, PhononSettings(), False),
        (True, 225, PhononSettings(), True),
        (False, 221, PhononSettings(), True),
        (False, 221, PhononSettings(conductivity_broken_symm=True), False),
        (True, 221, PhononSettings(conductivity_broken_symm=True), True),
        (False, 225, PhononSettings(harmonic_only=True), True),
    ],
)
@pytest.mark.parametrize("harmonic_failure", [False, True])
def test_calc_kappa_for_structure_gates_conductivity(
    *,
    monkeypatch: pytest.MonkeyPatch,
    cu_atoms: Atoms,
    has_imaginary_modes: bool,
    final_spg_num: int,
    settings: PhononSettings,
    skipped: bool,
    harmonic_failure: bool,
) -> None:
    """Imaginary modes always gate conductivity, broken symmetry unless opted in. The
    harmonic sidecar is written either way and its failure never costs a kappa.
    """
    monkeypatch.setattr(
        pipeline, "check_imaginary_freqs", lambda _: has_imaginary_modes
    )
    relaxed = relax.RelaxationResult(
        cu_atoms, 225, final_spg_num, None, reached_max_steps=False, n_steps=0
    )
    monkeypatch.setattr(relax, "relax_structure", lambda *_args, **_kwargs: relaxed)
    produce_fc3 = create_autospec(
        Phono3py.produce_fc3, side_effect=Phono3py.produce_fc3
    )
    monkeypatch.setattr(Phono3py, "produce_fc3", produce_fc3)
    if harmonic_failure:

        def fail(_ph3: object) -> None:
            raise RuntimeError("no '/Users/Jane Doe/runs/harmonic.json'")

        monkeypatch.setattr(harmonic, "harmonic_data_from_phono3py", fail)
    computation = calc_kappa_for_structure(
        atoms=cu_atoms,
        calculator=EMT(),
        settings=settings,
        adapter=PhononAdapter(),
    )
    result, forces = computation.result, computation.forces
    assert computation.error is None
    assert result["errors"] == []
    assert result["broken_symmetry"] is (final_spg_num != 225)
    assert result.get("conductivity_skipped", False) is skipped
    assert (np.shape(result[Key.kappa_tot_rta]) == (1, 3, 3)) is not skipped
    assert forces is not None
    assert forces["fc2_forces"].shape == (1, 8, 3)
    assert (forces["fc3_forces"] is None) is skipped
    assert (forces["fc3_dataset"] is None) is skipped
    assert [call.kwargs for call in produce_fc3.call_args_list] == (
        [] if skipped else [{"symmetrize_fc3r": True}]
    )
    if harmonic_failure:
        assert computation.phonons is None
        # published, so without the folders of local paths
        error = result["phonon_errors"]["harmonic"]
        assert error["message"] == "RuntimeError: no 'harmonic.json'"
        assert f'File "{os.path.basename(__file__)}", line' in error["traceback"]
    else:
        assert computation.phonons is not None
        assert computation.phonons["errors"] == result["phonon_errors"] == {}


@pytest.mark.parametrize(
    ("module", "function", "error_stage", "kept"),
    [
        (relax, "relax_structure", "Relax", set()),
        (ltc, "calc_fc2_and_freqs", "ForceConstant", set()),
        # a later failure keeps the finished stages' forces and harmonic data
        (ltc, "calc_fc3_set", "ForceConstant", {"fc2_forces"}),
        (ltc, "calc_conductivity", "Conductivity", {"fc2_forces", "fc3_forces"}),
    ],
)
def test_calc_kappa_for_structure_records_failed_stage(
    *,
    monkeypatch: pytest.MonkeyPatch,
    cu_atoms: Atoms,
    module: ModuleType,
    function: str,
    error_stage: str,
    kept: set[str],
) -> None:
    """Material failures are recorded with their stage instead of ending the shard."""

    def fail(*_args: object, **_kwargs: object) -> None:
        raise RuntimeError("failed")

    monkeypatch.setattr(module, function, fail)
    computation = calc_kappa_for_structure(
        atoms=cu_atoms,
        calculator=EMT(),
        settings=PhononSettings(relaxation_mode="none"),
        adapter=PhononAdapter(),
    )
    assert computation.error == f"{error_stage}Error: RuntimeError: failed"
    assert computation.result["errors"] == [computation.error]
    error_traceback = computation.result["error_traceback"][0]
    assert f'File "{os.path.basename(__file__)}", line' in error_traceback
    assert "in fail" in error_traceback
    assert np.isnan(computation.result[Key.kappa_tot_rta])
    forces = computation.forces or {}
    assert {key for key in ("fc2_forces", "fc3_forces") if key in forces} >= kept
    assert (forces.get("fc3_forces") is not None) is ("fc3_forces" in kept)
    assert (computation.phonons is not None) is bool(kept)


def test_skipped_conductivity_rows_store_regular_grid_spectrum(cu_atoms: Atoms) -> None:
    """Skipped rows store regular-grid q-points matching computed rows' spectrum."""
    from matbench_discovery.metrics.phonons import phonon_spectrum_w1

    rows = {
        harmonic_only: calc_kappa_for_structure(
            atoms=cu_atoms,
            calculator=EMT(),
            settings=PhononSettings(
                relaxation_mode="none", harmonic_only=harmonic_only
            ),
            adapter=PhononAdapter(),
        ).result
        for harmonic_only in (True, False)
    }
    skipped, computed = rows[True], rows[False]
    assert skipped["conductivity_skipped"] is True
    assert computed["errors"] == []
    assert np.shape(skipped[Key.ph_freqs]) == (4**3, 3)
    assert np.isnan(skipped[Key.mode_weights])
    # the BZ grid's duplicated surface points biased this by ~0.26 THz
    assert phonon_spectrum_w1(pd.Series(skipped), pd.Series(computed)) == (
        pytest.approx(0, abs=1e-12)
    )


@pytest.mark.parametrize(
    ("model", "expected_id"), [("emt", "mp-1"), (Model["mace_mp_0"], "mp-0")]
)
def test_load_phonondb_atoms_dry_run_filters_supported_elements(
    tmp_path: Path, model: CalcModel, expected_id: str
) -> None:
    """Extxyz metadata feeds phono3py; dry runs skip model-unsupported elements."""
    import ase.io

    from matbench_discovery.phonons.pipeline import load_phonondb_atoms

    # cubic cell: phono3py rejects symmetry-breaking meshes like (3, 4, 5)
    info = {
        "fc2_supercell": np.diag([2, 2, 2]),
        "fc3_supercell": np.eye(3, dtype=int),
        "q_point_mesh": [3, 3, 3],
    }
    structures = [
        Atoms(
            ["In" if idx == 0 else "Cu"],  # EMT has no In parameters
            positions=[[0, 0, 0]],
            cell=np.eye(3) * 3,
            pbc=True,
            info=info | {"material_id": f"mp-{idx}"},
        )
        for idx in range(103)
    ]
    dataset_path = f"{tmp_path}/phonondb.extxyz"
    ase.io.write(dataset_path, structures, format="extxyz")
    (atoms,) = load_phonondb_atoms(dataset_path, model=model, dry_run=True).values()
    assert atoms.info["material_id"] == expected_id
    assert np.asarray(atoms.info["fc3_supercell"]).tolist() == np.eye(3).tolist()
    ph3 = ltc.init_phono3py(atoms, PhononSettings())
    assert np.asarray(ph3.mesh_numbers).tolist() == [3, 3, 3]
    assert len(ph3.phonon_supercell) == 8
    for atoms in structures:
        atoms.symbols[0] = "In"
    ase.io.write(dataset_path, structures, format="extxyz")
    load_all_in = functools.partial(
        load_phonondb_atoms, dataset_path, model=model, dry_run=True
    )
    if model == "emt":
        with pytest.raises(ValueError, match="No PhononDB structure has only"):
            load_all_in()
    else:
        assert len(load_all_in()) == 1


def test_resumable_shards_strict_merge_and_artifacts(
    tmp_path: Path, shard_env: SimpleNamespace
) -> None:
    """Resume records, reject extras, and keep force sets separate."""
    shard_dir = shard_env.shard_dir
    atoms_by_id = shard_env.atoms_by_id
    settings = PhononSettings(relaxation_mode="none", max_steps=0, save_forces=True)
    computation_stub = shard_env.computation

    first_records = shard_env.run(settings=settings, n_shards=2)
    first_call_count = len(computation_stub.material_ids)
    assert first_call_count == len(first_records)
    shard_env.run(settings=settings, n_shards=2)
    assert len(computation_stub.material_ids) == first_call_count

    failed_record_path = record_path(shard_dir, first_records[0].material_id)
    failed_record = replace(
        read_kappa_record(failed_record_path), error="persisted failure"
    )
    atomic_write_json(failed_record_path, asdict(failed_record))
    shard_env.run(settings=settings, n_shards=2)
    assert len(computation_stub.material_ids) == first_call_count
    mismatched_retry = replace(
        failed_record,
        run_metadata={**failed_record.run_metadata, "hardware": "different hardware"},
    )
    atomic_write_json(failed_record_path, asdict(mismatched_retry))
    with pytest.raises(ValueError, match="cannot resume under different run labels"):
        shard_env.run(settings=settings, n_shards=2, retry_failures=True)
    atomic_write_json(failed_record_path, asdict(failed_record))
    shard_env.run(n_shards=2, settings=settings, retry_failures=True)
    assert len(computation_stub.material_ids) == first_call_count + 1
    retried_record = read_kappa_record(failed_record_path)
    assert retried_record.run_metadata["retry_count"] == 1
    assert (
        retried_record.run_metadata["run_time_sec"]
        >= failed_record.run_metadata["run_time_sec"]
    )

    with pytest.raises(ValueError, match="missing="):
        merge_kappa_shards(shard_dir, model="emt")
    shard_env.run(shard_index=1, n_shards=2, settings=settings)
    mixed_record_path = record_path(shard_dir, first_records[0].material_id)
    original_record = read_kappa_record(mixed_record_path)
    mixed_metadata = dict(original_record.run_metadata)
    mixed_metadata["versions"] = {
        **cast("dict[str, str]", mixed_metadata["versions"]),
        "synthetic-backend": "different",
    }
    atomic_write_json(
        mixed_record_path,
        asdict(replace(original_record, run_metadata=mixed_metadata)),
    )
    with pytest.raises(ValueError, match="mixed or missing versions"):
        merge_kappa_shards(shard_dir, model="emt")
    atomic_write_json(mixed_record_path, asdict(original_record))

    merged_run = merge_kappa_shards(shard_dir, model="emt")
    run_metadata = merged_run.run_metadata  # cost labels merge from the records
    assert (run_metadata["n_processes"], run_metadata["load_time_sec"]) == (3, 6.0)
    assert (run_metadata["cost_source"], run_metadata["hardware"]) == (
        *("runner", "test hardware"),
    )
    assert run_metadata["dataset_path"] == "phonondb.extxyz"  # no local folders
    stem = f"{tmp_path}/2026-07-01-phonons-kappa-103"
    pred_path = f"{stem}.json.gz"
    artifacts = write_kappa_artifacts(merged_run, pred_file_path=pred_path)
    assert len(artifacts.predictions) == len(atoms_by_id)
    assert artifacts.force_file_path == f"{stem}-forces.h5"
    with open(artifacts.run_info_path, encoding="utf-8") as file:
        run_times = json.load(file)["run_times_sec"]
    assert list(run_times) == list(atoms_by_id)
    total = run_metadata["run_time_sec"]  # rounded to 10 ms
    assert sum(run_times.values()) == pytest.approx(total, abs=0.005)
    with gzip.open(artifacts.pred_file_path, mode="rt", encoding="utf-8") as file:
        prediction_rows = json.load(file)
    assert all("fc2_forces" not in row for row in prediction_rows)
    # every material's force set lands in one HDF5 file
    for material_id, n_atoms in zip(atoms_by_id, (1, 4, 2, 3), strict=True):
        force_set = force_sets.load_force_set(artifacts.force_file_path, material_id)
        assert force_set["fc2_forces"].dtype == np.float32
        np.testing.assert_array_equal(
            force_set["fc2_forces"], np.full((1, n_atoms, 3), 2)
        )
        np.testing.assert_array_equal(
            force_set["fc3_forces"], np.full((1, n_atoms, 3), 3)
        )
    # harmonic sidecars are always written and merged in ID order
    assert artifacts.phonon_file_path == f"{stem}-phonons.json.gz"
    assert all(record.phonon_file is not None for record in merged_run.records)
    with gzip.open(artifacts.phonon_file_path, mode="rt", encoding="utf-8") as file:
        phonon_rows = json.load(file)
    assert [row[str(Key.mat_id)] for row in phonon_rows] == list(atoms_by_id)
    for row, n_atoms in zip(phonon_rows, (1, 4, 2, 3), strict=True):
        eigenvectors = np.asarray(row["band_path"]["endpoint_eigenvectors"])
        assert eigenvectors.shape == (3, 3 * n_atoms, n_atoms, 3, 2)
        np.testing.assert_array_equal(
            eigenvectors,
            make_harmonic_record(n_atoms)["band_path"]["endpoint_eigenvectors"],
        )
        assert row["thermal_properties"]["temperatures"] == [0, 300]
    # md5 depends only on content: gzip header without file name (FLG 0) or mtime,
    # max compression (XFL 2), and a rewrite elsewhere gives identical bytes
    with open(artifacts.phonon_file_path, mode="rb") as file:
        sidecar_bytes = file.read()
    assert sidecar_bytes[3:10] == bytes([0, 0, 0, 0, 0, 2, 255])
    stream_phonon_artifact(
        rewrite_path := f"{tmp_path}/rewrite.json.gz",
        records=merged_run.records,
        shard_dir=merged_run.shard_dir,
    )
    with open(rewrite_path, mode="rb") as file:
        assert file.read() == sidecar_bytes
    # a successful record without its phonon sidecar is recomputed on resume and
    # rejected by the strict merge
    missing_sidecar_id = merged_run.records[1].material_id
    missing_record_path = record_path(shard_dir, missing_sidecar_id)
    missing_record = read_kappa_record(missing_record_path)
    assert missing_record.phonon_file is not None
    os.remove(f"{shard_dir}/{missing_record.phonon_file}")
    with pytest.raises(ValueError, match="missing phonon_file sidecar"):
        merge_kappa_shards(shard_dir, model="emt")
    n_calls_before = len(computation_stub.material_ids)
    # Completing missing sidecars accumulates the old run's costs, just like retries.
    for changed_metadata in (
        {"hardware": "different hardware"},
        {"versions": {"synthetic-backend": "different"}},
    ):
        atomic_write_json(
            missing_record_path,
            asdict(
                replace(
                    missing_record,
                    run_metadata={
                        **missing_record.run_metadata,
                        **changed_metadata,
                    },
                )
            ),
        )
        with pytest.raises(
            ValueError, match="cannot resume under different run labels"
        ):
            shard_env.run(settings=settings, n_shards=2)
    assert len(computation_stub.material_ids) == n_calls_before
    atomic_write_json(missing_record_path, asdict(missing_record))
    shard_env.run(settings=settings, n_shards=2)
    shard_env.run(shard_index=1, settings=settings, n_shards=2)
    assert computation_stub.material_ids[n_calls_before:] == [missing_sidecar_id]
    merge_kappa_shards(shard_dir, model="emt")
    with pytest.raises(ValueError, match="do not exactly match the manifest"):
        merge_kappa_shards(shard_dir, model="emt", expected_material_ids=["mp-0"])
    with pytest.raises(ValueError, match="inside shard directory"):
        write_kappa_artifacts(
            merged_run, pred_file_path=f"{shard_dir}/records/final.json.gz"
        )

    atomic_write_json(f"{shard_dir}/records/extra.json.gz", {})
    with pytest.raises(ValueError, match="extra="):
        merge_kappa_shards(shard_dir, model="emt")


@pytest.mark.parametrize("partial_sidecar", [False, True])
def test_harmonic_failure_resume_and_merge(
    shard_env: SimpleNamespace,
    partial_sidecar: bool,
) -> None:
    """Harmonic failures merge without censoring kappa and retry only when requested."""
    settings = PhononSettings(relaxation_mode="none", save_forces=True)
    records = shard_env.run(settings=settings)
    record = records[0]
    path = record_path(shard_env.shard_dir, record.material_id)
    failed = replace(
        record,
        result={**record.result, "phonon_errors": {"band_path": {"message": "failed"}}},
        phonon_file=record.phonon_file if partial_sidecar else None,
    )
    atomic_write_json(path, asdict(failed))
    n_calls = len(shard_env.computation.material_ids)
    shard_env.run(settings=settings)
    assert len(shard_env.computation.material_ids) == n_calls
    merged = merge_kappa_shards(shard_env.shard_dir, model="emt")
    assert merged.run_metadata["n_failed"] == 0
    assert merged.run_metadata["n_phonon_failed"] == 1
    np.testing.assert_array_equal(
        merged.records[0].result[Key.kappa_tot_rta],
        record.result[Key.kappa_tot_rta],
    )
    shard_env.run(settings=settings, retry_failures=True)
    assert len(shard_env.computation.material_ids) == n_calls + 1
    retried = read_kappa_record(path)
    assert not retried.result.get("phonon_errors")
    assert retried.run_metadata["retry_count"] == 1
    assert retried.run_metadata["run_time_sec"] >= record.run_metadata["run_time_sec"]


def test_manifest_rejects_changed_settings(shard_env: SimpleNamespace) -> None:
    """Resumes reject changed protocol, dtype, checkpoint or schema; ids hyphenate."""
    settings = PhononSettings(relaxation_mode="none", max_steps=0)
    checkpoint = "registry:model-v1"
    for shard_index in (-1, 1):
        with pytest.raises(ValueError, match=r"must be in \[0, 0\]"):
            shard_env.run(settings=settings, shard_index=shard_index)
    assert not os.path.isdir(shard_env.shard_dir)
    run = functools.partial(shard_env.run, model=Model["mace_mp_0"])
    run(settings=settings, checkpoint=checkpoint)
    with pytest.raises(ValueError, match=r"does not match.*settings"):
        run(settings=replace(settings, max_force=2e-4), checkpoint=checkpoint)
    with pytest.raises(ValueError, match=r"does not match.*dtype"):
        run(settings=settings, checkpoint=checkpoint, dtype="float32")
    with pytest.raises(ValueError, match=r"does not match.*checkpoint"):
        run(settings=settings, checkpoint="registry:model-v2")

    merged_run = merge_kappa_shards(shard_env.shard_dir, model=Model["mace_mp_0"])
    assert len(merged_run.records) == len(shard_env.atoms_by_id)
    assert merged_run.manifest.checkpoint_hash == checkpoint_digest(checkpoint)
    # manifests store the hyphenated YAML model_key, not the Model enum name
    assert merged_run.manifest.model_key == "mace-mp-0"
    with pytest.raises(ValueError, match="Manifest model 'mace-mp-0' does not match"):
        merge_kappa_shards(shard_env.shard_dir, model="emt")

    # a v5 manifest (old force_max/ase_filter settings names) fails on its schema
    manifest_path = f"{shard_env.shard_dir}/{PHONON_MANIFEST_FILE}"
    with open(manifest_path, encoding="utf-8") as file:
        manifest_data = json.load(file)
    settings_data = manifest_data["settings"]
    settings_data["force_max"] = settings_data.pop("max_force")
    settings_data["ase_filter"] = settings_data.pop("cell_filter")
    atomic_write_json(manifest_path, {**manifest_data, "schema_version": 5})
    with pytest.raises(
        ValueError, match="Unsupported phonon manifest schema 5, expected 6"
    ):
        merge_kappa_shards(shard_env.shard_dir, model=Model["mace_mp_0"])
    with pytest.raises(ValueError, match="kappa record schema 1, expected 3"):
        KappaRecord.from_dict({"schema_version": 1})  # before its missing fields


def test_kappa_source_paths_covers_every_output_defining_module() -> None:
    """Modules that shape kappa outputs are hashed, so an edit invalidates a resume."""
    basenames = {
        os.path.basename(path) for path in kappa_source_paths(Model["equflash_29m_oam"])
    }
    assert basenames == {
        *os.listdir(os.path.dirname(pipeline.__file__)),
        *("calculators.py", "cost.py", "relaxation.py", "runs.py", "run_phonons.py"),
        "pyproject.toml",  # equflash-env pins the calculator stack
    } - {"__pycache__"}
