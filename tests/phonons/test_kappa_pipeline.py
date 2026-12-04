"""Tests for the unified resumable PhononDB kappa pipeline."""

from __future__ import annotations

import functools
import gzip
import json
import os
import sys
from dataclasses import asdict, replace
from pathlib import Path
from types import SimpleNamespace
from typing import TYPE_CHECKING, Any, cast

import numpy as np
import pandas as pd
import pytest
from ase import Atoms

from matbench_discovery import atomic_write_json, file_digest
from matbench_discovery.calculators import CalcModel
from matbench_discovery.enums import Key, Model
from matbench_discovery.phonons import force_sets
from matbench_discovery.phonons.adapters import (
    FairchemPhononAdapter,
    StandardPhononAdapter,
    get_phonon_adapter,
)
from matbench_discovery.phonons.adapters.equflash import EquFlashPhononAdapter
from matbench_discovery.phonons.adapters.pet import PetPhononAdapter
from matbench_discovery.phonons.adapters.standard import RelaxationResult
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
    should_calc_conductivity,
    write_kappa_artifacts,
)
from matbench_discovery.phonons.schema import (
    normalize_kappa_dataframe,
    normalize_kappa_result,
    voigt_6_to_full_3x3,
)
from matbench_discovery.relaxation import OPTIMIZERS, resolve_optimizer
from tests.utils import make_harmonic_record, patch_model_metadata

if TYPE_CHECKING:
    from ase.calculators.calculator import Calculator
    from phono3py.api_phono3py import Phono3py

    from matbench_discovery.phonons.pipeline import MergedKappaRun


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
        adapter: StandardPhononAdapter,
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


def make_force_set(n_atoms: int) -> dict[str, Any]:
    """Return a valid force set with constant FC2 (2) and FC3 (3) forces."""
    return {
        "unitcell": {
            "cell": np.eye(3),
            "scaled_positions": np.zeros((n_atoms, 3)),
            "numbers": np.ones(n_atoms, dtype=int),
            "masses": np.ones(n_atoms),
        },
        "supercell_matrix": np.eye(3),
        "phonon_supercell_matrix": np.eye(3),
        "primitive_matrix": np.eye(3),
        "symprec": 1e-5,
        "fc2_dataset": {"natom": n_atoms, "first_atoms": []},
        "fc2_forces": np.full((1, n_atoms, 3), 2),
        "fc3_dataset": {"natom": n_atoms, "first_atoms": []},
        "fc3_forces": np.full((1, n_atoms, 3), 3),
    }


class Phono3pyStub:
    """Minimal mutable phono3py state used by the orchestration test."""

    def __init__(self) -> None:
        """Initialize without force constants."""
        self.forces: np.ndarray | None = None
        self.unitcell = SimpleNamespace(
            cell=np.eye(3), scaled_positions=np.zeros((1, 3)), numbers=[1], masses=[1.0]
        )
        self.supercell_matrix = self.phonon_supercell_matrix = np.eye(3)
        self.primitive_matrix = np.eye(3)
        self.symmetry = SimpleNamespace(tolerance=1e-5)
        self.phonon_dataset = {
            "first_atoms": [{"number": 0, "displacement": [0.01, 0, 0]}]
        }
        self.dataset = {"first_atoms": []}
        # one-q-point mesh: the regular grid's only point maps to BZ point 0 (Gamma)
        self.grid = SimpleNamespace(grg2bzg=np.array([0]))

    def produce_fc3(self, *, symmetrize_fc3r: bool) -> None:
        """Validate FC3 production after forces are assigned."""
        assert symmetrize_fc3r is True
        assert self.forces is not None


class PipelineAdapterStub(StandardPhononAdapter):
    """Exercise the shared orchestration without invoking external phonon packages."""

    def __init__(self, fc2_frequencies: tuple[float, ...]) -> None:
        """Initialize deterministic phono state, FC2 frequencies, and call counters."""
        self.phono3py = Phono3pyStub()
        self.fc2_frequencies = fc2_frequencies
        self.n_fc3_calls = 0
        self.n_harmonic_calls = 0

    def relax(
        self,
        atoms: Atoms,
        calculator: Calculator,
        settings: PhononSettings,
        *,
        log_file: str | None,
    ) -> RelaxationResult:
        """Return the structure unchanged with stable symmetry."""
        del calculator, settings, log_file
        return RelaxationResult(
            atoms=atoms,
            initial_spg_num=225,
            final_spg_num=225,
            max_stress=None,
            reached_max_steps=False,
            n_steps=0,
        )

    def init_phono3py(self, atoms: Atoms, settings: PhononSettings) -> Phono3py:
        """Return the deterministic phono state."""
        del atoms, settings
        return cast("Phono3py", self.phono3py)

    def calc_fc2(
        self, phono3py: Phono3py, calculator: Calculator, settings: PhononSettings
    ) -> tuple[Phono3py, np.ndarray, np.ndarray]:
        """Return configured mode frequencies and a deterministic FC2 force set."""
        del calculator, settings
        return phono3py, np.ones((1, 1, 3)), np.array([self.fc2_frequencies])

    def harmonic_phonons(
        self, phono3py: Phono3py, settings: PhononSettings
    ) -> dict[str, Any]:
        """Return a synthetic harmonic sidecar without running phonopy."""
        del phono3py, settings
        self.n_harmonic_calls += 1
        return make_harmonic_record(1)

    def calc_fc3(
        self,
        phono3py: Phono3py,
        calculator: Calculator,
        settings: PhononSettings,
        *,
        max_evaluations: int | None = None,
    ) -> np.ndarray:
        """Record, assign and return one deterministic FC3 force set."""
        del calculator, settings, max_evaluations
        self.n_fc3_calls += 1
        phono3py.forces = np.full((1, 1, 3), 3.0)
        return phono3py.forces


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
    from matbench_discovery.phonons import pipeline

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


def test_kappa_settings_validate_and_canonicalize() -> None:
    """Sparse versioned settings use defaults and keep exact ASE names."""
    raw_settings = {
        "protocol": KAPPA_PROTOCOL,
        "struct_optimizer": "GOQN",
        "cell_filter": "ExpCellFilter",
    }
    settings = PhononSettings.from_mapping(raw_settings)
    assert settings.struct_optimizer == "GOQN"
    assert settings.cell_filter == "ExpCellFilter"
    assert settings.temperatures == (300.0,)
    assert settings.is_plusminus == "auto"
    assert settings.save_forces is True  # raw force sets unless a model opts out
    # default must match the 0.03 Å displacements of the PhononDB-PBE reference force
    # sets; legacy runs at 0.01 Å pin that value explicitly in their model YAML, and
    # k_SRME-era runs like MACE-MP-0 pin the 0.03 Å they actually used
    assert settings.displacement_distance == 0.03
    assert PhononSettings.from_model(Model["hienet"]).displacement_distance == 0.01
    for model_name in ("mace_mp_0", "dpa3_v1_mptrj", "dpa3_v1_openlam"):
        assert (
            PhononSettings.from_model(Model[model_name]).displacement_distance == 0.03
        )
    assert settings.digest == PhononSettings.from_mapping(raw_settings).digest

    for name, optimizer_cls in OPTIMIZERS.items():  # every supported optimizer
        assert PhononSettings(struct_optimizer=name).struct_optimizer == name
        assert resolve_optimizer(name) is optimizer_cls
    assert {"FIRE", "BFGS", "LBFGS", "GOQN"} <= set(OPTIMIZERS)

    raw_settings.pop("protocol")
    with pytest.raises(ValueError, match="protocol must be"):
        PhononSettings.from_mapping(raw_settings)
    with pytest.raises(ValueError, match="batch_size"):
        PhononSettings(batch_size=2).validate_for_adapter("standard")
    PhononSettings(batch_size=2).validate_for_adapter("pet")
    with pytest.raises(ValueError, match="mutually exclusive"):
        PhononSettings(batch_size=2, max_atoms_per_batch=100).validate_for_adapter(
            "equflash"
        )


@pytest.mark.parametrize(
    ("field_name", "invalid_value", "exception_type", "error_match"),
    [
        ("displacement_distance", 0, ValueError, "positive and finite"),
        ("temperatures", (), ValueError, "positive finite"),
        ("temperatures", (300, 600), ValueError, "requires temperatures"),
        ("max_steps", -1, ValueError, "non-negative integer"),
        ("batch_size", 0, ValueError, "positive integer"),
        ("max_atoms_per_batch", 0, ValueError, "positive integer or null"),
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
def test_kappa_settings_reject_invalid_values(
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
    # pin the runtime-compiled spec shape (no managed or required checkpoint)
    # before patching metadata, since resolving the lazy spec reads the real YAML
    monkeypatch.setitem(
        CALCULATORS,
        model.name,
        replace(
            CALCULATORS[model.name], requires_checkpoint=False, auto_checkpoint=False
        ),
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


def test_kappa_output_paths_reuse_exactly_one_prior_shard_tree(tmp_path: Path) -> None:
    """Implicit paths reuse one dated shard tree and reject ambiguous histories."""
    from scripts import run_phonons

    out_dir = f"{tmp_path}/outputs"
    first_shard_dir = f"{out_dir}/2026-07-08-phonondb-kappa-103-shards"
    os.makedirs(first_shard_dir)
    paths = run_phonons.resolve_output_paths(
        out_dir=out_dir, dry_run=False, shard_dir=None
    )
    assert tuple(map(os.path.normpath, paths)) == (
        os.path.normpath(first_shard_dir),
        os.path.normpath(f"{out_dir}/2026-07-08-phonons-kappa-103.json.gz"),
    )
    harmonic_paths = run_phonons.resolve_output_paths(
        out_dir=out_dir, dry_run=False, shard_dir=None, harmonic_only=True
    )
    assert all(
        Path(path).parent == tmp_path / "outputs" / "harmonic"
        for path in harmonic_paths
    )
    custom_shard_dir = f"{out_dir}/2026-07-10-phonondb-kappa-103-shards"
    assert os.path.normpath(
        run_phonons.resolve_output_paths(
            out_dir=out_dir, dry_run=False, shard_dir=custom_shard_dir
        )[1]
    ) == os.path.normpath(f"{out_dir}/2026-07-10-phonons-kappa-103.json.gz")

    os.makedirs(f"{out_dir}/2026-07-09-phonondb-kappa-103-shards")
    with pytest.raises(ValueError, match="Multiple phonons shard directories"):
        run_phonons.resolve_output_paths(out_dir=out_dir, dry_run=False, shard_dir=None)


@pytest.mark.parametrize(
    ("argv", "requires_checkpoint", "exit_code", "expected_text"),
    [
        # models without a downloadable artifact reject implicit calculator loading
        (["--model", "mace_mp_0", "--print-cmd"], True, 2, "requires --checkpoint"),
        (
            ["--model", "mace_mp_0", "--merge-shards", "--write-yaml"],
            True,
            2,
            "requires --checkpoint",
        ),
        (
            ["--model", "mace_mp_0", "--checkpoint", "model.pt", "--print-cmd"],
            True,
            0,
            "--checkpoint model.pt",
        ),
        (
            ["--model", "mace_mp_0", "--harmonic-only", "--print-cmd"],
            False,
            0,
            "--harmonic-only",
        ),
        (
            [
                *("--model", "mace_mp_0", "--harmonic-only"),
                *("--merge-shards", "--write-yaml", "--print-cmd"),
            ],
            False,
            0,
            # harmonic reruns register their artifacts + cost under kappa_103.harmonic
            "--merge-shards --write-yaml --harmonic-only",
        ),
    ],
    ids=[
        "no_checkpoint",
        "merge_no_checkpoint",
        "explicit_checkpoint",
        "harmonic_only",
        "harmonic_only_write_yaml",
    ],
)
def test_kappa_cli_checkpoint_and_mode_args(
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
    argv: list[str],
    requires_checkpoint: bool,
    exit_code: int,
    expected_text: str,
) -> None:
    """The kappa CLI requires declared checkpoints and guards harmonic-only YAML."""
    from matbench_discovery.calculators import CALCULATORS
    from scripts import run_phonons

    # synthetic checkpoint requirement decouples the test from live registry pins
    monkeypatch.setitem(
        CALCULATORS,
        "mace_mp_0",
        replace(CALCULATORS["mace_mp_0"], requires_checkpoint=requires_checkpoint),
    )
    if exit_code:
        with pytest.raises(SystemExit, match=str(exit_code)):
            run_phonons.main(argv)
        assert expected_text in capsys.readouterr().err
    else:
        assert run_phonons.main(argv) == 0
        assert expected_text in capsys.readouterr().out


@pytest.mark.parametrize(
    ("change", "match"),
    [
        (None, None),
        ("settings", "overridden protocol"),
        ("n_failed", "failed records"),
    ],
)
def test_yaml_write_requires_verified_settings(
    change: str | None, match: str | None
) -> None:
    """Official metrics reject overridden protocols and failed records."""
    from scripts import run_phonons

    settings = PhononSettings.from_model(Model["mace_mp_0"])
    manifest = SimpleNamespace(settings=settings)
    run_metadata = {"n_failed": 0}
    if change == "settings":
        manifest.settings = replace(settings, max_force=settings.max_force * 2)
    elif change == "n_failed":
        run_metadata["n_failed"] = 1
    merged_run = cast(
        "MergedKappaRun",
        SimpleNamespace(manifest=manifest, run_metadata=run_metadata),
    )
    validate = functools.partial(
        run_phonons.validate_yaml_write_provenance, Model["mace_mp_0"], merged_run
    )
    if match is None:
        validate()
        return
    with pytest.raises(ValueError, match=match):
        validate()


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
    (
        "has_imaginary_modes",
        "broken_symmetry",
        "conductivity_broken_symm",
        "expected",
    ),
    [
        (False, False, False, True),
        (True, False, False, False),
        (False, True, False, False),
        (False, True, True, True),
        (True, True, True, False),
        (True, False, True, False),
    ],
)
def test_conductivity_gates_require_dynamically_stable_relaxation(
    has_imaginary_modes: bool,
    broken_symmetry: bool,
    conductivity_broken_symm: bool,
    expected: bool,
) -> None:
    """Imaginary modes always gate conductivity; broken symmetry unless opted in."""
    assert (
        should_calc_conductivity(
            has_imaginary_modes=has_imaginary_modes,
            broken_symmetry=broken_symmetry,
            settings=PhononSettings(conductivity_broken_symm=conductivity_broken_symm),
        )
        is expected
    )


@pytest.mark.parametrize(
    ("fc2_frequencies", "expected_skipped"),
    [
        ((-1.0, 0.0, 0.0, 1.0), True),  # imaginary acoustic mode at Γ gates FC3
        ((0.0, 0.0, 0.0, 1.0), False),  # dynamically stable -> full flow
    ],
)
@pytest.mark.parametrize("harmonic_failure", [False, True])
@pytest.mark.parametrize("harmonic_only", [False, True])
def test_calc_kappa_for_structure_runs_shared_physics_flow(
    monkeypatch: pytest.MonkeyPatch,
    fc2_frequencies: tuple[float, ...],
    expected_skipped: bool,
    harmonic_failure: bool,
    harmonic_only: bool,
) -> None:
    """The shared flow executes FC2, gates FC3, and retains separate force sets."""
    from matbench_discovery.phonons import thermal_conductivity

    def calc_conductivity_stub(
        phono3py: Phono3py, temperatures: tuple[float, ...]
    ) -> tuple[Phono3py, dict[str, Any], object]:
        """Return one finite conductivity result without solving the BTE."""
        assert temperatures == (300.0,)
        return (
            phono3py,
            {str(Key.kappa_tot_rta): np.eye(3).tolist()},
            object(),
        )

    monkeypatch.setattr(
        thermal_conductivity, "calc_conductivity", calc_conductivity_stub
    )
    atoms = Atoms("H", cell=np.eye(3), positions=[[0, 0, 0]], pbc=True)
    atoms.info[Key.mat_id] = "mp-core"
    adapter = PipelineAdapterStub(fc2_frequencies=fc2_frequencies)
    expected_skipped |= harmonic_only
    if harmonic_failure:

        def fail_harmonic(*_args: object) -> dict[str, Any]:
            """Simulate a harmonic export failure after successful FC2."""
            raise RuntimeError("harmonic export failed")

        monkeypatch.setattr(adapter, "harmonic_phonons", fail_harmonic)
    computation = calc_kappa_for_structure(
        atoms=atoms,
        calculator=cast("Calculator", object()),
        settings=PhononSettings(
            relaxation_mode="none",
            max_steps=0,
            save_forces=True,
            harmonic_only=harmonic_only,
        ),
        adapter=adapter,
    )

    assert computation.error is None
    assert adapter.n_fc3_calls == int(not expected_skipped)
    assert computation.result.get("conductivity_skipped", False) is expected_skipped
    assert computation.result["errors"] == []
    if not expected_skipped:
        np.testing.assert_array_equal(computation.result[Key.kappa_tot_rta], np.eye(3))
    assert computation.forces is not None
    assert computation.forces["fc2_dataset"] == adapter.phono3py.phonon_dataset
    assert computation.forces["fc2_forces"].shape == (1, 1, 3)
    fc3_forces = computation.forces["fc3_forces"]
    assert (0 if fc3_forces is None else fc3_forces.size) == adapter.n_fc3_calls * 3
    assert (computation.forces["fc3_dataset"] is None) is (fc3_forces is None)
    # harmonic data is recorded for every material with an FC2, imaginary modes or not
    if harmonic_failure:
        assert computation.phonons is None
        assert computation.result["phonon_errors"]["harmonic"]["message"] == (
            "RuntimeError: harmonic export failed"
        )
    else:
        assert adapter.n_harmonic_calls == 1
        assert computation.phonons is not None
        assert computation.phonons["band_path"]["segments"][0]["start_label"] == "GAMMA"

    # A later FC3 failure must retain FC2 forces and independent harmonic data.
    if not expected_skipped:

        def fail_fc3(*_args: object, **_kwargs: object) -> np.ndarray:
            """Fail after the successful FC2 stage."""
            raise RuntimeError("fc3 failed")

        monkeypatch.setattr(adapter, "calc_fc3", fail_fc3)
        failed = calc_kappa_for_structure(
            atoms=atoms,
            calculator=cast("Calculator", object()),
            settings=PhononSettings(relaxation_mode="none", save_forces=True),
            adapter=adapter,
        )
        assert failed.error == "ForceConstantError: RuntimeError: fc3 failed"
        assert failed.forces is not None
        np.testing.assert_array_equal(failed.forces["fc2_forces"], np.ones((1, 1, 3)))
        assert failed.forces["fc3_forces"] is None
        assert (failed.phonons is None) is harmonic_failure


def test_skipped_conductivity_rows_store_regular_grid_spectrum() -> None:
    """Skipped rows store regular-grid q-points matching computed rows' spectrum."""
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from matbench_discovery.metrics.phonons import phonon_spectrum_w1

    atoms = bulk("Cu", "fcc", a=3.615)
    q_point_mesh = (4, 4, 4)  # 64 regular-grid points vs 89 BZ-grid points
    atoms.info |= {
        Key.mat_id: "mp-30",
        "fc2_supercell": 2 * np.eye(3),
        "fc3_supercell": np.eye(3),
        "q_point_mesh": q_point_mesh,
    }
    rows = {
        harmonic_only: calc_kappa_for_structure(
            atoms=atoms,
            calculator=EMT(),
            settings=PhononSettings(
                relaxation_mode="none", max_steps=0, harmonic_only=harmonic_only
            ),
            adapter=StandardPhononAdapter(),
        ).result
        for harmonic_only in (True, False)
    }
    skipped, computed = rows[True], rows[False]
    assert skipped["conductivity_skipped"] is True
    assert computed["errors"] == []
    assert np.shape(skipped[Key.ph_freqs]) == (np.prod(q_point_mesh), 3)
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
    ph3 = StandardPhononAdapter().init_phono3py(atoms, PhononSettings())
    assert ph3.mesh_numbers is not None
    assert tuple(ph3.mesh_numbers) == (3, 3, 3)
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


def test_normalize_kappa_schema_and_voigt() -> None:
    """Canonical records normalize tensors and retain failure/symmetry semantics."""
    result = normalize_kappa_result(
        {
            str(Key.mat_id): "mp-1",
            str(Key.init_spg_num): 225,
            str(Key.final_spg_num): 221,
            str(Key.kappa_tot_rta): [1, 2, 3, 4, 5, 6],
        }
    )
    assert result["broken_symmetry"] is True
    assert np.asarray(result[str(Key.kappa_tot_rta)]).tolist() == [
        [1, 6, 5],
        [6, 2, 4],
        [5, 4, 3],
    ]
    for missing_spg in (np.nan, pd.NA):
        missing_result = normalize_kappa_result(
            {
                str(Key.mat_id): "mp-1",
                str(Key.init_spg_num): missing_spg,
                str(Key.final_spg_num): 225,
            }
        )
        assert missing_result["broken_symmetry"] is False
    failed_result = normalize_kappa_result(
        {
            str(Key.mat_id): "mp-1",
            "errors": ["failed after partial conductivity output"],
            str(Key.kappa_tot_rta): [1, 2, 3, 4, 5, 6],
        }
    )
    assert np.isnan(failed_result[str(Key.kappa_tot_rta)])
    assert voigt_6_to_full_3x3([1, 2, 3]) == [1, 2, 3]


@pytest.mark.parametrize(
    "legacy_field",
    [
        "mp_id",
        "spg_num",
        "initial_space_group_number",
        "initial_spg_num",
        "init_space_group_number",
        "relaxed_space_group_number",
        "final_space_group_number",
        "relaxed_spg_num",
        "imaginary_freqs",
        "has_imaginary_freqs",
        "has_imaginary_modes",
        "frequencies",
        "phonon_frequencies",
    ],
)
def test_normalize_kappa_rejects_legacy_fields(legacy_field: str) -> None:
    """Legacy fields fail even alongside a valid canonical material ID."""
    with pytest.raises(ValueError, match="Non-canonical kappa fields"):
        normalize_kappa_result({str(Key.mat_id): "mp-1", legacy_field: []})


def test_normalize_kappa_dataframe_preserves_order() -> None:
    """Dataframe normalization preserves canonical IDs and row order."""
    df_input = pd.DataFrame(
        {
            str(Key.mat_id): ["mp-2", "mp-1"],
            str(Key.init_spg_num): [225, 221],
            str(Key.kappa_tot_rta): [[1, 2, 3, 4, 5, 6]] * 2,
            "errors": [np.nan, []],
        }
    )
    df_normalized: pd.DataFrame = normalize_kappa_dataframe(df_input)
    assert list(df_normalized[str(Key.mat_id)]) == ["mp-2", "mp-1"]
    assert np.shape(df_normalized[str(Key.kappa_tot_rta)].iloc[0]) == (3, 3)


@pytest.mark.parametrize(
    ("model", "adapter_type"),
    [
        ("emt", StandardPhononAdapter),
        (Model["mace_mp_0"], StandardPhononAdapter),
        (Model["pet_oam_xl_1_0_0"], PetPhononAdapter),
        (Model["equflash_29m_oam"], EquFlashPhononAdapter),
        (Model["eqv2_s_dens_mp"], FairchemPhononAdapter),
    ],
)
def test_get_phonon_adapter_dispatch(
    model: CalcModel, adapter_type: type[StandardPhononAdapter]
) -> None:
    """Backend families dispatch to their typed adapters."""
    assert type(get_phonon_adapter(model)) is adapter_type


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
    with pytest.raises(ValueError, match="mixed or missing package versions"):
        merge_kappa_shards(shard_dir, model="emt")
    atomic_write_json(mixed_record_path, asdict(original_record))

    merged_run = merge_kappa_shards(shard_dir, model="emt")
    run_metadata = merged_run.run_metadata  # cost labels merge from the records
    assert (run_metadata["n_processes"], run_metadata["load_time_sec"]) == (3, 6.0)
    assert (run_metadata["cost_source"], run_metadata["hardware"]) == (
        *("runner", "test hardware"),
    )
    stem = f"{tmp_path}/2026-07-01-phonons-kappa-103"
    pred_path = f"{stem}.json.gz"
    artifacts = write_kappa_artifacts(merged_run, pred_file_path=pred_path)
    assert len(artifacts.predictions) == len(atoms_by_id)
    assert artifacts.force_file_path == f"{stem}-forces.h5"
    with gzip.open(artifacts.pred_file_path, mode="rt", encoding="utf-8") as file:
        prediction_rows = json.load(file)
    assert all("fc2_forces" not in row for row in prediction_rows)
    # every material's force set lands in one HDF5 file (IDs listed sorted)
    assert force_sets.material_ids(artifacts.force_file_path) == sorted(atoms_by_id)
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
        eigenvectors = np.asarray(row["band_path"]["eigenvectors"])
        assert eigenvectors.shape == (4, 3 * n_atoms, n_atoms, 3, 2)
        np.testing.assert_array_equal(
            eigenvectors, make_harmonic_record(n_atoms)["band_path"]["eigenvectors"]
        )
        assert row["thermal_properties"]["temperatures"] == [0, 300]
    # a successful record without its phonon sidecar is recomputed on resume and
    # rejected by the strict merge
    missing_sidecar_id = merged_run.records[1].material_id
    missing_record_path = record_path(shard_dir, missing_sidecar_id)
    missing_record = read_kappa_record(missing_record_path)
    assert missing_record.phonon_file is not None
    os.remove(f"{shard_dir}/{missing_record.phonon_file}")
    with pytest.raises(ValueError, match="Invalid phonon_file sidecar"):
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
        ValueError, match="Unsupported kappa manifest schema 5, expected 6"
    ):
        merge_kappa_shards(shard_env.shard_dir, model=Model["mace_mp_0"])


def test_kappa_source_paths_covers_every_output_defining_module() -> None:
    """Modules that shape kappa outputs are hashed, so an edit invalidates a resume."""
    basenames = {
        os.path.basename(path)
        for path in kappa_source_paths(
            StandardPhononAdapter(), Model["equflash_29m_oam"]
        )
    }
    # harmonic.py is imported inside harmonic_phonons, out of the adapter-MRO sweep
    assert {
        "harmonic.py",
        "pipeline.py",
        "schema.py",
        "thermal_conductivity.py",
        "run_phonons.py",
        "pyproject.toml",  # equflash-env pins the calculator stack
    } <= basenames, f"unhashed kappa source modules; got {sorted(basenames)}"
