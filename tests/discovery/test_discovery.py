"""Tests for the discovery relaxation pipeline and command-line runner."""

from __future__ import annotations

import argparse
import copy
import dataclasses
import gzip
import json
import os
import shlex
import shutil
from functools import partial
from types import SimpleNamespace
from typing import TYPE_CHECKING, Any, override
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest
import yaml
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.filters import FrechetCellFilter
from ase.optimize.precon import Exp
from ase.optimize.precon.precon import IdentityPrecon
from ase.units import GPa
from pymatgen.core import Lattice, Structure
from pymatgen.entries.compatibility import MaterialsProject2020Compatibility
from pymatgen.entries.computed_entries import ComputedStructureEntry
from pymatgen.io.ase import AseAtomsAdaptor

import matbench_discovery.discovery as discovery_core
import scripts.run_discovery as discovery_runner
from matbench_discovery import artifact_path, today
from matbench_discovery.calculators import CALCULATORS, CalcModel, load_calculator
from matbench_discovery.cost import cost_block
from matbench_discovery.discovery import (
    DiscoveryArtifacts,
    MergedDiscoveryRun,
    RelaxationRecord,
    RelaxationSettings,
    merge_discovery_shards,
    read_discovery_shard,
    relax_atoms,
    run_discovery_shard,
    write_discovery_artifacts,
)
from matbench_discovery.enums import Key, Model, TestSubset
from matbench_discovery.formation_energy import calc_energy_from_e_refs
from matbench_discovery.model_yaml import make_file_ref
from matbench_discovery.relaxation import (
    CELL_FILTERS,
    CachedFrechetCellFilter,
    CalculatorError,
    ExpPreconLBFGS,
)
from matbench_discovery.relaxed_structures import (
    geo_index_path,
    read_geo_opt_record,
    write_geo_opt_file,
)
from matbench_discovery.runners import ISOLATED_ENV_VAR, resolve_shard_dir
from matbench_discovery.runs import (
    material_id_hash,
    partition_material_ids,
    shard_selection,
)
from matbench_discovery.wbm import wbm_elemental_ref_energies
from tests.utils import patch_model_metadata

if TYPE_CHECKING:
    from pathlib import Path

    from ase import Atoms


# per-process run provenance of an EMT "model" that took 1.5 s to load
EMT_RUNTIME = load_calculator("emt")[1] | {"load_time_sec": 1.5}


def bulk_atoms(material_id: str, element: str = "Cu", repeat: int = 1) -> Atoms:
    """Build a tagged periodic structure for discovery runner tests."""
    atoms = bulk(element) * (repeat, 1, 1)
    atoms.info[str(Key.mat_id)] = material_id
    return atoms


def run_single_point_shard(
    atoms_by_id: dict[str, Atoms], shard_path: str, **overrides: object
) -> discovery_core.LoadedShard:
    """Run an EMT shard with fixed-cell settings, allowing overrides."""
    kwargs: dict[str, Any] = {
        "calculator": EMT(),
        "model": "emt",
        "atoms_by_id": atoms_by_id,
        "assigned_material_ids": list(atoms_by_id),
        "shard_path": shard_path,
        "shard_index": 0,
        "n_shards": 1,
        "settings": RelaxationSettings(max_steps=0, cell_filter="none"),
        "dataset_material_ids": list(atoms_by_id),
        "runtime": EMT_RUNTIME,
    }
    kwargs |= overrides
    return run_discovery_shard(**kwargs)


WBM_IDS = [f"wbm-{idx}" for idx in range(1, 6)]
# EMT supports neither In nor Sn, MACE-MP-0 supports all five elements
PRECON_RELAXATION = RelaxationSettings(
    max_force=0.02, struct_optimizer="PreconLBFGS", max_stress=0.1
)
WBM_ELEMENTS = dict(zip(WBM_IDS, ["In", "Cu", "Sn", "Au", "Cu"], strict=True))


@pytest.mark.parametrize(
    ("model", "dry_run", "atoms_ids", "summary_ids", "expected"),
    [
        # dry runs pick at most 4 structures whose elements the model supports
        ("emt", True, WBM_IDS, WBM_IDS, ["wbm-2", "wbm-4", "wbm-5"]),
        (Model["mace_mp_0"], True, WBM_IDS, WBM_IDS, WBM_IDS[:4]),
        ("emt", True, ["wbm-1", "wbm-3"], WBM_IDS, "No dry-run-compatible WBM"),
        # full runs return summary order: it fixes the dataset ID hash in shard headers
        ("emt", False, ["wbm-3", "wbm-1", "wbm-2"], WBM_IDS[:3], WBM_IDS[:3]),
        ("emt", False, ["wbm-3", "wbm-1"], WBM_IDS[:3], "1 missing, 0 extra"),
        ("emt", False, ["wbm-1", "wbm-9"], WBM_IDS[:1], "0 missing, 1 extra"),
        ("emt", False, ["wbm-1"] * 2, WBM_IDS[:1], "Duplicate WBM structure 'wbm-1'"),
    ],
)
def test_load_wbm_atoms(
    monkeypatch: pytest.MonkeyPatch,
    *,
    model: CalcModel,
    dry_run: bool,
    atoms_ids: list[str],
    summary_ids: list[str],
    expected: list[str] | str,
) -> None:
    """Dry runs pick supported structures; full runs must match the WBM summary."""
    zip_kwargs: list[dict[str, object]] = []

    def fake_atoms_from_zip(*_args: object, **kwargs: object) -> list[Atoms]:
        zip_kwargs.append(kwargs)
        return [
            bulk_atoms(mat_id, WBM_ELEMENTS.get(mat_id, "Cu")) for mat_id in atoms_ids
        ]

    monkeypatch.setattr(discovery_core, "ase_atoms_from_zip", fake_atoms_from_zip)
    df_fake_wbm = pd.DataFrame(index=summary_ids)
    monkeypatch.setattr(discovery_core, "load_df_wbm", lambda: df_fake_wbm)
    load_atoms = partial(discovery_core.load_wbm_atoms, model, dry_run=dry_run)
    if isinstance(expected, str):
        with pytest.raises(ValueError, match=expected):
            load_atoms()
        return
    atoms_by_id = load_atoms()
    assert zip_kwargs == [{"limit": 2048 if dry_run else None}]
    assert list(atoms_by_id) == expected
    assert [atoms.info[str(Key.mat_id)] for atoms in atoms_by_id.values()] == expected


def test_artifacts_match_legacy_mp2020_join_semantics(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """MP2020 artifacts keep valid entries and record rejections; raw ones skip it."""
    material_id = "wbm-1"
    failed_id = "wbm-2"
    rejected_id = "wbm-3"
    structure = Structure(
        Lattice.cubic(3.6 + 4e-12),  # below the old ten-decimal cutoff
        ["Cu"] * 4,
        [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]],
    )
    raw_energy = -14.0
    record = RelaxationRecord(
        material_id=material_id,
        structure=structure.as_dict(),
        energy=raw_energy,
        converged=True,
        n_steps=4,
        run_time_sec=1.5,
    )
    merged_run = MergedDiscoveryRun(
        records=(
            record,
            RelaxationRecord(
                material_id=rejected_id,
                structure=structure.as_dict(),
                energy=-13.0,
                converged=None,  # fixed-step predictions have no force convergence
                n_steps=3,
            ),
            RelaxationRecord(material_id=failed_id, error="RuntimeError: failed"),
        ),
        run_metadata={"cost_source": "runner", "hardware": "CPU (test)"},
    )
    df_summary = pd.DataFrame(
        {
            Key.mat_id: [material_id, failed_id, rejected_id],
            Key.formula: ["Cu4", "Cu", "Cu4"],
        }
    ).set_index(Key.mat_id)
    original_entry = ComputedStructureEntry(
        structure, -8.0, parameters={"run_type": "GGA"}
    )
    entries = {
        material_id: copy.deepcopy(original_entry),
        rejected_id: copy.deepcopy(original_entry),
    }
    compatibility = MaterialsProject2020Compatibility(check_potcar=False)
    ref_energies = {"Cu": -3.0}
    legacy_entry = copy.deepcopy(original_entry)
    legacy_entry._energy = raw_energy  # noqa: SLF001
    legacy_entry._structure = structure  # noqa: SLF001
    processed_entry = compatibility.process_entries(
        [legacy_entry], clean=True, verbose=False
    )[0]
    expected_e_form = calc_energy_from_e_refs(
        "Cu4", ref_energies, total_energy=processed_entry.energy
    )

    process_entry = compatibility.process_entry

    def reject_selected_entry(
        entry: ComputedStructureEntry, **kwargs: bool
    ) -> ComputedStructureEntry | None:
        """Reject one entry while processing all others normally."""
        if entry.energy == -13.0:
            return None
        return process_entry(entry, **kwargs)

    monkeypatch.setattr(compatibility, "process_entry", reject_selected_entry)
    for name, value in {
        "load_df_wbm": df_summary,
        "_load_wbm_entries": entries,
        "wbm_elemental_ref_energies": ref_energies,
        "MaterialsProject2020Compatibility": compatibility,
    }.items():
        monkeypatch.setattr(discovery_core, name, lambda *_args, value=value: value)
    pred_file = tmp_path / "preds.csv.gz"
    geo_file = tmp_path / "geo.jsonl.gz"
    write_mp2020 = partial(
        write_discovery_artifacts,
        pred_file_path=str(pred_file),
        geo_opt_file_path=str(geo_file),
        apply_mp2020=True,
    )
    artifacts = write_mp2020(merged_run)
    pred_col = Key.e_form_pred
    assert artifacts.predictions.loc[material_id, pred_col] == pytest.approx(
        expected_e_form
    )
    df_pred = pd.read_csv(pred_file)
    assert set(df_pred) == {"material_id", pred_col}
    assert df_pred.loc[0, pred_col] == pytest.approx(expected_e_form)
    assert pd.isna(artifacts.predictions.loc[failed_id, pred_col])
    assert artifacts.predictions.loc[failed_id, "error"] == "RuntimeError: failed"
    assert pd.isna(artifacts.predictions.loc[rejected_id, pred_col])
    assert (
        artifacts.predictions.loc[rejected_id, "error"]
        == "MP2020 compatibility rejected entry"
    )
    assert artifacts.n_failed == 2
    with gzip.open(geo_file) as stream:
        (geo,) = map(json.loads, stream)
    compact = geo.pop("structure")
    assert geo.pop("converged") is True
    assert geo.pop("run_time_sec") == 1.5
    assert geo == dict(material_id=material_id, energy=raw_energy, n_steps=4)
    assert compact["@class"] == "Structure"
    matrix = structure.lattice.matrix.tolist()
    assert compact["lattice"] == dict(matrix=matrix, pbc=[True] * 3)
    assert "xyz" in (record.structure or {})["sites"][0]
    assert "xyz" not in compact["sites"][0]
    # merged cost provenance persists next to the predictions (YAML cost source)
    assert os.path.samefile(artifacts.run_info_path, f"{tmp_path}/preds-run-info.json")
    with open(artifacts.run_info_path, encoding="utf-8") as file:
        assert json.load(file) == {"run_metadata": merged_run.run_metadata}
    run_info_file = tmp_path / "preds-run-info.json"
    prior_run_info = run_info_file.read_bytes()

    # run_info is written atomically: a value failing mid-serialization raises and
    # keeps the previous file intact, with no partial or temp file left behind
    unserializable = dataclasses.replace(
        merged_run, run_metadata={**merged_run.run_metadata, "bad": object()}
    )
    with pytest.raises(TypeError, match="object is not JSON serializable"):
        write_mp2020(unserializable)
    assert run_info_file.read_bytes() == prior_run_info
    outputs = {pred_file.name, geo_file.name, run_info_file.name}
    assert set(os.listdir(tmp_path)) == outputs | {"geo-index.json.gz"}

    # models trained on MP2020-corrected targets (CHGNet) skip the correction: raw
    # predicted energies give e_form, WBM entries aren't loaded and compatibility
    # never runs (wbm-3 not rejected)
    def no_entries(_material_ids: object) -> None:
        raise AssertionError("loaded WBM entries without MP2020 corrections")

    monkeypatch.setattr(discovery_core, "_load_wbm_entries", no_entries)
    raw_artifacts = write_discovery_artifacts(
        merged_run,
        pred_file_path=f"{tmp_path}/raw/preds.csv.gz",
        geo_opt_file_path=f"{tmp_path}/raw/geo.jsonl.gz",
        apply_mp2020=False,
    )
    df_raw = raw_artifacts.predictions
    for mat_id, energy in ((material_id, raw_energy), (rejected_id, -13.0)):
        assert df_raw.loc[mat_id, "corrected_energy"] == energy
        assert df_raw.loc[mat_id, pred_col] == pytest.approx(
            calc_energy_from_e_refs("Cu4", ref_energies, total_energy=energy)
        )
    assert raw_artifacts.n_success == 2
    raw_geo = read_geo_opt_record(f"{tmp_path}/raw/geo.jsonl.gz", rejected_id)
    assert (raw_geo["converged"], raw_geo["n_steps"]) == (None, 3)
    # A perfect prediction of the DFT total for wbm-1-1133 must land on its
    # published formation energy. Unrounded MP references shift it by 21 μeV/atom.
    df_summary.loc[material_id, Key.formula] = "Al9 Dy3"
    perfect = dataclasses.replace(
        merged_run,
        records=(dataclasses.replace(record, energy=-52.680515),),
    )
    monkeypatch.setattr(
        discovery_core, "wbm_elemental_ref_energies", wbm_elemental_ref_energies
    )
    monkeypatch.chdir(tmp_path)  # bare filenames, as from --out-dir .
    write_discovery_artifacts(
        perfect,
        pred_file_path=pred_file.name,
        geo_opt_file_path=geo_file.name,
        apply_mp2020=False,
    )
    assert pd.read_csv(pred_file).loc[0, pred_col] == -0.429143


def test_sample_wbm_entries(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Skip unrelated entries, stop after the sample, and reject missing IDs."""
    path = tmp_path / "entries.jsonl.gz"
    files = SimpleNamespace(wbm_computed_structure_entries=SimpleNamespace(path=path))
    monkeypatch.setattr(discovery_core, "DataFiles", files)
    structure = Structure(Lattice.cubic(3.6), ["Cu"], [[0, 0, 0]])
    entry = ComputedStructureEntry(structure, -3.5)
    with gzip.open(path, "wt") as stream:
        for mat_id, data in (("skip", {}), ("sample", entry.as_dict())):
            row = {Key.mat_id: mat_id, Key.computed_structure_entry: data}
            print(json.dumps(row), file=stream)
    with pytest.raises(KeyError, match="missing"):
        discovery_core._load_wbm_entries(["missing"])  # noqa: SLF001
    with gzip.open(path, "at") as stream:
        print("unread trailing data", file=stream)
    sample = discovery_core._load_wbm_entries(["sample"])  # noqa: SLF001
    assert list(sample) == ["sample"]
    assert sample["sample"].energy == entry.energy


def test_mp2020_correction_uses_model_relaxed_structure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A DFT peroxide that a model relaxes into an oxide gets the oxide correction."""

    def na2o2(o_o_dist: float) -> Structure:
        """Na2O2 cell with the given O-O distance in A."""
        coords = [[0, 0, 0], [5, 5, 5], [2, 2, 2], [2, 2, 2 + o_o_dist]]
        lattice = Lattice.cubic(10)
        return Structure(
            lattice, ["Na", "Na", "O", "O"], coords, coords_are_cartesian=True
        )

    dft_peroxide, model_oxide = na2o2(1.5), na2o2(4)
    compatibility = MaterialsProject2020Compatibility(check_potcar=False)

    def corrected(structure: Structure) -> float:
        """MP2020-corrected energy of a -10 eV entry with this structure."""
        entry = ComputedStructureEntry(structure, -10, parameters={"run_type": "GGA"})
        processed = compatibility.process_entry(entry, clean=True)
        assert processed is not None
        return processed.energy

    assert corrected(model_oxide) != pytest.approx(corrected(dft_peroxide), abs=0.1)
    dft_entry = ComputedStructureEntry(dft_peroxide, -9, parameters={"run_type": "GGA"})
    for name, value in {
        "load_df_wbm": pd.DataFrame({Key.formula: {"wbm-1-1": "Na2 O2"}}),
        "_load_wbm_entries": {"wbm-1-1": dft_entry},
        "wbm_elemental_ref_energies": {"Na": -1.0, "O": -5.0},
        "MaterialsProject2020Compatibility": compatibility,
    }.items():
        monkeypatch.setattr(discovery_core, name, lambda *_args, value=value: value)
    record = RelaxationRecord(
        material_id="wbm-1-1", structure=model_oxide.as_dict(), energy=-10
    )
    artifacts = write_discovery_artifacts(
        MergedDiscoveryRun(records=(record,), run_metadata={}),
        pred_file_path=f"{tmp_path}/preds.csv.gz",
        geo_opt_file_path=f"{tmp_path}/geo.jsonl.gz",
        apply_mp2020=True,
    )
    assert artifacts.predictions.loc["wbm-1-1", "corrected_energy"] == pytest.approx(
        corrected(model_oxide)
    )


def test_write_yaml_results(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch, dummy_struct: Structure
) -> None:
    """--write-yaml writes subset metrics and artifact names, refusing outputs outside
    the cache's models/ dir.
    """
    material_ids = ["wbm-1", "wbm-2", "wbm-3", "wbm-4"]
    df_fake_wbm = pd.DataFrame(
        {
            Key.each_true: [-0.1, 0.2, 0.0, -0.2],
            Key.e_form_dft: [-1.0, -0.5, -0.8, -0.9],
            Key.uniq_proto: [True, True, False, True],
        },
        index=pd.Index(material_ids, name=str(Key.mat_id)),
    )
    monkeypatch.setattr(discovery_runner, "load_df_wbm", lambda: df_fake_wbm)
    pred_col = Key.e_form_pred
    model_dir = "models/mace/mace-mp-0"
    pred_name, geo_name, run_info_name = (
        f"{model_dir}/2026-07-02-{name}"
        for name in ("discovery.csv.gz", "geo-opt.jsonl.gz", "discovery-run-info.json")
    )
    artifacts = DiscoveryArtifacts(
        pred_file_path=artifact_path(pred_name),
        geo_opt_file_path=artifact_path(geo_name),
        run_info_path=artifact_path(run_info_name),
        # wbm-3 is 7.8 eV/atom off, wbm-4 failed to relax: both errors count as 5
        predictions=pd.DataFrame(
            {pred_col: [-1.05, -0.45, 7.0, None]}, index=material_ids
        ),
        n_success=3,
        n_failed=1,
    )
    yaml_path = artifact_cache / "model.yml"
    old_discovery = {
        "pred_file": make_file_ref(
            "models/mace/mace-mp-0/2026-07-01-discovery.csv.gz",
            url="https://example.com/old",
        ),
        "cost": {"source": "runner", "hardware": "NVIDIA A100", "max_gpu_mem_gb": 4},
    }
    structure = dummy_struct.as_dict(verbosity=0)
    row = dict(material_id="wbm-1", energy=0.1, converged=True, n_steps=1)
    write_geo_opt_file(artifacts.geo_opt_file_path, [dict(row, structure=structure)])
    yaml_metrics = {"discovery": old_discovery, "geo_opt": {"symprec=1e-2": {}}}
    yaml_path.write_text(yaml.safe_dump({"metrics": yaml_metrics}), encoding="utf-8")
    model = Model["mace_mp_0"]
    patch_model_metadata(monkeypatch, model, yaml_path=str(yaml_path))
    run_metadata = {
        "cost_source": "runner",
        "hardware": "NVIDIA H200",
        "run_time_sec": 123.45,
        "load_time_sec": 6.0,
        "n_processes": 2,
        "max_rss_gb": 4.2,
        "hostnames": ["node-1"],  # audit-only fields must not leak into the YAML
    }
    write_yaml = partial(discovery_runner._write_yaml_results, model)  # noqa: SLF001

    # outputs outside the cache's models/ dir (e.g. a custom --out-dir) never land
    # in the YAML as absolute local paths
    external = dataclasses.replace(
        artifacts,
        **{
            key: f"{artifact_cache}/{os.path.basename(getattr(artifacts, key))}"
            for key in ("pred_file_path", "geo_opt_file_path", "run_info_path")
        },
    )
    prior_yaml = yaml_path.read_bytes()
    with pytest.raises(ValueError, match="must be inside"):
        write_yaml(external, run_metadata)
    assert yaml_path.read_bytes() == prior_yaml

    write_yaml(artifacts, run_metadata)
    written = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))
    discovery_yaml = written["metrics"]["discovery"]
    # local cache paths are recorded as their models/... artifact names
    assert discovery_yaml["pred_file"] == make_file_ref(pred_name), (
        "stale URL must be invalidated"
    )
    assert discovery_yaml["run_info_file"] == make_file_ref(run_info_name)
    assert written["metrics"]["geo_opt"] == {
        "pred_file": make_file_ref(geo_name),
        "format_version": 2,
        "index_file": make_file_ref(geo_index_path(geo_name)),
    }
    # the cost is the run's own (no stale or audit-only keys), after its artifacts
    assert list(discovery_yaml)[:3] == ["pred_file", "run_info_file", "cost"]
    assert discovery_yaml["cost"] == cost_block(run_metadata)
    assert "cost" not in written["metrics"]["geo_opt"]
    assert set(discovery_yaml) >= {str(subset) for subset in TestSubset}
    full_metrics = discovery_yaml[str(TestSubset.full_test_set)]
    assert full_metrics[str(Key.missing_preds)] == 1
    assert full_metrics["MAE"] == pytest.approx((0.05 + 0.05 + 5 + 5) / 4)
    assert full_metrics["TP"] == 1
    assert type(full_metrics["TP"]) is int, "counts are written as integers"
    # DAF denominator is the uniq-proto stable prevalence 2/3, Precision is 1
    uniq_metrics = discovery_yaml[str(TestSubset.uniq_protos)]
    assert uniq_metrics["DAF"] == pytest.approx(1.5)


# --merge-shards --write-yaml --dry-run is covered for every runner in test_registry
@pytest.mark.parametrize(
    ("cli_args", "expected_error"),
    [
        (["--write-yaml"], "--write-yaml is only supported with --merge-shards"),
        (
            ["--merge-shards", "--shard-index", "0"],
            "--shard-index is incompatible with --merge-shards",
        ),
    ],
)
def test_cli_rejects_unsafe_flag_combinations(
    cli_args: list[str], expected_error: str, capsys: pytest.CaptureFixture[str]
) -> None:
    """CLI rejects YAML writes outside complete merges and sharded merge runs."""
    with pytest.raises(SystemExit, match="2"):
        discovery_runner.main(["--model", "mace_mp_0", *cli_args])
    assert expected_error in capsys.readouterr().err


SUCCESS_RECORD = RelaxationRecord(material_id="wbm-1-1", structure={}, energy=-1.0)
FAILED_RECORD = RelaxationRecord(material_id="wbm-1-2", error="RuntimeError('boom')")


@pytest.mark.parametrize(
    ("model_name", "max_steps", "records", "error_match"),
    [
        ("mace_mp_0", 7, (SUCCESS_RECORD,), "CLI-overridden"),
        ("mace_mp_0", None, (SUCCESS_RECORD,), None),
        # CHGNet targets include MP2020 corrections, so they must not be applied twice
        ("chgnet_0_3_0", None, (SUCCESS_RECORD,), None),
        # every relaxation failed: refuse the merge instead of reporting success
        (
            "mace_mp_0",
            None,
            (FAILED_RECORD,),
            "mace_mp_0: merged shards hold 0 successful relaxations",
        ),
    ],
)
def test_merge_write_yaml_requires_verified_settings(
    *,
    model_name: str,
    max_steps: int | None,
    records: tuple[RelaxationRecord, ...],
    error_match: str | None,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """--merge-shards --write-yaml checks settings and successes, picks MP2020 and
    names the artifacts by the date of the optimizer's only earlier shard run.
    """
    for run_name in ("2020-01-01-wbm-IS2RE-FIRE", "2020-01-02-wbm-IS2RE-PreconLBFGS"):
        (tmp_path / f"{run_name}-shards").mkdir()
    model = Model[model_name]
    merged_run = MergedDiscoveryRun(
        records=records,
        run_metadata={
            "settings": dataclasses.asdict(
                RelaxationSettings.from_model(model, max_steps=max_steps)
            ),
        },
    )
    monkeypatch.setattr(
        discovery_runner, "merge_discovery_shards", lambda *_args, **_kwargs: merged_run
    )

    write_artifacts = Mock(side_effect=RuntimeError("validation passed"))
    monkeypatch.setattr(discovery_runner, "write_discovery_artifacts", write_artifacts)
    cli_args = ["--model", model_name, "--merge-shards", "--write-yaml"]
    cli_args += ["--out-dir", str(tmp_path)]
    if error_match is None:
        with pytest.raises(RuntimeError, match="validation passed"):
            discovery_runner.main(cli_args)
        write_artifacts.assert_called_once_with(
            merged_run,
            pred_file_path=f"{tmp_path}/2020-01-02-discovery.csv.gz",
            geo_opt_file_path=f"{tmp_path}/2020-01-02-geo-opt.jsonl.gz",
            apply_mp2020=model_name != "chgnet_0_3_0",
        )
        return
    with pytest.raises(SystemExit, match="2"):
        discovery_runner.main(cli_args)
    assert error_match in capsys.readouterr().err


@pytest.mark.parametrize(
    "model_ref",
    [*discovery_core.ARCHIVED_DISCOVERY_MODELS, "equflash-29m-oam"],
)
def test_cli_rejects_unsupported_discovery_models(
    capsys: pytest.CaptureFixture[str], model_ref: str
) -> None:
    """Archived model names and YAML keys fail with their canonical reason."""
    model_name = Model.from_ref(model_ref).name
    with pytest.raises(SystemExit, match="2"):
        discovery_runner.main(["--model", model_ref, "--print-cmd", "--dry-run"])
    assert f"{model_name} is archived for discovery:" in capsys.readouterr().err


def test_list_models_matches_calculator_registry(
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Model listing contains every runnable calculator exactly once."""
    assert discovery_runner.main(["--list-models"]) == 0
    listed_models = {
        line.partition(":")[0] for line in capsys.readouterr().out.splitlines()
    }
    assert listed_models == set(CALCULATORS) - set(
        discovery_core.ARCHIVED_DISCOVERY_MODELS
    )


@pytest.mark.parametrize("cuda_host", [True, False])
@pytest.mark.parametrize("print_cmd", [True, False])
@pytest.mark.parametrize(
    ("model_name", "extra_args"),
    [
        ("mace_mp_0", ["--max-steps", "3"]),
        ("emt", []),
    ],
)
def test_dependency_isolated_command(
    *,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
    model_name: str,
    extra_args: list[str],
    print_cmd: bool,
    cuda_host: bool,
) -> None:
    """--print-cmd prints the isolated uv command, else relaunches into it once."""
    # dry runs on hosts without an NVIDIA driver install the model stack's CPU builds
    relaunches: list[tuple[list[str], str | None]] = []

    def fake_execvpe(_file: str, args: list[str], env: dict[str, str]) -> None:
        relaunches.append((args, env.get(ISOLATED_ENV_VAR)))
        raise SystemExit(0)

    monkeypatch.setattr(os, "execvpe", fake_execvpe)
    nvidia_smi = "/usr/bin/nvidia-smi" if cuda_host else None
    monkeypatch.setattr(shutil, "which", lambda _name: nvidia_smi)
    monkeypatch.delenv(ISOLATED_ENV_VAR)  # a user's shell, not a relaunched runner
    cli_args = ["--model", model_name, "--dry-run", *extra_args]
    if print_cmd:
        assert discovery_runner.main([*cli_args, "--print-cmd"]) == 0
        command = capsys.readouterr().out
        assert relaunches == []
    else:
        with pytest.raises(SystemExit):
            discovery_runner.main(cli_args)
        [(args, marker)] = relaunches
        command = shlex.join(args)
        assert marker == "1"
    assert "uv run --no-project" in command
    runner_deps = CALCULATORS[model_name].runner_deps(cpu=not cuda_host)
    assert all(f"--with {shlex.quote(dep)}" in command for dep in runner_deps)
    # MACE-MP-0's fused-kernel wheel dlopens libcuda, so CPU hosts must not get it
    assert ("cuequivariance-ops-torch-cu13" in command) == (
        cuda_host and model_name == "mace_mp_0"
    )
    assert f"scripts/run_discovery.py --model {model_name}" in command
    assert all(arg in command for arg in extra_args)
    assert "--dry-run" in command
    assert "--print-cmd" not in command


def test_shard_dir_reuses_one_earlier_run(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """A next-day run or merge resumes one prior directory and keeps its date."""
    args = argparse.Namespace(dry_run=False, shard_dir=None)
    resolve = partial(
        resolve_shard_dir, argparse.ArgumentParser(), args, str(tmp_path), "wbm"
    )
    # clearly-past dates so today's default shard dir can never shadow the glob
    (tmp_path / "2020-01-01-wbm-dry-run-shards").mkdir()  # never a real run's
    assert resolve() == (str(tmp_path / f"{today}-wbm-shards"), today)
    old_shard_dir = tmp_path / "2020-01-02-wbm-shards"
    old_shard_dir.mkdir()
    assert resolve() == (str(old_shard_dir), "2020-01-02")
    args.shard_dir = f"{tmp_path}/2020-01-03-other/"
    assert resolve() == (str(tmp_path / "2020-01-03-other"), "2020-01-03")
    args.shard_dir = None
    (tmp_path / "2020-01-04-wbm-shards").mkdir()
    with pytest.raises(SystemExit):
        resolve()
    assert "Multiple shard directories found" in capsys.readouterr().err


def test_cli_returns_failure_when_any_relaxation_fails(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A shard cannot report success when even one material fails."""

    def load_partially_failing_atoms(
        model: CalcModel, *, dry_run: bool = False
    ) -> dict[str, Atoms]:
        """Return one EMT-compatible and one incompatible structure."""
        assert model == "emt"
        assert dry_run is True
        return {
            "wbm-cu": bulk_atoms("wbm-cu"),
            "wbm-si": bulk_atoms("wbm-si", "Si"),
        }

    monkeypatch.setattr(
        discovery_runner, "load_wbm_atoms", load_partially_failing_atoms
    )
    cli_args = ["--model", "emt", "--dry-run", "--max-steps", "0"]
    assert discovery_runner.main([*cli_args, "--out-dir", str(tmp_path)]) == 1


def test_relaxation_settings_load_yaml_and_overrides(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """YAML hyperparameters load, flags take precedence, emt needs no YAML."""
    geo_opt = {
        "max_force": 0.02,
        "max_steps": 300,
        "struct_optimizer": "BFGS",
        "cell_filter": None,
    }
    model = Model["mace_mp_0"]
    patch_model_metadata(
        monkeypatch,
        model,
        {**model.metadata, "hyperparams": {"evaluation": {"geo_opt": geo_opt}}},
    )
    # YAML null cell_filter overrides the field default
    assert RelaxationSettings.from_model(model) == RelaxationSettings(
        max_force=0.02, max_steps=300, struct_optimizer="BFGS", cell_filter=None
    )
    overridden = RelaxationSettings.from_model(
        model,
        max_force=0.01,
        max_steps=7,
        struct_optimizer="GOQN",
        cell_filter="FrechetCellFilter",
    )
    assert overridden == RelaxationSettings(0.01, 7, "GOQN", "FrechetCellFilter")
    assert RelaxationSettings(cell_filter="none") == RelaxationSettings(
        cell_filter=None
    )
    # a missing cell_filter must not read as null, a fixed cell
    del geo_opt["cell_filter"]
    with pytest.raises(ValueError, match=r"lacks evaluation.geo_opt \['cell_filter'\]"):
        RelaxationSettings.from_model(model)
    geo_opt["max_stress"] = 0.1  # only applies to a relaxed cell
    fixed_cell = RelaxationSettings.from_model(model, cell_filter="none")
    assert (fixed_cell.cell_filter, fixed_cell.max_stress) == (None, None)
    geo_opt["struct_optimizer"] = "custom"
    with pytest.raises(ValueError, match=r"relaxation is custom, got .*max_steps"):
        RelaxationSettings.from_model(model, max_steps=5)
    # only the EMT debug calculator may lack a model YAML
    emt_settings = RelaxationSettings.from_model("emt", max_steps=7)
    assert emt_settings == RelaxationSettings(max_steps=7)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"max_force": 0}, "max_force"),
        ({"max_steps": -1}, "max_steps"),
        ({"struct_optimizer": "unknown"}, "optimizer"),
        ({"cell_filter": "unknown"}, "cell filter"),
        ({"max_force": None}, "max_force"),
        ({"max_steps": None}, "max_steps"),
        ({"struct_optimizer": "custom"}, "custom relaxations take no ASE settings"),
        ({"max_stress": 0}, "max_stress"),
        ({"struct_optimizer": "PreconLBFGS"}, "needs max_stress"),
        ({"max_stress": 0.1, "cell_filter": None}, "max_stress"),
    ],
)
def test_relaxation_settings_reject_invalid_values(
    kwargs: dict[str, Any], match: str
) -> None:
    """Invalid optimizer, filter, force, and step settings fail early."""
    with pytest.raises(ValueError, match=match):
        RelaxationSettings(**kwargs)


class UphillEMT(EMT):
    """EMT whose forces point uphill close to the minimum."""

    @override
    def calculate(self, *args: object, **kwargs: object) -> None:
        """Reverse forces below 0.5 eV/Å and stress below 5 GPa."""
        super().calculate(*args, **kwargs)
        forces, stress = self.results["forces"], self.results["stress"]
        if np.abs(forces).max() < 0.5 and np.abs(stress).max() < 5 * GPa:
            for key in ("forces", "stress"):
                self.results[key] = -self.results[key]


@pytest.mark.parametrize(
    ("cell_filter", "max_stress"), [("FrechetCellFilter", 0.1), (None, None)]
)
def test_failed_line_search_keeps_last_step(
    cell_filter: str | None, max_stress: float | None
) -> None:
    """Without a lower energy along the forces, a relaxation ends unconverged at the
    last accepted structure instead of failing.
    """
    atoms = bulk_atoms("wbm-cu", repeat=2)
    if cell_filter:
        atoms.set_cell(atoms.cell * 1.05, scale_atoms=True)
    atoms.rattle(0.3, seed=32)
    start = relax_atoms(atoms, EMT(), RelaxationSettings(max_steps=0))
    settings = dataclasses.replace(
        PRECON_RELAXATION, cell_filter=cell_filter, max_stress=max_stress
    )
    record = relax_atoms(atoms, UphillEMT(), settings)
    assert (record.error, record.converged) == (None, False)
    assert record.n_steps in range(1, 500)
    assert record.energy
    assert start.energy
    assert record.energy < start.energy
    assert record.structure
    relaxed = AseAtomsAdaptor.get_atoms(Structure.from_dict(record.structure))
    relaxed.calc = EMT()
    assert record.energy == pytest.approx(relaxed.get_potential_energy(), abs=1e-9)


class EnergyOnlyEMT(EMT):
    """EMT without free_energy, like ALIGNN's calculator."""

    implemented_properties = ["energy", "forces", "stress"]  # noqa: RUF012

    @override
    def calculate(self, *args: object, **kwargs: object) -> None:
        """Drop the free energy."""
        super().calculate(*args, **kwargs)
        self.results.pop("free_energy")


class BrokenEMT(EMT):
    """EMT that raises an error in one call or returns NaN energies from then on."""

    def __init__(self, error: Exception | None, bad_call: int) -> None:
        """Raise the error, or return NaN energies without one."""
        super().__init__()
        self.error, self.bad_call, self.n_calls = error, bad_call, 0

    @override
    def calculate(self, *args: object, **kwargs: object) -> None:
        """Fail in the bad call, without an error also in later ones."""
        self.n_calls += 1
        if self.n_calls < self.bad_call or (
            self.error and self.n_calls > self.bad_call
        ):
            return super().calculate(*args, **kwargs)
        if self.error:
            raise self.error
        assert self.n_calls < 100, "endless line search"
        self.results["energy"] = np.nan
        return None


@pytest.mark.parametrize(
    ("error", "expected"),
    [
        (RuntimeError("CUDA out of memory"), CalculatorError("CUDA out of memory")),
        (None, FloatingPointError("NaN energy or forces")),
    ],
)
@pytest.mark.parametrize("bad_call", [3, 5])  # in the first and a later line search
def test_line_search_reports_calculator_errors(
    error: Exception | None, expected: Exception, bad_call: int
) -> None:
    """A calculator error isn't mistaken for a line search without a lower energy."""
    atoms = bulk_atoms("wbm-cu")
    atoms.set_cell(atoms.cell * 1.05, scale_atoms=True)
    with pytest.raises(type(expected), match=str(expected)):
        relax_atoms(atoms, BrokenEMT(error, bad_call), PRECON_RELAXATION)
    if error:  # FIRE has no line search, so the calculator's own error is raised
        settings = dataclasses.replace(PRECON_RELAXATION, struct_optimizer="FIRE")
        with pytest.raises(type(error), match=str(error)):
            relax_atoms(atoms, BrokenEMT(error, bad_call), settings)


def test_max_force_ignores_the_cell_filter() -> None:
    """max_force applies to the atoms' own forces, not to a cell filter's."""
    atoms = bulk_atoms("wbm-cu", repeat=4)
    atoms.set_cell(atoms.cell * 1.05, scale_atoms=True)
    atoms.rattle(0.12, seed=10)
    # the filter's forces fall below 0.02 eV/Å a step earlier, the norm of all atoms'
    # forces below 0.03 eV/Å a step later
    for max_force, n_steps in ((0.02, 11), (0.03, 9)):
        settings = dataclasses.replace(PRECON_RELAXATION, max_force=max_force)
        assert relax_atoms(atoms, EMT(), settings).n_steps == n_steps


def test_cell_filter_computes_forces_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """Remembering a structure's filtered forces changes no digit of a relaxation."""
    atoms = bulk_atoms("wbm-cu", repeat=2)
    atoms.set_cell(atoms.cell * 1.05, scale_atoms=True)
    atoms.rattle(0.1, seed=32)
    seen: list[bytes] = []
    ase_get_forces = FrechetCellFilter.get_forces

    def get_forces(cell_filter: FrechetCellFilter, **kwargs: object) -> np.ndarray:
        """Record the structure ASE computes filtered forces for."""
        cell, positions = cell_filter.atoms.cell.array, cell_filter.atoms.positions
        seen.append(cell.tobytes() + positions.tobytes())
        return ase_get_forces(cell_filter, **kwargs)

    monkeypatch.setattr(FrechetCellFilter, "get_forces", get_forces)
    record = relax_atoms(atoms, EMT(), PRECON_RELAXATION)
    n_structures = len(seen)
    assert n_structures == len(set(seen)) > record.n_steps > 5
    monkeypatch.setitem(CELL_FILTERS, "FrechetCellFilter", FrechetCellFilter)
    assert relax_atoms(atoms, EMT(), PRECON_RELAXATION) == record
    assert len(seen) > 4 * n_structures

    # moving only atoms or only the cell invalidates them, as does another
    # periodicity, writing to them does not
    atoms.calc = EMT()
    atoms.set_constraint(FixAtoms([0]))
    cached, reference = CachedFrechetCellFilter(atoms), FrechetCellFilter(atoms)
    for step in (np.zeros(3), np.array([1e-9, 0, 0])):
        for scale in (1, 1 + 1e-9):
            atoms.positions[0] += step
            atoms.cell *= scale
            for constrain in (True, True, False, True):
                forces = cached.get_forces(apply_constraint=constrain)
                expected = reference.get_forces(apply_constraint=constrain)
                np.testing.assert_array_equal(forces, expected)
                np.testing.assert_array_equal(cached.stress, reference.stress)
                forces[:] = 0
    atoms.pbc = False
    expected = reference.get_forces(apply_constraint=True)
    np.testing.assert_array_equal(cached.get_forces(apply_constraint=True), expected)


@pytest.mark.parametrize("n_atoms", [1, 2])
def test_precon_lbfgs_relaxes_cell(n_atoms: int) -> None:
    """The preconditioned optimizer relaxes cells with and without neighbors to move."""
    atoms = bulk_atoms("wbm-cu", repeat=n_atoms)
    atoms.set_cell(atoms.cell * 1.05, scale_atoms=True)
    # with this seed the stress converges first, then the largest force component,
    # then the largest force
    atoms.rattle(0.1, seed=32)
    atoms.calc = EMT()
    optimizer = ExpPreconLBFGS(atoms)
    assert isinstance(optimizer.precon, Exp if n_atoms > 1 else IdentityPrecon)
    assert optimizer.maxstep == 0.2
    capped = dataclasses.replace(PRECON_RELAXATION, max_steps=2)
    record = relax_atoms(atoms, EnergyOnlyEMT(), capped)
    assert (record.converged, record.n_steps) == (False, 2)
    record = relax_atoms(atoms, EnergyOnlyEMT(), PRECON_RELAXATION)
    assert record.error is None
    assert record.structure
    relaxed = AseAtomsAdaptor.get_atoms(Structure.from_dict(record.structure))
    relaxed.calc = EMT()
    assert record.converged
    assert np.abs(relaxed.get_stress()).max() / GPa < 0.1
    assert np.linalg.norm(relaxed.get_forces(), axis=1).max() < 0.02


def test_emt_relaxation_smoke(monkeypatch: pytest.MonkeyPatch) -> None:
    """EMT produces a finite energy, structure, and step-capped convergence state."""
    # fixed-cell EMT Cu converges at step 0, so relax the cell to a tight fmax to
    # make the step cap bind
    record = relax_atoms(
        bulk_atoms("wbm-cu"),
        EMT(),
        RelaxationSettings(
            max_force=0.01, max_steps=2, cell_filter="FrechetCellFilter"
        ),
    )
    assert record.material_id == "wbm-cu"
    assert record.error is None
    assert record.structure is not None
    assert np.isfinite(record.energy or np.nan)
    assert (record.converged, record.n_steps) == (False, 2)
    # strained Cu has no atomic forces, so only max_stress can keep it relaxing
    for max_stress, expected_steps in ((0.1, 1), (1000, 0)):
        settings = dataclasses.replace(PRECON_RELAXATION, max_stress=max_stress)
        record = relax_atoms(bulk_atoms("wbm-cu"), EMT(), settings)
        assert (record.converged, record.n_steps) == (True, expected_steps)
    labeled = Structure(Lattice.cubic(3), ["Cu"], [[0, 0, 0]], labels=["custom Cu"])
    monkeypatch.setattr(
        discovery_core.AseAtomsAdaptor, "get_structure", lambda _atoms: labeled
    )
    single_point_record = relax_atoms(
        bulk_atoms("wbm-cu-single-point"),
        EMT(),
        RelaxationSettings(max_steps=0, cell_filter=None),
    )
    assert single_point_record.structure is not None
    assert Structure.from_dict(single_point_record.structure).labels == ["custom Cu"]
    assert single_point_record.converged is False


class CustomRelaxEMT(EMT):
    """Calculator of a model that relaxes structures without following forces."""

    n_updates = 2

    def relax(self, atoms: Atoms) -> int:
        """Shrink the cell by 2% in two updates."""
        for _ in range(self.n_updates):
            atoms.set_cell(atoms.cell * 0.99, scale_atoms=True)
        return self.n_updates


@pytest.mark.parametrize("converged", [True, False])
def test_custom_relaxation_convergence(
    monkeypatch: pytest.MonkeyPatch, converged: bool
) -> None:
    """Preserve both threshold and step-limit outcomes from a custom optimizer."""
    monkeypatch.setattr(CustomRelaxEMT, "relax", lambda *_: (8, converged))
    settings = RelaxationSettings(None, None, "custom", None)
    record = relax_atoms(bulk_atoms("wbm-cu"), CustomRelaxEMT(), settings)
    assert record.n_steps == 8
    assert record.converged is converged


def test_custom_relaxation_shard(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The calculator's relax method replaces the optimizer, up to the merged run."""
    model = Model["mace_mp_0"]
    hyperparams = {"evaluation": {"geo_opt": {"struct_optimizer": "custom"}}}
    patch_model_metadata(
        monkeypatch, model, {**model.metadata, "hyperparams": hyperparams}
    )
    atoms = bulk_atoms("wbm-cu")
    volume, shard_path = atoms.get_volume(), f"{tmp_path}/shard-000-of-001.jsonl"
    for _ in range(2):  # the second run resumes the complete shard
        run_single_point_shard(
            {"wbm-cu": atoms},
            shard_path,
            calculator=CustomRelaxEMT(),
            model=model,
            settings=RelaxationSettings.from_model(model),
        )
    merged_run = merge_discovery_shards(
        [shard_path], model=model, expected_material_ids=["wbm-cu"]
    )
    (record,) = merged_run.records
    assert (record.error, record.converged, record.n_steps) == (None, None, 2)
    assert record.structure is not None
    # compact form: nothing that follows from the matrix and fractional coordinates
    assert {*record.structure["lattice"]} == {"matrix", "pbc"}
    assert {*record.structure["sites"][0]} == {"species", "abc", "properties"}
    relaxed = Structure.from_dict(record.structure)
    assert relaxed.volume == pytest.approx(volume * 0.99**6, rel=1e-12)
    relaxed_atoms = relaxed.to_ase_atoms()
    relaxed_atoms.calc = EMT()
    assert record.energy == pytest.approx(
        relaxed_atoms.get_potential_energy(), abs=1e-12
    )
    # a broken relax method stops the run before any structure is recorded as failed
    monkeypatch.setattr(CustomRelaxEMT, "relax", lambda *_args: None)
    for calculator, match in (
        (CustomRelaxEMT(), "not an int"),
        (EMT(), "relax method"),
    ):
        broken_path = f"{tmp_path}/broken.jsonl"
        with pytest.raises(TypeError, match=match):
            run_single_point_shard(
                {"wbm-cu": atoms},
                broken_path,
                calculator=calculator,
                model=model,
                settings=RelaxationSettings.from_model(model),
            )
        assert read_discovery_shard(broken_path).records == ()
    assert merged_run.run_metadata["settings"] == {
        "max_force": None,
        "max_steps": None,
        "struct_optimizer": "custom",
        "cell_filter": None,
        "max_stress": None,
    }


def test_partition_material_ids_is_deterministic_and_balanced() -> None:
    """Atom balancing and the material-ID hash are independent of insertion order."""
    atoms_by_id = {
        "wbm-3": bulk_atoms("wbm-3", repeat=3),
        "wbm-1": bulk_atoms("wbm-1", repeat=1),
        "wbm-4": bulk_atoms("wbm-4", repeat=4),
        "wbm-2": bulk_atoms("wbm-2", repeat=2),
    }
    reversed_atoms = dict(reversed(atoms_by_id.items()))
    assert material_id_hash(list(atoms_by_id)) == material_id_hash(list(reversed_atoms))
    assert material_id_hash(["wbm-1"]) != material_id_hash(["wbm-2"])
    shards = partition_material_ids(atoms_by_id, 2)
    assert shards == partition_material_ids(reversed_atoms, 2)
    shard_sizes = [
        sum(len(atoms_by_id[material_id]) for material_id in shard) for shard in shards
    ]
    assert shard_sizes == [5, 5]


@pytest.mark.parametrize(
    ("n_shards", "shard_index", "slurm_task_id", "expected"),
    [
        (None, None, None, (1, 0)),
        (10, 7, "7", (10, 7)),
        (10, None, None, "--shard-index is required"),
        # every task of an array without --shard-index would run the whole dataset
        (None, None, "3", "--shard-index is required"),
        (10, 10, None, r"shard_index must be in \[0, 9\], got 10"),
        (0, 0, None, "n_shards must be positive"),
    ],
)
def test_shard_selection(
    monkeypatch: pytest.MonkeyPatch,
    n_shards: int | None,
    shard_index: int | None,
    slurm_task_id: str | None,
    expected: tuple[int, int] | str,
) -> None:
    """Shard flags default to one shard and fail fast when ambiguous or out of range."""
    monkeypatch.delenv("SLURM_ARRAY_TASK_ID", raising=False)
    if slurm_task_id is not None:
        monkeypatch.setenv("SLURM_ARRAY_TASK_ID", slurm_task_id)
    if isinstance(expected, str):
        with pytest.raises(ValueError, match=expected):
            shard_selection(n_shards, shard_index)
    else:
        assert shard_selection(n_shards, shard_index) == expected


def test_shard_record_write_failure_propagates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A failed record write raises without a duplicate failure record and resumes."""
    atoms_by_id = {"wbm-cu": bulk_atoms("wbm-cu"), "wbm-ag": bulk_atoms("wbm-ag")}
    shard_path = f"{tmp_path}/shard-000-of-001.jsonl"
    real_fsync = os.fsync

    def failing_fsync(fd: int) -> None:
        """Fail the first fsync after a record line was written."""
        with open(shard_path, encoding="utf-8") as file:
            if '"type": "record"' in file.read():
                monkeypatch.setattr(os, "fsync", real_fsync)
                raise OSError("disk full")
        real_fsync(fd)

    monkeypatch.setattr(os, "fsync", failing_fsync)
    with pytest.raises(OSError, match="disk full"):
        run_single_point_shard(atoms_by_id, shard_path)
    resumed = run_single_point_shard(atoms_by_id, shard_path)
    assert [record.material_id for record in resumed.records] == ["wbm-cu", "wbm-ag"]


def test_shard_resume_preserves_success_and_failure_records(tmp_path: Path) -> None:
    """Completed and failed attempts are both durable and skipped on resume."""
    atoms_by_id = {
        "wbm-cu": bulk_atoms("wbm-cu"),
        "wbm-si": bulk_atoms("wbm-si", element="Si"),
    }
    shard_path = tmp_path / "shard-000-of-001.jsonl"
    first_run = run_single_point_shard(atoms_by_id, str(shard_path))
    assert [record.material_id for record in first_run.records] == list(atoms_by_id)
    assert first_run.records[0].energy is not None
    assert first_run.records[1].error is not None
    # a failed last record without a GPU peak (CUDA broke) keeps the segment's peaks
    records_by_id = {
        "wbm-cu": RelaxationRecord("wbm-cu", max_rss_gb=2, max_gpu_mem_gb=7),
        "wbm-si": RelaxationRecord("wbm-si", max_rss_gb=3, error="CUDA error"),
    }
    cost_unit = first_run.segments[0].cost_unit(records_by_id)
    assert (cost_unit["max_rss_gb"], cost_unit["max_gpu_mem_gb"]) == (3, 7)

    size_before_resume = os.path.getsize(shard_path)
    resumed = run_single_point_shard(atoms_by_id, str(shard_path))
    assert resumed.records == first_run.records
    assert os.path.getsize(shard_path) == size_before_resume


def test_shard_resume_handles_incomplete_events_and_header_change(
    tmp_path: Path,
) -> None:
    """Resume repairs incomplete events; changed settings and old schemas fail."""
    material_id = "wbm-1"
    shard_path = tmp_path / "shard-000-of-001.jsonl"
    run_single_point_shard({material_id: bulk_atoms(material_id)}, str(shard_path))
    # a segment killed right after starting leaves an open segment without records
    discovery_core._append_shard_event(  # noqa: SLF001
        str(shard_path), {"type": "segment_start", "runtime": EMT_RUNTIME}
    )
    segments = read_discovery_shard(str(shard_path)).segments
    assert [len(segment.material_ids) for segment in segments] == [1, 0]

    with shard_path.open(mode="a", encoding="utf-8") as file:
        file.write('{"type": "record", "material_id":')
    with pytest.raises(ValueError, match="interrupted shard"):
        read_discovery_shard(str(shard_path))

    run_single_point_shard({material_id: bulk_atoms(material_id)}, str(shard_path))
    assert read_discovery_shard(str(shard_path)).segments == segments
    # headers store the hyphenated YAML model_key, not the Model enum name
    mace_path = f"{tmp_path}/mace-shard-000-of-001.jsonl"
    atoms_by_id = {material_id: bulk_atoms(material_id)}
    run_single_point_shard(atoms_by_id, mace_path, model=Model["mace_mp_0"])
    assert read_discovery_shard(mace_path).header.model_key == "mace-mp-0"
    merged_run = merge_discovery_shards(
        [mace_path], model=Model["mace_mp_0"], expected_material_ids=[material_id]
    )
    assert merged_run.run_metadata["model_key"] == "mace-mp-0"
    # pre-v3 headers (Model enum name as model_key) are rejected, not misread
    with open(mace_path, encoding="utf-8") as file:
        header_line, *event_lines = file.readlines()
    old_header = json.loads(header_line) | {"schema_version": 2}
    with open(mace_path, mode="w", encoding="utf-8") as file:
        file.writelines([f"{json.dumps(old_header)}\n", *event_lines])
    with pytest.raises(ValueError, match="Unsupported discovery shard schema 2"):
        read_discovery_shard(mace_path)

    with pytest.raises(ValueError, match="does not match this run"):
        run_single_point_shard(
            {material_id: bulk_atoms(material_id)},
            str(shard_path),
            settings=RelaxationSettings(max_steps=1, cell_filter=None),
        )
    with shard_path.open(mode="a", encoding="utf-8") as file:
        file.write("{malformed}\n")
    with pytest.raises(ValueError, match=r"malformed.*: line 5 "):
        read_discovery_shard(str(shard_path))

    # a kill after the first of two records cannot resume on other hardware
    two_atoms = {"wbm-1": bulk_atoms("wbm-1"), "wbm-2": bulk_atoms("wbm-2", repeat=2)}
    resume_path = tmp_path / "resume" / "shard-000-of-001.jsonl"
    run_single_point_shard(two_atoms, str(resume_path))
    lines = resume_path.read_text().splitlines(keepends=True)
    resume_path.write_text("".join(lines[:3]))  # header, segment_start, 1st record
    other_gpu = EMT_RUNTIME | {"hardware": "other"}
    with pytest.raises(ValueError, match="cannot resume"):
        run_single_point_shard(two_atoms, str(resume_path), runtime=other_gpu)


def test_shard_survives_unserializable_calculator_info(tmp_path: Path) -> None:
    """Arrays in atoms.info serialize; exotic objects downgrade to failure records."""
    array_atoms = bulk_atoms("wbm-array")
    array_atoms.info["forces"] = np.arange(3.0)
    exotic_atoms = bulk_atoms("wbm-exotic")
    exotic_atoms.info["handle"] = object()
    atoms_by_id = {"wbm-array": array_atoms, "wbm-exotic": exotic_atoms}
    shard = run_single_point_shard(atoms_by_id, f"{tmp_path}/shard-000-of-001.jsonl")
    records_by_id = {record.material_id: record for record in shard.records}
    array_record = records_by_id["wbm-array"]
    assert array_record.error is None
    assert array_record.structure is not None
    assert array_record.structure["properties"]["forces"] == [0.0, 1.0, 2.0]
    exotic_record = records_by_id["wbm-exotic"]
    assert exotic_record.structure is None
    assert exotic_record.error is not None
    assert "unserializable relaxation record" in exotic_record.error


@pytest.mark.parametrize("initial_content", ["", '{"type": "header", "model_'])
def test_shard_self_heals_interrupted_header(
    tmp_path: Path,
    initial_content: str,
) -> None:
    """A crash during the very first header append must not require manual repair."""
    shard_path = tmp_path / "shard-000-of-001.jsonl"
    shard_path.write_text(initial_content)
    shard = run_single_point_shard({"wbm-1": bulk_atoms("wbm-1")}, str(shard_path))
    assert [record.material_id for record in shard.records] == ["wbm-1"]


def test_merge_rejects_incomplete_duplicate_and_wrong_coverage(tmp_path: Path) -> None:
    """Strict merge rejects missing or duplicate shards, foreign IDs and ID gaps."""
    material_ids = ["wbm-1", "wbm-2"]
    # gap shards have consistent headers whose assignments leave wbm-3 uncovered
    gap_ids = [*material_ids, "wbm-3"]
    shard_paths: dict[str, list[str]] = {}
    for label, dataset_ids in (("full", material_ids), ("gap", gap_ids)):
        shard_paths[label] = [
            f"{tmp_path}/{label}/shard-{idx:03d}-of-002.jsonl" for idx in (0, 1)
        ]
        for shard_index, material_id in enumerate(material_ids):
            run_single_point_shard(
                {material_id: bulk_atoms(material_id)},
                shard_paths[label][shard_index],
                shard_index=shard_index,
                n_shards=2,
                dataset_material_ids=dataset_ids,
            )
    shard_0, shard_1 = shard_paths["full"]
    merge = partial(
        merge_discovery_shards, model="emt", expected_material_ids=material_ids
    )
    merged_run = merge([shard_0, shard_1])
    assert [record.material_id for record in merged_run.records] == ["wbm-1", "wbm-2"]
    assert merged_run.run_metadata["n_shards"] == 2
    cost = cost_block(merged_run.run_metadata)  # one unit per shard process
    assert [cost[key] for key in ("n_processes", "load_time_sec")] == [2, 3.0]

    incomplete_path = tmp_path / "incomplete" / "shard-000-of-001.jsonl"
    incomplete_atoms = {
        material_id: bulk_atoms(material_id) for material_id in material_ids
    }
    run_single_point_shard(incomplete_atoms, str(incomplete_path))
    shard_lines = incomplete_path.read_text().splitlines()
    incomplete_path.write_text("\n".join(shard_lines[:2]) + "\n")
    with pytest.raises(ValueError, match="records do not match assignment"):
        merge([str(incomplete_path)])

    with pytest.raises(ValueError, match="Expected shard indices"):
        merge([shard_0])
    with pytest.raises(ValueError, match="Expected shard indices"):
        merge([shard_0, shard_0])
    with pytest.raises(
        ValueError, match=r"Inconsistent shard metadata.*\{\'dataset_id_hash\': "
    ):
        merge([shard_0, shard_1], expected_material_ids=["wbm-1", "wbm-foreign"])
    with pytest.raises(
        ValueError, match=r"expected WBM coverage, differing in \['wbm-3'\]"
    ):
        merge(shard_paths["gap"], expected_material_ids=gap_ids)
