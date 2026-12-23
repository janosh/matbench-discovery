"""Tests for the run_diatomics CLI, sharding, and merge behavior."""

import gzip
import json
from collections.abc import Sequence
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest
from ase.data import atomic_numbers, covalent_radii

from matbench_discovery.diatomics import CurveDict
from matbench_discovery.enums import Model
from scripts import run_diatomics
from tests.utils import patch_model_metadata

# synthetic curated exclusions, decoupled from any real model YAML's live pins
CURATED_MODEL = Model["mace_mp_0"]
CURATED_REASONS = {"He-He": "synthetic curated reason"}
# shard-reported reasons that must not leak into a curated model's merged metadata
LEAKED_REASONS = {"excluded_formula_reasons": {"H-H": "must not leak"}}
DIST_ERROR = "--min-dist and --max-dist must be positive with max > min"


@pytest.fixture
def curated_model(monkeypatch: pytest.MonkeyPatch) -> Model:
    """A model whose diatomics metrics carry only CURATED_REASONS."""
    diatomics_metrics = {"excluded_formula_reasons": CURATED_REASONS}
    # keep the real identity fields (model_key etc.) that Model.from_ref scans
    metadata = {**CURATED_MODEL.metadata, "metrics": {"diatomics": diatomics_metrics}}
    patch_model_metadata(monkeypatch, CURATED_MODEL, metadata)
    return CURATED_MODEL


@pytest.mark.parametrize(
    ("argv_tail", "is_error", "expected_text"),
    [
        ("--model emt --min-dist 0", True, DIST_ERROR),
        ("--model emt --min-dist -0.1", True, DIST_ERROR),
        ("--model emt --max-dist 0.1", True, DIST_ERROR),
        ("--model emt --min-dist 2 --max-dist 1", True, DIST_ERROR),
        ("--model mace-mp-0 --write-yaml --max-z 2", True, "--write-yaml requires"),
        ("--model mace-mp-0 --write-yaml --max-dist 4", True, "default --max-dist"),
        ("--model mace-mp-0 --write-yaml --checkpoint a", True, "default --checkpoint"),
        ("--model emt --max-z 0", True, "--max-z must be a positive integer"),
        ("--model emt --n-points 1", True, "--n-points must be >= 2"),
        (
            "--model emt --merge-shards --shard-index 0",
            True,
            "--shard-index is incompatible with --merge-shards",
        ),
        ("--model emt --shard-dir shards", True, "--shard-dir needs --n-shards > 1"),
        # unlike discovery/phonons, an unsharded run writes the final artifact, so
        # --write-yaml needs no --merge-shards
        ("--model mace-mp-0 --write-yaml", False, "--write-yaml"),
        ("--model mace-mp-0", False, "--model mace_mp_0"),
        # shared-runner models are resolved by name, no per-model branching
        ("--model sevennet_0", False, "--model sevennet_0"),
        ("--model alphanet_v1_oam", False, "--model alphanet_v1_oam"),
        # --print-cmd must forward computation params, not just --model (else a copied
        # command silently runs with defaults)
        ("--model mace-mp-0 --min-dist 0.2", False, "--min-dist 0.2"),
        (
            "--model emt --checkpoint /ckpt/model.pt",
            False,
            "--checkpoint /ckpt/model.pt",
        ),
    ],
)
def test_run_diatomics_cli_validation(
    tmp_path: Path,
    argv_tail: str,
    is_error: bool,
    expected_text: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """run_diatomics validates inputs and resolves shared-runner models."""
    args = argv_tail.split()
    if is_error:
        args += ["--out-dir", f"{tmp_path}"]
        with pytest.raises(SystemExit):
            run_diatomics.main(args)
        assert expected_text in capsys.readouterr().err
        return
    assert run_diatomics.main(["--print-cmd", *args]) == 0
    assert expected_text in capsys.readouterr().out


def test_trim_curve_to_finite() -> None:
    """Non-finite samples outside the scored window are trimmed, inside it fatal."""
    finite_curve: CurveDict = {
        "distances": np.geomspace(0.1, 6.0, 30).tolist(),
        "energies": [1.0] * 30,
        "forces": [[[0.0] * 3] * 2] * 30,
    }
    assert run_diatomics.trim_curve_to_finite("Cu-Cu", finite_curve) == finite_curve

    distances = finite_curve["distances"]
    wall_r_min = 0.8 * covalent_radii[atomic_numbers["Cu"]]
    wall_idx = int(np.flatnonzero(np.asarray(distances) >= wall_r_min)[0])
    for formula, bad_idx, value, expected_distances in (
        # Cu wall scoring starts at ~1.06 A; a NaN below that is unscored.
        ("Cu-Cu", 0, np.nan, distances[1:]),
        ("Cu-Cu", wall_idx, np.nan, None),
        # the wall metric must not follow a curve past a failure
        ("Cu-Cu", 3, np.nan, distances[4:]),
        # PBE errors align curves at 6 A, also for H with its ~3.7 A general window
        ("Cu-Cu", -1, np.inf, None),
        ("H-H", -1, np.nan, None),
    ):
        curve = {**finite_curve, "energies": finite_curve["energies"].copy()}
        curve["energies"][bad_idx] = value
        trimmed = run_diatomics.trim_curve_to_finite(formula, curve)
        if expected_distances is None:
            assert trimmed is None, (formula, bad_idx)
        else:
            assert trimmed is not None, (formula, bad_idx)
            assert trimmed["distances"] == expected_distances
            assert len(trimmed["energies"]) == len(expected_distances)
            assert len(trimmed["forces"]) == len(expected_distances)

    empty_curve = {"distances": [], "energies": [], "forces": []}
    assert run_diatomics.trim_curve_to_finite("Cu-Cu", empty_curve) is None


def test_run_diatomics_exclusion_reasons(curated_model: Model) -> None:
    """Curated + run-discovered exclusion reasons and their use in metric drops."""
    assert run_diatomics.get_excluded_formula_reasons(curated_model) == CURATED_REASONS
    # curated reasons win over run-discovered invalid curves (He-He), unknown
    # formulas fall back to the generic invalid-curve reason (X-X), and non-MP
    # formulas (At-At) are never recorded since metrics skip them benchmark-wide
    assert run_diatomics.get_excluded_formula_reasons(
        curated_model, ["He-He", "At-At", "X-X"]
    ) == CURATED_REASONS | {"X-X": "invalid or unsupported curve"}

    # a rerun that produced the curve drops the curated exclusion
    assert run_diatomics.get_excluded_formula_reasons(
        curated_model, ["X-X"], {"He-He": {}}
    ) == {"X-X": "invalid or unsupported curve"}

    # the emt debug calculator has no Model entry, hence no curated exclusions
    assert run_diatomics.get_excluded_formula_reasons("emt", ["X-X"]) == {
        "X-X": "invalid or unsupported curve"
    }


def write_diatomics_shard(
    shard_dir: Path,
    z_value: int,
    curves: dict[str, dict[str, list[float] | list[list[list[float]]]]],
    run_metadata: dict[str, object] | None = None,
    distances: Sequence[float] = tuple(np.geomspace(0.1, 6, 10)),  # as in dry runs
) -> None:
    """Write a minimal run_diatomics shard (one package env unless overridden)."""
    shard_dir.mkdir(parents=True, exist_ok=True)
    shard_path = shard_dir / f"Z{z_value:03d}-diatomics.json.gz"
    shard_data = {
        "homo-nuclear": curves,
        "hetero-nuclear": {},
        "distances": distances,
    }
    metadata = {"versions": {"ase": "3.29.0"}, "n_processes": 1}  # one per file
    shard_data["run_metadata"] = metadata | (run_metadata or {})
    with gzip.open(shard_path, mode="wt") as file:
        json.dump(shard_data, file)


@pytest.mark.parametrize(
    ("model_name", "second_shard_metadata", "should_raise", "shard_date", "dry_run"),
    [
        (CURATED_MODEL.name, LEAKED_REASONS, False, None, False),
        # shards written on an earlier date are picked up via resolve_sharded_prefix
        # and the merged artifact inherits their date
        (CURATED_MODEL.name, LEAKED_REASONS, False, "2020-01-02", False),
        # dry runs merge only *-dry-run-shards and write into dry-run/, so a smoke test
        # can neither read nor clobber a real run's shards or artifact
        (CURATED_MODEL.name, LEAKED_REASONS, False, None, True),
        (
            "emt",
            {"excluded_formula_reasons": {"He-He": "invalid curve"}},
            True,
            None,
            False,
        ),
    ],
    ids=["curated", "prior-date-shards", "dry-run-isolated", "uncurated-raises"],
)
@pytest.mark.usefixtures("curated_model")
def test_run_diatomics_merge_shards_exclusion_gate(
    model_name: str,
    second_shard_metadata: dict[str, object],
    should_raise: bool,
    shard_date: str | None,
    *,
    dry_run: bool,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """merge-shards accepts missing formulas only when YAML-curated."""
    shard_date = shard_date or run_diatomics.today
    dry_suffix = "-dry-run" if dry_run else ""
    shard_dir = tmp_path / f"{shard_date}-diatomics{dry_suffix}-shards"
    curves = {
        "H-H": {
            "energies": [0.0, 1.0],
            "forces": [[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]] * 2,
        }
    }
    write_diatomics_shard(shard_dir, 1, curves)
    write_diatomics_shard(shard_dir, 2, {}, run_metadata=second_shard_metadata)
    cli = f"--model {model_name} --merge-shards --max-z 2 --n-points 10"
    if dry_run:  # --dry-run forces max-z 3, so Li-Li must be present too
        write_diatomics_shard(shard_dir, 3, {"Li-Li": curves["H-H"]})
        # a real run's shards from the same day must be left alone
        write_diatomics_shard(tmp_path / f"{shard_date}-diatomics-shards", 1, curves)
        cli += " --dry-run"
    args = [*cli.split(), "--out-dir", str(tmp_path)]

    if should_raise:
        with pytest.raises(SystemExit) as exc_info:
            run_diatomics.main(args)
        assert exc_info.value.code == 2
        stderr = capsys.readouterr().err
        assert "Missing curves in shards" in stderr
        assert "He-He" in stderr
    else:
        assert run_diatomics.main(args) == 0
        merged_name = f"{shard_date}-diatomics.json.gz"
        merged_path = tmp_path / ("dry-run" if dry_run else "") / merged_name
        if dry_run:
            assert not (tmp_path / merged_name).is_file()
        with gzip.open(merged_path, mode="rt") as file:
            merged_data = json.load(file)
        merged_metadata = merged_data["run_metadata"]
        assert merged_metadata["excluded_formula_reasons"] == CURATED_REASONS
        assert merged_metadata["n_processes"] == (3 if dry_run else 2)


@pytest.mark.parametrize(
    ("grid", "metadata", "message"),
    [
        ((0.1, 5.8, 119), {"checkpoint": None}, "requested distance grid"),
        ((0.1, 6.0, 118), {"checkpoint": None}, "requested distance grid"),
        ((0.1, 6.0, 119), {"checkpoint": "tuned.pt"}, "used tuned.pt"),
        ((0.1, 6.0, 119), {}, "used unrecorded"),
        # default shards get past both checks
        ((0.1, 6.0, 119), {"checkpoint": None}, "Missing curves in shards"),
    ],
)
def test_merge_rejects_unofficial_shards(
    grid: tuple[float, float, int],
    metadata: dict[str, object],
    message: str,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """--write-yaml registers only shards from the default grid and checkpoint."""
    distances = np.geomspace(*grid).tolist()
    for z_value in range(1, 93):
        shard_dir = tmp_path / f"{run_diatomics.today}-diatomics-shards"
        write_diatomics_shard(shard_dir, z_value, {}, metadata, distances)
    cli = f"--model {CURATED_MODEL.name} --merge-shards --write-yaml"
    with pytest.raises(SystemExit):
        run_diatomics.main([*cli.split(), "--out-dir", str(tmp_path)])
    assert message in capsys.readouterr().err
    assert not list(tmp_path.glob("*.json.gz"))


@pytest.mark.parametrize("shard_args", [(), ("--n-shards", "2", "--shard-index", "0")])
def test_run_diatomics_fails_without_curves(
    shard_args: tuple[str, ...],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """All-failed runs exit non-zero naming the model and write no artifact."""
    monkeypatch.setattr(run_diatomics, "predict_curves", Mock(return_value=({}, [])))
    args = ["--model", "emt", "--dry-run", "--out-dir", str(tmp_path), *shard_args]
    with pytest.raises(RuntimeError, match="emt wrote 0"):
        run_diatomics.main(args)
    assert not list((tmp_path / "dry-run").glob("*-diatomics.json.gz"))


@pytest.mark.parametrize("has_prediction", [False, True])
def test_retry_empty_shard(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, has_prediction: bool
) -> None:
    """An empty retry may replace only an empty shard; shards record --checkpoint."""
    shard_dir = tmp_path / f"{run_diatomics.today}-diatomics-shards"
    write_diatomics_shard(shard_dir, 1, {"H-H": {}} if has_prediction else {})
    path = shard_dir / "Z001-diatomics.json.gz"
    previous = path.read_bytes()
    predictions = [({}, ["H-H"]), ({"Li-Li": {"energies": [0.0]}}, [])]
    monkeypatch.setattr(run_diatomics, "predict_curves", Mock(side_effect=predictions))
    args = ["--model", "emt", "--out-dir", str(tmp_path)]
    args += ["--n-shards", "2", "--shard-index", "0", "--max-z", "3"]
    emt = run_diatomics.load_calculator("emt")  # which takes no checkpoint itself
    monkeypatch.setattr(run_diatomics, "load_calculator", Mock(return_value=emt))
    args += ["--checkpoint", "tuned.pt"]
    if has_prediction:
        with pytest.raises(FileExistsError, match="Refusing to empty"):
            run_diatomics.main(args)
        assert path.read_bytes() == previous
    else:
        assert run_diatomics.main(args) == 0
        with gzip.open(shard_dir / "Z003-diatomics.json.gz", mode="rt") as file:
            assert json.load(file)["run_metadata"]["checkpoint"] == "tuned.pt"


def test_partial_run_preserves_predictions(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An unregistered run is refused before it computes what it can't store."""
    # unsharded runs are dated today whatever shards an earlier run left behind
    (tmp_path / "2020-01-02-diatomics-shards").mkdir()
    path = tmp_path / f"{run_diatomics.today}-diatomics.json.gz"
    args = ["--model", "emt", "--out-dir", str(tmp_path), "--max-z", "1"]
    assert run_diatomics.main(args) == 0
    previous = path.read_bytes()
    monkeypatch.setattr(run_diatomics, "load_calculator", Mock(side_effect=OSError))
    with pytest.raises(FileExistsError, match="Refusing to overwrite"):
        run_diatomics.main(args)
    assert path.read_bytes() == previous


@pytest.mark.parametrize(
    ("failure", "message"),
    [
        ("serialization", "Out of range"),
        ("scoring", "missing diatomic curves"),
        ("yaml", "YAML rejected"),
    ],
)
def test_failed_run_preserves_predictions(
    failure: str,
    message: str,
    curated_model: Model,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A failed replacement leaves only the previous artifact."""
    path = tmp_path / f"{run_diatomics.today}-diatomics.json.gz"
    path.write_bytes(b"previous")
    emt = run_diatomics.load_calculator("emt")
    monkeypatch.setattr(run_diatomics, "load_calculator", Mock(return_value=emt))
    energies = np.full(119, np.nan if failure == "serialization" else 0.0)
    curves = {"H-H": {"energies": energies, "forces": np.zeros((119, 2, 3))}}
    monkeypatch.setattr(
        run_diatomics, "predict_curves", Mock(return_value=(curves, []))
    )
    if failure == "yaml":
        monkeypatch.setattr(
            run_diatomics.diatomics, "score_diatomic_curves", Mock(return_value={})
        )
        monkeypatch.setattr(
            run_diatomics.diatomics,
            "write_metrics_to_yaml",
            Mock(side_effect=ValueError(message)),
        )
    args = ["--model", curated_model.name, "--write-yaml", "--out-dir", str(tmp_path)]
    with pytest.raises(ValueError, match=message):
        run_diatomics.main(args)
    assert path.read_bytes() == b"previous"
    assert list(tmp_path.iterdir()) == [path]
