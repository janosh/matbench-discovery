"""Tests for molecular dynamics rollout helpers and benchmark pipeline."""

import dataclasses
import functools
import itertools
import json
import multiprocessing as mp
import os
import platform
import sys
from collections.abc import Callable, Sequence
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import ase.io
import h5py
import numpy as np
import pandas as pd
import pytest
from ase import Atoms, units
from ase.build import bulk
from ase.calculators.calculator import PropertyNotImplementedError, all_changes
from ase.calculators.emt import EMT

from matbench_discovery import atomic_output_path, today
from matbench_discovery.calculators import load_calculator
from matbench_discovery.md import (
    CHECKPOINT_SCHEMA_VERSION,
    REFERENCE_THERMOSTATS,
    NpzValue,
    NvtParams,
    Thermostat,
    find_md_metric_csvs,
    list_reference_systems,
    read_reference_trajectory,
    read_trajectory,
    repack_reference_h5,
    rescore_md_run,
    run_info_path,
    run_md_benchmark,
    run_nvt_md,
    run_nvt_md_resumable,
    validate_pred_trajectory,
    write_reference_h5,
)
from matbench_discovery.metrics import md as md_metrics
from matbench_discovery.trajectory import Trajectory
from tests.utils import DROPPED_SHORT_MD_SYSTEMS

# per-process run provenance of an EMT "model" that took 1.5 s to load
EMT_RUNTIME = load_calculator("emt", task="md")[1] | {"load_time_sec": 1.5}
# 300 K, 0.25 fs, Nose-Hoover (25 fs), every step recorded
CU_PARAMS = NvtParams(
    temperature_kelvin=300,
    time_step_fs=0.25,
    thermostat="nose_hoover",
    thermostat_time_scale_fs=25,
    record_interval=1,
)
TEST_SYSTEMS = ("bulkCu_300K_test", "InP_test")


@pytest.fixture(autouse=True)
def test_system_thermostats(monkeypatch: pytest.MonkeyPatch) -> None:
    """Give the synthetic reference systems a Nose-Hoover (25 fs) protocol entry."""
    import matbench_discovery.md as md_mod

    thermostats = md_mod.REFERENCE_THERMOSTATS | dict.fromkeys(
        TEST_SYSTEMS, ("nose_hoover", 25.0)
    )
    monkeypatch.setattr(md_mod, "REFERENCE_THERMOSTATS", thermostats)


def set_reference_thermostats(thermostats: dict[str, tuple[Thermostat, float]]) -> None:
    """Spawned rescore workers' initializer: the parent's patched thermostats."""
    import matbench_discovery.md as md_mod

    md_mod.REFERENCE_THERMOSTATS = thermostats


def _run_cu_reference_rollout(atoms: Atoms) -> list[Atoms]:
    """80-step 300 K EMT rollout saving every 0.25 fs step (81 frames)."""
    return run_nvt_md(atoms, EMT(), params=CU_PARAMS, n_steps=80)


@pytest.fixture(scope="module")
def cu_emt_frames() -> list[Atoms]:
    """Shared 32-atom Cu EMT rollout (81 frames, dt=0.25 fs); tests must not mutate."""
    return _run_cu_reference_rollout(bulk("Cu", cubic=True) * (2, 2, 2))


def _make_reference_h5(
    tmp_path: Path,
    frames: list[Atoms],
    *,
    system: str = "bulkCu_300K_test",
    labeled: bool = False,
) -> str:
    """Write frames as a 300 K, dt=0.25 fs reference HDF5, optionally labeled."""
    reference = Trajectory.from_ase(frames)
    ref_file = str(tmp_path / ("private-ref.h5" if labeled else "ref.h5"))
    # dt = saved-frame cadence = time_step_fs * record_interval = 0.25 * 1
    if labeled:  # write_reference_h5 strips labels, so write the group directly
        with h5py.File(ref_file, "w") as file:
            group = file.create_group(system)
            reference.to_h5_group(group)
            group.attrs.update(dt_fs=0.25, temperature_kelvin=300.0)
    else:
        write_reference_h5(ref_file, [(system, reference, 0.25, 300.0)])
    return ref_file


def _run_tiny_benchmark(
    ref_file: str,
    out_dir: Path,
    *,
    private_ref_file: str | None = None,
    systems: list[str] | None = None,
    dry_run: bool = False,
) -> pd.DataFrame:
    """Run the tiny EMT benchmark configuration shared by pipeline tests."""
    return run_md_benchmark(
        calculator=EMT(),
        model="emt",
        out_dir=str(out_dir),
        ref_file=ref_file,
        private_ref_file=private_ref_file,
        systems=systems,
        # 5 fs at the reference's 0.25 fs dt, every step recorded: 21 frames
        duration_fs=5,
        dry_run=dry_run,
        runtime=EMT_RUNTIME,
    )


def _fail_save_checkpoint_after(
    monkeypatch: pytest.MonkeyPatch, *, kills: int = 3
) -> dict[str, int]:
    """Simulate requeues after the configured number of checkpoint writes."""
    import matbench_discovery.md as md_mod

    original_savez = md_mod._atomic_savez  # noqa: SLF001
    save_count = {"count": 0}

    def killing_savez(path: str, **arrays: NpzValue) -> None:
        """Save arrays and interrupt the configured checkpoint writes."""
        original_savez(path, **arrays)
        if path.endswith(".ckpt.npz"):
            save_count["count"] += 1
            if save_count["count"] <= kills:
                raise RuntimeError("simulated timeout")

    monkeypatch.setattr(md_mod, "_atomic_savez", killing_savez)
    return save_count


def _resume_until_complete[T](run: Callable[[], T]) -> T:
    """Rerun an interrupted (simulated-timeout) job until it completes."""
    for _attempt in range(8):  # bounded resume loop
        try:
            return run()
        except RuntimeError:
            continue
    raise AssertionError("resume loop did not complete")


def test_reference_h5_roundtrip(tmp_path: Path, cu_emt_frames: list[Atoms]) -> None:
    """Reference HDF5 round-trips data, skips dropped systems, and rejects missing or
    empty systems.
    """
    ref_file = str(tmp_path / "ref.h5")
    trajectory_a = Trajectory.from_ase(cu_emt_frames[:7])
    trajectory_b = Trajectory.from_ase(cu_emt_frames[10:15])
    write_reference_h5(
        ref_file,
        [
            ("sysA_300K", trajectory_a, 0.25, 300.0),
            ("sysB_500K", trajectory_b, 1.5, 500.0),
            # the published DynaMat v1.0 file still holds the dropped short references
            *((name, trajectory_a, 1.0, 500.0) for name in DROPPED_SHORT_MD_SYSTEMS),
        ],
    )

    # neither run nor expected by coverage checks (scripts/evals/md.py)
    assert list_reference_systems(ref_file) == ["sysA_300K", "sysB_500K"]

    trajectory, dt_fs, temperature = read_reference_trajectory(ref_file, "sysB_500K")
    assert dt_fs == 1.5
    assert temperature == 500.0
    np.testing.assert_array_equal(trajectory.positions, trajectory_b.positions)
    assert trajectory.energy is None
    assert trajectory.forces is None
    np.testing.assert_array_equal(trajectory.stress, trajectory_b.stress)

    # max_frames only reads the leading frames (cheap head reads of huge references)
    capped, _dt_fs, _temperature = read_reference_trajectory(
        ref_file, "sysA_300K", max_frames=3
    )
    assert capped.n_frames == 3
    np.testing.assert_array_equal(capped.positions, trajectory_a.positions[:3])

    with pytest.raises(KeyError, match="not in reference"):
        read_reference_trajectory(ref_file, "does_not_exist")

    with pytest.raises(ValueError, match="no systems"):
        write_reference_h5(ref_file, [])


def test_repack_reference_h5(tmp_path: Path, cu_emt_frames: list[Atoms]) -> None:
    """Public migration preserves even excluded groups, signed zeros and attributes."""
    source, dest = str(tmp_path / "source.h5"), str(tmp_path / "packed.h5")
    raw = Trajectory.from_ase(cu_emt_frames[:7])
    public = dataclasses.replace(raw, energy=None, forces=None)
    public.positions[:] = public.positions.round(5)
    public.positions[0, 0, 0] = -0.0
    with h5py.File(source, "w") as file:
        for name in ("active", *DROPPED_SHORT_MD_SYSTEMS):
            group = file.create_group(name)
            public.to_h5_group(group)
            group.attrs.update(dt_fs=0.25, temperature_kelvin=300.0)

    repack_reference_h5(source, dest)
    with h5py.File(source) as original, h5py.File(dest) as packed:
        assert set(packed) == set(original)
        for name in original:
            assert "positions" in original[name]
            assert "positions_scaled" in packed[name]
            assert set(packed[name]) - {"positions_scaled"} == set(original[name]) - {
                "positions"
            }
            trajectory, dt_fs, temperature = read_reference_trajectory(dest, name)
            assert (dt_fs, temperature) == (0.25, 300.0)
            for key, dataset in original[name].items():
                array = getattr(trajectory, key)
                assert array.shape == dataset.shape
                assert array.dtype == dataset.dtype
                assert array.tobytes() == dataset[:].tobytes()
    with pytest.raises(FileExistsError):
        repack_reference_h5(source, source)


@pytest.mark.parametrize("extra", ["forces", "metadata", "units"])
def test_repack_rejects_unknown_data(
    tmp_path: Path, cu_emt_frames: list[Atoms], extra: str
) -> None:
    """Migration must fail before dropping any unexpected data or attributes."""
    source, dest = str(tmp_path / "source.h5"), tmp_path / "packed.h5"
    raw = Trajectory.from_ase(cu_emt_frames[:7])
    write_reference_h5(source, [("system", raw, 0.25, 300.0)])
    with h5py.File(source, "r+") as file:
        if extra == "units":
            file["system/positions"].attrs["units"] = "angstrom"
        else:
            file["system"][extra] = np.zeros(7)
    with pytest.raises(ValueError, match="unexpected public reference data"):
        repack_reference_h5(source, str(dest))
    assert not dest.is_file()


def test_reference_verifies_before_replace(
    tmp_path: Path, cu_emt_frames: list[Atoms], monkeypatch: pytest.MonkeyPatch
) -> None:
    """A silent sign change on disk must abort publication and preserve old bytes."""
    destination = tmp_path / "ref.h5"
    destination.write_bytes(b"old")
    raw = Trajectory.from_ase(cu_emt_frames[:7])
    raw.positions[:] = raw.positions.round(5)
    raw.positions[0, 0, 0] = -0.0
    writer = Trajectory.to_h5_group

    def corrupt(
        trajectory: Trajectory, group: h5py.Group, *, pack_positions: bool
    ) -> None:
        writer(trajectory, group, pack_positions=pack_positions)
        group["positions_scaled"][0, 0, 0] = 0.0

    monkeypatch.setattr(Trajectory, "to_h5_group", corrupt)
    with pytest.raises(ValueError, match="failed lossless round trip"):
        write_reference_h5(str(destination), [("sys", raw, 0.25, 300.0)])
    assert destination.read_bytes() == b"old"


def test_run_nvt_md() -> None:
    """NVT rollout records evenly spaced frames with full results attached."""
    atoms = bulk("Cu", cubic=True) * (2, 2, 2)
    initial_positions = atoms.positions.copy()
    n_steps, record_interval = 50, 10

    params = dataclasses.replace(
        CU_PARAMS, time_step_fs=1, record_interval=record_interval
    )
    frames = run_nvt_md(atoms, EMT(), params=params, n_steps=n_steps)

    assert len(frames) == n_steps // record_interval + 1
    assert [frame.info["md_step"] for frame in frames] == [0, 10, 20, 30, 40, 50]
    # input structure must not be modified
    np.testing.assert_allclose(atoms.positions, initial_positions, rtol=0, atol=0)
    for frame in frames:
        assert np.isfinite(frame.get_potential_energy())
        assert frame.get_forces().shape == (len(atoms), 3)
        assert frame.get_stress(voigt=True).shape == (6,)
        # NVT: cell must stay fixed
        np.testing.assert_allclose(frame.cell.array, atoms.cell.array, rtol=0, atol=0)
    # velocities should be thermalized, i.e. non-zero
    assert np.abs(frames[0].get_velocities()).max() > 0
    # atoms should have moved between frames
    assert np.abs(frames[-1].positions - frames[0].positions).max() > 1e-3


@pytest.mark.parametrize("thermostat", ["nose_hoover", "velocity_rescaling"])
def test_reference_thermostats(thermostat: Thermostat) -> None:
    """Each REFERENCE_THERMOSTATS kind reproduces its reference signature on EMT Cu at
    rest (COM fixed, 3N - 3 degrees of freedom): Nose-Hoover's tau is the kinetic-T
    oscillation period (37-41 fs in the 40 fs references), rescaling pins T (MoS2's).
    """
    taus = {
        kind: {tau for k, tau in REFERENCE_THERMOSTATS.values() if k == kind}
        for kind in ("nose_hoover", "velocity_rescaling")
    }
    assert taus == {"nose_hoover": {40.0}, "velocity_rescaling": {1.0}}
    # dropped references are never run, so they need no protocol entry
    assert len(REFERENCE_THERMOSTATS) == 8
    assert not REFERENCE_THERMOSTATS.keys() & md_metrics.DROPPED_REFERENCE_SYSTEMS
    assert REFERENCE_THERMOSTATS["bulkMoS2_300K_NO-VdW_J.Kioseoglou_VASP"][0] == (
        "velocity_rescaling"
    )
    time_scale_fs = 40.0 if thermostat == "nose_hoover" else 1.0
    atoms = bulk("Cu", cubic=True) * (2, 2, 2)
    params = NvtParams(
        temperature_kelvin=300,
        time_step_fs=1.0,
        thermostat=thermostat,
        thermostat_time_scale_fs=time_scale_fs,
        record_interval=1,
    )
    frames = run_nvt_md(atoms, EMT(), params=params, n_steps=1500, progress_interval=0)
    assert max(abs(frame.get_momenta().sum(axis=0)).max() for frame in frames) < 1e-10
    kinetic = np.array([frame.get_kinetic_energy() for frame in frames[100:]])
    temps = 2 * kinetic / ((3 * len(atoms) - 3) * units.kB)
    # targeting 3N degrees of freedom runs 309.7 K, as ASE 3.29's Nose-Hoover does
    assert abs(temps.mean() - 300) < 2, f"{temps.mean()=:.2f}"
    if thermostat == "nose_hoover":  # measured 37.0-38.3 fs over seeds 0-2
        fluct = (temps - temps.mean()) * np.hanning(len(temps))
        power = np.abs(np.fft.rfft(fluct, n=16 * len(temps))) ** 2
        freqs = np.fft.rfftfreq(16 * len(temps), d=1.0)  # 1/fs
        in_band = (freqs > 1 / 400) & (freqs < 1 / 10)
        period_fs = 1 / freqs[in_band][np.argmax(power[in_band])]
        assert 36 < period_fs < 44, f"{period_fs=:.1f}"  # tdamp=40 fs gives ~390 fs
    else:  # spread 0.08-0.11x canonical (44 K)
        assert temps.std() < 0.2 * 300 * np.sqrt(2 / (3 * len(atoms) - 3))


class OnDemandStressEMT(EMT):
    """EMT that computes stress only on request (like hyff or metatomic), raising
    stress_error instead when set, and counts its evaluations.
    """

    def __init__(self, stress_error: Exception | None = None) -> None:
        """Raise stress_error on stress requests if set."""
        super().__init__()
        self.stress_error, self.n_calls = stress_error, 0

    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: Sequence[str] = ("energy",),
        system_changes: Sequence[str] = all_changes,
    ) -> None:
        """EMT results, only those requested (stress only when computable)."""
        self.n_calls += 1
        if "stress" in properties and self.stress_error is not None:
            raise self.stress_error
        super().calculate(atoms, properties, system_changes)
        self.results = {key: self.results[key] for key in properties}


def test_run_nvt_md_stress_probe() -> None:
    """Stress is recorded from the integrator's evaluation, one per step; only
    PropertyNotImplementedError means "no stress"; real errors propagate.
    """
    n_steps = 4
    calc = OnDemandStressEMT()
    atoms = bulk("Cu", cubic=True)
    atoms[0].symbol = "Ni"  # unequal masses expose FixCom's force projection
    atoms.positions[1] += [0.03, 0.04, 0.05]
    frames = run_nvt_md(atoms, calc, params=CU_PARAMS, n_steps=n_steps)
    assert calc.n_calls == n_steps + 1  # step 0 plus one per step, not two
    for frame in frames:  # each frame's own results, none left from an earlier step
        np.testing.assert_array_equal(frame.get_forces(), frame.calc.results["forces"])
        for prop in ("energy", "forces", "stress"):
            np.testing.assert_allclose(
                frame.calc.results[prop],
                EMT().get_property(prop, frame.copy()),
                rtol=0,
                atol=1e-12,
            )

    calc = OnDemandStressEMT(PropertyNotImplementedError("no stress"))
    frames = run_nvt_md(bulk("Cu", cubic=True), calc, params=CU_PARAMS, n_steps=2)
    assert calc.n_calls == 4  # step 0 retried once without stress, then one per step
    assert len(frames) == 3
    assert frames[-1].calc.results["energy"] != frames[0].calc.results["energy"]
    assert all("stress" not in frame.calc.results for frame in frames)
    calc = OnDemandStressEMT(RuntimeError("CUDA out of memory"))
    with pytest.raises(RuntimeError, match="CUDA out of memory"):
        run_nvt_md(bulk("Cu", cubic=True), calc, params=CU_PARAMS, n_steps=2)


def test_run_nvt_md_rejects_old_ase_and_divergence(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """An ASE that ignores the fixed COM never runs MD; a diverged rollout stops at
    the first non-finite step.
    """
    import matbench_discovery.md as md_mod

    atoms = bulk("Cu", cubic=True)
    calc = EMT()
    original_calculate = EMT.calculate
    n_calls = itertools.count()

    def diverging_calculate(self: EMT, *args: object) -> None:
        """EMT results, with NaN forces from the 4th evaluation on."""
        original_calculate(self, *args)
        if next(n_calls) >= 3:
            self.results["forces"] *= np.nan

    with monkeypatch.context() as patch:
        patch.setattr(EMT, "calculate", diverging_calculate)
        with pytest.raises(FloatingPointError, match=r"non-finite .* md_step=[1-3]$"):
            run_nvt_md(atoms, calc, params=CU_PARAMS, n_steps=50)
    monkeypatch.setattr(md_mod.ase, "__version__", "3.29.0")
    with pytest.raises(RuntimeError, match=r"MD needs ase>=3.30, got 3\.29\.0"):
        run_nvt_md(atoms, calc, params=CU_PARAMS, n_steps=2)


def test_run_nvt_md_seed_reproducibility() -> None:
    """Equal seeds reproduce trajectories while different seeds diverge."""
    atoms = bulk("Cu", cubic=True)

    seeded = functools.partial(run_nvt_md, atoms, EMT(), n_steps=10)
    frames_a = seeded(params=dataclasses.replace(CU_PARAMS, seed=42))
    frames_b = seeded(params=dataclasses.replace(CU_PARAMS, seed=42))
    frames_c = seeded(params=dataclasses.replace(CU_PARAMS, seed=7))

    np.testing.assert_allclose(
        frames_a[-1].positions, frames_b[-1].positions, rtol=0, atol=0
    )
    assert np.abs(frames_a[-1].positions - frames_c[-1].positions).max() > 1e-6


def test_evaluate_md_system(tmp_path: Path, cu_emt_frames: list[Atoms]) -> None:
    """Self and 2x-strided (dt doubled) copies score ~0; stress-less pred gives NaN."""
    # pred = leading half of the rollout re-saved at 2x stride (41 -> 21 frames, 0.5 fs
    # apart), round-tripped through extxyz so energies/forces/stress survive file IO
    pred_path = tmp_path / "pred.extxyz"
    ase.io.write(pred_path, cu_emt_frames[:41:2])
    strided_pred = read_trajectory(str(pred_path))
    ref_dt = 0.25  # 1 saved frame per 0.25 fs MD step

    def evaluate(pred: list[Atoms], pred_dt: float) -> dict[str, float]:
        """Score pred against the full 81-frame reference rollout."""
        return md_metrics.evaluate_md_system(
            cu_emt_frames,
            pred,
            ref_time_step_fs=ref_dt,
            pred_time_step_fs=pred_dt,
            n_rdf_bins=100,
        )

    self_metrics = evaluate(cu_emt_frames, ref_dt)
    # energy/force RMSEs need private labels, so they come from run_md_benchmark only
    # 20 fs matched span: the 25% cap drops the leading 5 fs (frames 0-19 of 81)
    window = {"equilibration_fs": 5.0, "scored_span_fs": 15.0}
    assert set(self_metrics) == set(md_metrics.PER_SYSTEM_METRIC_COLS) - {
        "energy_rmse",
        "force_rmse",
    } | set(window)
    # identical inputs go through identical arithmetic -> exactly zero
    assert self_metrics == dict.fromkeys(self_metrics, 0.0) | window

    # the equilibration crop drops frames 0-19 of both trajectories from every
    # observable, so a displaced atom is only scored from frame 20 on
    for frame_idx, is_scored in ((0, False), (19, False), (20, True), (80, True)):
        frames = [frame.copy() for frame in cu_emt_frames]  # copies have no stress
        frames[frame_idx].positions[0] += 0.5
        for metrics in (
            evaluate(frames, ref_dt),
            md_metrics.evaluate_md_system(  # displaced reference
                frames,
                cu_emt_frames,
                ref_time_step_fs=ref_dt,
                pred_time_step_fs=ref_dt,
                n_rdf_bins=100,
            ),
        ):
            for key in ("rdf_error", "adf_error", "vdos_error"):
                assert (metrics[key] > 0) == is_scored, f"{frame_idx=} {key}"

    # likewise the pressure metrics: a stress offset on one frame of either
    # trajectory only counts from frame 20 on
    full = Trajectory.from_ase(cu_emt_frames)
    assert full.stress is not None
    for frame_idx, is_scored in ((0, False), (19, False), (20, True), (80, True)):
        stress = full.stress.copy()
        stress[frame_idx, :3] += 0.01  # -1.6 GPa on that frame's pressure
        offset = dataclasses.replace(full, stress=stress)
        for ref, pred in ((full, offset), (offset, full)):
            metrics = md_metrics.evaluate_md_system(
                ref, pred, ref_time_step_fs=ref_dt, pred_time_step_fs=ref_dt
            )
            for key in ("pressure_mae", "pressure_wasserstein", "pressure_error"):
                assert (metrics[key] > 0) == is_scored, f"{frame_idx=} {key}"

    # the strided copy samples a subset of the same time window, so errors are only
    # sampling noise: measured rdf 0.085%, adf 0.030%, pressure_mae 7e-4 GPa. A wrong
    # pred dt (rdf 10%) or untruncated ref (rdf 15%) far exceed the bounds.
    # pressure_error (histogram overlap of 21 vs 41 values) is too noisy here. The
    # vDOS compares both on the common 0.5 fs grid, so only the extxyz rounding of
    # positions is left (differencing each at its own spacing scored 1.6%).
    strided_metrics = evaluate(strided_pred, 2 * ref_dt)
    assert strided_metrics["vdos_error"] < 1e-3
    for key, max_err in {
        "rdf_error": 0.5,
        "adf_error": 0.2,
        "pressure_mae": 0.01,
        "pressure_wasserstein": 0.01,
    }.items():
        assert 0 < strided_metrics[key] < max_err, f"{key}={strided_metrics[key]}"

    # pred frames without stress yield NaN pressure metrics, not errors
    no_stress_pred = [
        Atoms(frame.numbers, positions=frame.positions, cell=frame.cell, pbc=True)
        for frame in strided_pred
    ]
    no_stress = evaluate(no_stress_pred, 2 * ref_dt)
    assert no_stress["rdf_error"] == strided_metrics["rdf_error"]
    for key in ("pressure_mae", "pressure_wasserstein", "pressure_error"):
        assert np.isnan(no_stress[key]), key

    model_metrics = md_metrics.calc_md_metrics(pd.DataFrame([strided_metrics]))
    assert model_metrics["n_systems"] == 1
    assert "combined_score" not in model_metrics  # CMDS is site-computed, not stored


def test_validate_pred_trajectory(tmp_path: Path, cu_emt_frames: list[Atoms]) -> None:
    """Complete rollouts validate while malformed variants return None."""
    atoms = cu_emt_frames[0]
    # first 40 MD steps recorded every 10 steps: md_step 0, 10, ..., 40
    frames = cu_emt_frames[:41:10]
    assert len(frames) == 5
    good = tmp_path / "pred.extxyz"
    ase.io.write(good, frames)
    params = dataclasses.replace(CU_PARAMS, record_interval=10)

    def write_sidecar(
        path: Path, nvt_params: object, ase_version: str = ase.__version__
    ) -> None:
        """Record nvt_params and the ASE version in the rollout's run-info sidecar."""
        run_info = {"nvt_params": nvt_params, "versions": {"ase": ase_version}}
        Path(run_info_path(str(path))).write_text(
            json.dumps(run_info), encoding="utf-8"
        )

    def validate(
        path: Path, *, expected: int = 5, ref: Atoms = atoms
    ) -> list[Atoms] | None:
        """Validate a rollout against the expected frame and atom metadata."""
        return validate_pred_trajectory(
            str(path),
            expected_frames=expected,
            ref_atoms=ref,
            params=params,
            model="emt",
            runtime=None,
        )

    # only a sidecar recording exactly these rollout parameters reuses: none (legacy
    # rollout), an older protocol's (no thermostat) or other values recompute, and a
    # corrupt sidecar fails loudly instead of skipping the check
    assert validate(good) is None
    sidecar = Path(run_info_path(str(good)))
    legacy_params = dataclasses.asdict(params)
    del legacy_params["thermostat"]
    for recorded, expected_valid in (
        (legacy_params, False),
        (dataclasses.asdict(dataclasses.replace(params, time_step_fs=0.5)), False),
        (
            dataclasses.asdict(
                dataclasses.replace(params, thermostat="velocity_rescaling")
            ),
            False,
        ),
        (dataclasses.asdict(dataclasses.replace(params, seed=1)), False),
        (dataclasses.asdict(params), True),
    ):
        write_sidecar(good, recorded)
        assert (validate(good) is not None) is expected_valid, f"{recorded=}"
    valid = validate(good)
    assert valid is not None
    assert len(valid) == 5
    # rounding by md_pack_rollouts.py passes, another structure doesn't
    for shift, expected_valid in ((3e-6, True), (1e-4, False)):
        shifted = atoms.copy()
        shifted.positions[0, 0] += shift
        assert (validate(good, ref=shifted) is not None) is expected_valid, shift
    write_sidecar(good, dataclasses.asdict(params), ase_version="3.29.0")
    assert validate(good) is None  # 3N - 3 degrees of freedom only since 3.30
    sidecar.write_text("{truncated", encoding="utf-8")
    with pytest.raises(ValueError, match="Corrupt MD run-info sidecar"):
        validate(good)
    write_sidecar(good, dataclasses.asdict(params))

    assert validate(good, expected=6) is None  # frame-count mismatch
    missing = tmp_path / "missing.extxyz"
    write_sidecar(missing, dataclasses.asdict(params))
    assert validate(missing) is None  # unreadable

    truncated = tmp_path / "trunc.extxyz"
    ase.io.write(truncated, frames[:3])
    write_sidecar(truncated, dataclasses.asdict(params))
    assert validate(truncated) is None  # too few frames

    assert validate(good, ref=bulk("Al", cubic=True) * (2, 2, 2)) is None  # symbols

    for name, mutate in {
        "nan": lambda frames: frames[2].positions.__setitem__((0, 0), np.nan),
        "no_momenta": lambda frames: frames[2].set_momenta(None),
        "nan_velocities": lambda frames: (
            frames[2].arrays["momenta"].__setitem__((0, 0), np.nan)
        ),
        "step": lambda frames: frames[2].info.__setitem__("md_step", 999),
        "cell": lambda frames: frames[2].set_cell(frames[2].cell * 1.001),
        "pbc": lambda frames: frames[2].set_pbc((True, True, False)),
    }.items():
        bad_frames = [frame.copy() for frame in frames]
        mutate(bad_frames)
        bad_path = tmp_path / f"{name}.extxyz"
        ase.io.write(bad_path, bad_frames)
        write_sidecar(bad_path, dataclasses.asdict(params))
        assert validate(bad_path) is None, f"{name} should fail validation"


# params of _run_short_resumable: every 10th 0.25 fs step recorded
SHORT_PARAMS = dataclasses.replace(CU_PARAMS, record_interval=10)


def _run_short_resumable(
    atoms: Atoms,
    out_path: str,
    runtime: dict[str, object] = EMT_RUNTIME,
    params: NvtParams = SHORT_PARAMS,
    checkpoint_every_n_frames: int = 2,
) -> list[Atoms]:
    """Run the short deterministic resumable rollout used by resume tests."""
    return run_nvt_md_resumable(
        atoms,
        EMT(),
        out_path=out_path,
        params=params,
        n_steps=60,  # 60 // 10 + 1 = 7 frames (odd -> last frame skips checkpoint)
        checkpoint_every_n_frames=checkpoint_every_n_frames,
        progress_interval=0,
        runtime=runtime,
    )


@pytest.mark.parametrize(
    "params",
    [
        SHORT_PARAMS,
        # isokinetic rescaling (MoS2's reference thermostat) at 300 K
        dataclasses.replace(
            SHORT_PARAMS, thermostat="velocity_rescaling", thermostat_time_scale_fs=0.25
        ),
    ],
    ids=["nose_hoover", "velocity_rescaling"],
)
@pytest.mark.parametrize("interval", [1, 2])
def test_run_nvt_md_resume_reproduces(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, params: NvtParams, interval: int
) -> None:
    """Repeated resume reproduces an uninterrupted run and accumulates its cost."""
    import matbench_discovery.md as md_mod

    # every perf_counter call advances 1 s, so steady-state run time is deterministic
    clock = SimpleNamespace(perf_counter=itertools.count().__next__)
    monkeypatch.setattr(md_mod, "time", clock)
    atoms = bulk("Cu", cubic=True) * (2, 2, 2)
    ref_path = str(tmp_path / "ref.extxyz")
    run = functools.partial(
        _run_short_resumable, params=params, checkpoint_every_n_frames=interval
    )
    reference = run(atoms, ref_path)
    assert len(reference) == 7

    # simulate timeouts: raise after each of the first 3 checkpoint writes, then let
    # the run finish; the outer loop reruns (resuming) until it completes
    save_count = _fail_save_checkpoint_after(monkeypatch)

    out_path = str(tmp_path / "out.extxyz")
    resumed = _resume_until_complete(lambda: run(atoms, out_path))
    assert save_count["count"] >= 3, "test did not exercise interruptions"

    assert len(resumed) == len(reference)
    for frame, ref_frame in zip(resumed, reference, strict=True):
        assert frame.info["md_step"] == ref_frame.info["md_step"]
        np.testing.assert_allclose(
            frame.positions, ref_frame.positions, rtol=0, atol=1e-14
        )
        np.testing.assert_allclose(
            frame.get_velocities(), ref_frame.get_velocities(), rtol=0, atol=1e-14
        )
    # staged artifacts cleaned up on completion
    assert not os.path.isfile(f"{tmp_path}/out.part.extxyz")
    assert not os.path.isfile(f"{out_path}.ckpt.npz")
    # every session's model load and process count accumulate across resumes
    run_info = json.loads(Path(run_info_path(out_path)).read_text(encoding="utf-8"))
    n_sessions = 4  # 3 simulated timeouts + the completing session
    assert run_info["n_processes"] == n_sessions
    assert run_info["load_time_sec"] == pytest.approx(1.5 * n_sessions)
    assert run_info["cost_source"] == "runner"
    assert run_info["hardware"] == EMT_RUNTIME["hardware"]
    # run time sums over all 4 sessions: equal to the uninterrupted run's, while
    # the last session alone took only 1 tick
    ref_info = json.loads(Path(run_info_path(ref_path)).read_text(encoding="utf-8"))
    assert run_info["run_time_sec"] == ref_info["run_time_sec"] == 1 + 7 // interval


def test_run_nvt_md_resumable_skips_truncated_tail(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture
) -> None:
    """A tail cut off mid-frame after the checkpoint still resumes the prefix, while a
    trajectory missing checkpointed frames raises.
    """
    atoms = bulk("Cu", cubic=True) * (2, 2, 2)
    out_path = str(tmp_path / "out.extxyz")
    _fail_save_checkpoint_after(monkeypatch, kills=1)
    with pytest.raises(RuntimeError, match="simulated timeout"):
        _run_short_resumable(atoms, out_path)
    part = tmp_path / "out.part.extxyz"
    checkpointed = part.read_bytes()
    for lost_tail in (None, checkpointed[:-1]):  # copied incompletely: never restart
        part.unlink() if lost_tail is None else part.write_bytes(lost_tail)
        with pytest.raises(ValueError, match="but its checkpoint needs"):
            _run_short_resumable(atoms, out_path)
    part.write_bytes(checkpointed + b"32\nLattice='7 0 0 0 7 0 0 0 7'\nCu 0.0 0")

    frames = _run_short_resumable(atoms, out_path)
    assert "resuming" in capsys.readouterr().out
    assert [frame.info["md_step"] for frame in frames] == list(range(0, 70, 10))


def test_run_nvt_md_resumable_rejects_foreign_part(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A second process on the same rollout fails at the next frame, and frames other
    than the recorded steps in order are never promoted.
    """
    import matbench_discovery.md as md_mod

    atoms = bulk("Cu", cubic=True) * (2, 2, 2)
    out_path = str(tmp_path / "out.extxyz")
    part = tmp_path / "out.part.extxyz"
    original_snapshot = md_mod._snapshot_frame  # noqa: SLF001

    def snapshot_after_foreign_write(atoms: Atoms, md_step: int) -> Atoms:
        """Append another writer's frame before step 30 is recorded."""
        frame = original_snapshot(atoms, md_step)
        if md_step == 30:
            ase.io.write(part, frame, append=True)
        return frame

    with monkeypatch.context() as patch:
        patch.setattr(md_mod, "_snapshot_frame", snapshot_after_foreign_write)
        with pytest.raises(RuntimeError, match="is another process running"):
            _run_short_resumable(atoms, out_path)
    part.unlink()
    os.remove(f"{out_path}.ckpt.npz")

    def mislabeled_snapshot(atoms: Atoms, md_step: int) -> Atoms:
        """Label step 30 as step 20, so the frame count still matches."""
        return original_snapshot(atoms, 20 if md_step == 30 else md_step)

    monkeypatch.setattr(md_mod, "_snapshot_frame", mislabeled_snapshot)
    with pytest.raises(RuntimeError, match="aren't the 7 recorded steps in order"):
        _run_short_resumable(atoms, out_path)
    assert not os.path.isfile(out_path)


def test_run_nvt_md_resumable_killed_before_promotion(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A kill between writing the sidecar and promoting the trajectory never pairs an
    older rollout of other params with the new sidecar, and the rerun completes.
    """
    import matbench_discovery.md as md_mod

    atoms = bulk("Cu", cubic=True) * (2, 2, 2)
    out_path = str(tmp_path / "out.extxyz")
    other_params = dataclasses.replace(SHORT_PARAMS, seed=1)
    _run_short_resumable(atoms, out_path, params=other_params)
    original_write = md_mod.atomic_write_json

    def write_and_die(path: str, data: object, *, indent: int | None = None) -> None:
        """Write the sidecar, then die."""
        original_write(path, data, indent=indent)
        raise KeyboardInterrupt

    with monkeypatch.context() as patch:
        patch.setattr(md_mod, "atomic_write_json", write_and_die)
        with pytest.raises(KeyboardInterrupt):
            _run_short_resumable(atoms, out_path)
    assert not os.path.isfile(out_path)  # seed 1's rollout, which would validate

    frames = _run_short_resumable(atoms, out_path)
    reference = _run_short_resumable(atoms, str(tmp_path / "ref.extxyz"))
    np.testing.assert_allclose(
        frames[-1].positions, reference[-1].positions, rtol=0, atol=1e-14
    )


def test_run_nvt_md_resumable_ignores_corrupt_checkpoint(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Corrupt checkpoints fail closed and trigger a clean rollout, while one that
    can't be read raises and keeps the trajectory.
    """
    atoms = bulk("Cu", cubic=True) * (2, 2, 2)
    out_path = str(tmp_path / "out.extxyz")
    (tmp_path / "out.extxyz.ckpt.npz").write_bytes(b"not a real npz checkpoint")
    part = tmp_path / "out.part.extxyz"
    part.write_text("garbage not extxyz\n")

    with monkeypatch.context() as patch:
        patch.setattr(np, "load", Mock(side_effect=PermissionError("not yours")))
        with pytest.raises(PermissionError, match="not yours"):
            _run_short_resumable(atoms, out_path)
    assert part.is_file()

    frames = _run_short_resumable(atoms, out_path)
    assert len(frames) == 7  # 60 // 10 + 1, recomputed cleanly
    assert os.path.isfile(out_path)


@pytest.mark.parametrize(
    "changed",
    [
        None,
        {"seed": 1},
        {"temperature_kelvin": 301.0},
        {"time_step_fs": 0.5},
        {"thermostat": "velocity_rescaling"},
        {"thermostat_time_scale_fs": 40.0},
        {"schema": CHECKPOINT_SCHEMA_VERSION + 1},
    ],
    ids=[
        "unchanged",
        "seed",
        "temperature",
        "time_step",
        "thermostat",
        "thermostat_time_scale",
        "schema",
    ],
)
def test_load_checkpoint_rejects_changed_run_parameters(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture,
    changed: dict[str, float | str] | None,
) -> None:
    """Checkpoints resume only with same seed, T, dt, thermostat, schema, hardware and
    package versions.
    """
    import matbench_discovery.md as md_mod

    atoms = bulk("Cu", cubic=True) * (2, 2, 2)
    out_path = str(tmp_path / "out.extxyz")
    # interrupt right after the first checkpoint write to leave a resumable state
    _fail_save_checkpoint_after(monkeypatch, kills=1)
    with pytest.raises(RuntimeError, match="simulated timeout"):
        _run_short_resumable(atoms, out_path)
    ckpt_path = f"{out_path}.ckpt.npz"
    assert os.path.isfile(ckpt_path)

    param_changes = dict(changed or {})
    if "schema" in param_changes:  # a newer code version bumped the checkpoint layout
        monkeypatch.setattr(
            md_mod, "CHECKPOINT_SCHEMA_VERSION", param_changes.pop("schema")
        )
    params = dataclasses.replace(SHORT_PARAMS, **param_changes)
    loaded = md_mod._load_checkpoint(  # noqa: SLF001
        ckpt_path, atoms=atoms, params=params, n_steps=60
    )
    if changed is not None:
        assert loaded is None, f"stale checkpoint resumed after {changed=}"
        reason = "schema mismatch" if "schema" in changed else "parameters mismatch"
        assert reason in capsys.readouterr().out
    else:  # control: the untouched checkpoint must resume, else the cases are vacuous
        assert loaded is not None
        # first checkpoint holds frames at steps 0 and 10 (checkpoint every 2 frames)
        assert int(loaded[0]["nsteps"]) == 10
        _, dynamics = md_mod._thermalized_nvt_dynamics(atoms, EMT(), params)  # noqa: SLF001
        md_mod._restore_dynamics_state(dynamics, loaded[0])  # noqa: SLF001
        np.testing.assert_array_equal(dynamics.atoms.positions, loaded[0]["q"])
        np.testing.assert_array_equal(dynamics.atoms.get_momenta(), loaded[0]["p"])
        shifted = atoms.copy()
        shifted.positions[0, 0] += 1e-5
        assert (
            md_mod._load_checkpoint(  # noqa: SLF001
                ckpt_path, atoms=shifted, params=params, n_steps=60
            )
            is None
        )
        # ... but not on other hardware or another ASE, leaving it for a matching resume
        for other in ({"hardware": "NVIDIA H200"}, {"versions": {"ase": "3.31.0"}}):
            with pytest.raises(ValueError, match="cannot resume under different run"):
                _run_short_resumable(atoms, out_path, runtime=EMT_RUNTIME | other)
        assert os.path.isfile(ckpt_path)


def test_run_md_benchmark_dry_run_skips_unsupported_systems(
    tmp_path: Path, cu_emt_frames: list[Atoms]
) -> None:
    """EMT dry runs roll out the first reference system with elements EMT supports."""
    indium_frames = [
        Atoms(["In"] * len(frame), positions=frame.positions, cell=frame.cell, pbc=True)
        for frame in cu_emt_frames
    ]
    ref_file = str(tmp_path / "ref.h5")
    write_reference_h5(
        ref_file,
        [
            ("InP_test", Trajectory.from_ase(indium_frames), 0.25, 300.0),
            ("bulkCu_300K_test", Trajectory.from_ase(cu_emt_frames), 0.25, 300.0),
        ],
    )
    df_md = _run_tiny_benchmark(ref_file, tmp_path / "out", dry_run=True)
    assert list(df_md.index) == ["bulkCu_300K_test"]
    with pytest.raises(ValueError, match=r"No system in \['InP_test'\] has elements"):
        _run_tiny_benchmark(
            ref_file, tmp_path / "out", systems=["InP_test"], dry_run=True
        )


@pytest.mark.parametrize("dry_run", [True, False])
def test_run_md_benchmark(
    tmp_path: Path, cu_emt_frames: list[Atoms], *, dry_run: bool
) -> None:
    """Dry and full runs return metrics while only full runs persist outputs."""
    ref_file = _make_reference_h5(tmp_path, cu_emt_frames)
    out_dir = tmp_path / "out"

    def run(*, dry: bool = False, systems: list[str] | None = None) -> pd.DataFrame:
        """Run the benchmark in dry or persistent mode."""
        return _run_tiny_benchmark(ref_file, out_dir, systems=systems, dry_run=dry)

    df_md = run(dry=dry_run)
    assert list(df_md.index) == ["bulkCu_300K_test"]
    # energy/force RMSEs need a private reference
    metric_cols = set(md_metrics.PER_SYSTEM_METRIC_COLS) - {"energy_rmse", "force_rmse"}
    assert metric_cols <= set(df_md.columns)

    if dry_run:
        assert not out_dir.exists()  # dry run must not write outputs
        assert "run_time_sec" not in df_md  # in-memory rollout leaves no sidecar
        return

    assert (out_dir / f"{today}-emt-md-metrics.csv.gz").is_file()
    rollout = out_dir / "bulkCu_300K_test-nvt-emt.extxyz"
    # completed rollout leaves a run-info sidecar whose cost lands in the CSV row
    run_info_file = out_dir / "bulkCu_300K_test-nvt-emt-run-info.json"
    run_info = json.loads(run_info_file.read_text())
    # audit-only provenance stays in the sidecar (not copied into CSV rows)
    assert {"nvt_params", "completed_at", "hostname", "versions"} <= set(run_info)
    # the reference's dt and REFERENCE_THERMOSTATS entry set the protocol; 5 fs at
    # 0.25 fs dt is 20 steps, 21 frames
    assert run_info["nvt_params"] == {
        "temperature_kelvin": 300.0,
        "time_step_fs": 0.25,
        "thermostat": "nose_hoover",
        "thermostat_time_scale_fs": 25.0,
        "record_interval": 1,
        "seed": 0,
    }
    assert len(read_trajectory(str(rollout))) == 21
    assert run_info["versions"]["python"] == platform.python_version()
    assert df_md.loc["bulkCu_300K_test", "run_time_sec"] > 0
    assert isinstance(df_md.loc["bulkCu_300K_test", "hardware"], str)
    row = df_md.loc["bulkCu_300K_test"]
    # acceleration "none": CSV encoding of an empty flag list
    cost = (row["cost_source"], row["load_time_sec"], row["acceleration"])
    assert cost == ("runner", 1.5, "none")
    assert df_md.loc["bulkCu_300K_test", "n_atoms"] == 32  # 2x2x2 cubic Cu cell
    if sys.platform != "win32":  # Windows lacks the resource module
        assert df_md.loc["bulkCu_300K_test", "max_rss_gb"] > 0
    # second run reuses the existing rollout but still reports its recorded cost; an
    # explicit (duplicated) selection names the CSV after the matched systems
    rollout_mtime = rollout.stat().st_mtime
    df_rerun = run(systems=["bulkCu_300K_test"] * 2)
    assert rollout.stat().st_mtime == rollout_mtime
    assert (out_dir / f"{today}-emt-md-metrics-bulkCu_300K_test.csv.gz").is_file()
    assert df_rerun.loc["bulkCu_300K_test", "run_time_sec"] == pytest.approx(
        df_md.loc["bulkCu_300K_test", "run_time_sec"]
    )
    # Changing a live calculator or its weights must not reuse or overwrite
    # an otherwise valid trajectory, even though its filename still matches.
    assert run_info["model_key"] == "emt"
    for key, value in (
        ("dtype", "float32"),
        ("model_key", "other"),
        ("checkpoint_sha256", "old"),
        ("versions", {"ase": "3.30.0", "torch": "2.13"}),
    ):
        run_info_file.write_text(json.dumps(run_info | {key: value}))
        with pytest.raises(ValueError, match=f"cannot resume .*{key}"):
            run()
        assert rollout.stat().st_mtime == rollout_mtime
    run_info_file.write_text(json.dumps(run_info | {"model_key": "other"}))
    with pytest.raises(ValueError, match="rollout belongs to other"):
        rescore_md_run(
            model="emt", out_dir=str(out_dir), ref_file=ref_file, duration_fs=5
        )
    # a dry run next to the finished rollout neither validates nor rewrites it
    assert "run_time_sec" not in run(dry=True)
    assert rollout.stat().st_mtime == rollout_mtime


def test_rescore_md_run(
    tmp_path: Path, cu_emt_frames: list[Atoms], monkeypatch: pytest.MonkeyPatch
) -> None:
    """A CPU-only rescore rebuilds every stale shard and full-run CSV row, minus the
    rows of dropped reference systems.
    """
    import matbench_discovery.md as md_mod

    # two systems with different references, run as one --systems shard each plus a
    # full run reusing their rollouts: the three CSV layouts of a production run dir
    ref_file = str(tmp_path / "ref.h5")
    references = (cu_emt_frames, cu_emt_frames[::-1])
    write_reference_h5(
        ref_file,
        [
            (name, Trajectory.from_ase(frames), 0.25, 300.0)
            for name, frames in zip(TEST_SYSTEMS, references, strict=True)
        ],
    )
    out_dir = tmp_path / "out[run]"  # glob metacharacters in the path are literal

    def rescore(seed: int = 0, workers: int = 1) -> list[str]:
        """Rescore the tiny run without a calculator."""
        return rescore_md_run(
            model="emt",
            out_dir=str(out_dir),
            ref_file=ref_file,
            duration_fs=5,
            seed=seed,
            workers=workers,
        )

    with pytest.raises(FileNotFoundError, match="No emt MD metric CSVs"):
        rescore()
    for systems in ([TEST_SYSTEMS[0]], [TEST_SYSTEMS[1]], None):
        df_md = _run_tiny_benchmark(ref_file, out_dir, systems=systems)
    assert list(df_md.index) == sorted(TEST_SYSTEMS)
    assert set(df_md["scoring_protocol"]) == {md_metrics.MD_SCORING_PROTOCOL}
    # 25% of the 5 fs rollout
    assert set(df_md["equilibration_fs"]) == {1.25}
    assert set(df_md["scored_span_fs"]) == {3.75}
    assert set(df_md["rollout_duration_fs"]) == {5}
    csv_paths = sorted(
        str(out_dir / f"{today}-emt-md-metrics{suffix}.csv.gz")
        for suffix in ("", *(f"-{name}" for name in TEST_SYSTEMS))
    )
    fresh = {path: pd.read_csv(path, index_col="system") for path in csv_paths}
    assert [len(df_fresh) for df_fresh in fresh.values()] == [1, 1, 2]  # full run last
    assert fresh[csv_paths[-1]]["rdf_error"].nunique() == 2  # distinguishable rows
    private = {"energy_rmse": 0.012, "force_rmse": 0.34}

    def make_stale() -> dict[str, pd.DataFrame]:
        """Overwrite every CSV as older scoring code wrote it: other scores and
        cost, other column order, no protocol or window columns, plus private-label
        RMSEs that only a calculator could recompute.
        """
        stale_frames = {}
        for path, df_fresh in fresh.items():
            stale = df_fresh.drop(columns=["scoring_protocol", "equilibration_fs"])
            stale[["rdf_error", "vdos_error", "scored_span_fs", "run_time_sec"]] += 1.0
            stale = stale[stale.columns[::-1]].assign(**private)
            stale.to_csv(path)
            os.chmod(path, 0o640)
            stale_frames[path] = stale
        return stale_frames

    stale_frames = make_stale()
    # a run started before the short references were dropped (by code predating
    # scoring_protocol): the full run's rows for them are carried over verbatim and
    # unscored, a shard of only such rows (no rollout here) is left as is
    dropped_rows = pd.concat(
        [stale_frames[csv_paths[-1]].iloc[:1]] * len(DROPPED_SHORT_MD_SYSTEMS)
    ).set_axis(pd.Index(DROPPED_SHORT_MD_SYSTEMS, name="system"))
    pd.concat([stale_frames[csv_paths[-1]], dropped_rows]).to_csv(csv_paths[-1])
    dropped_shard = (
        out_dir / f"{today}-emt-md-metrics-{DROPPED_SHORT_MD_SYSTEMS[0]}.csv.gz"
    )
    dropped_rows.iloc[:1].to_csv(dropped_shard)
    dropped_shard_bytes = dropped_shard.read_bytes()
    stale_bytes = {path: Path(path).read_bytes() for path in csv_paths}
    rollouts = sorted(out_dir.glob("*.extxyz"))
    rollout_mtimes = [rollout.stat().st_mtime for rollout in rollouts]
    swapped_in: list[str] = []
    scored_systems: list[str] = []
    rescore_system = md_mod._rescore_system  # noqa: SLF001
    with monkeypatch.context() as patch:
        # atomic: every CSV is replaced via a temp sibling, never written in place
        patch.setattr(
            md_mod,
            "atomic_output_path",
            lambda path: swapped_in.append(path) or atomic_output_path(path),
        )
        patch.setattr(
            md_mod,
            "_rescore_system",
            lambda csv_path, name, **kw: (
                scored_systems.append(name) or rescore_system(csv_path, name, **kw)
            ),
        )
        assert rescore() == csv_paths
    assert swapped_in == csv_paths
    # each system once, though both shards and the full run list it
    assert sorted(scored_systems) == sorted(TEST_SYSTEMS)
    assert sorted(out_dir.glob("*.csv.gz*")) == sorted(
        [dropped_shard, *map(Path, csv_paths)]
    )
    assert dropped_shard.read_bytes() == dropped_shard_bytes
    for path, df_fresh in fresh.items():
        # same rollout, sidecar, reference and code path as the run itself: the
        # fresh run's columns in its order with bit-identical values, then the
        # carried-over private RMSEs, then the carried dropped rows
        rescored = pd.read_csv(path, index_col="system")
        expected = df_fresh.assign(**private)
        carried = [dropped_rows] if path == csv_paths[-1] else []
        expected_csv = pd.concat([expected, *carried])
        assert list(rescored.columns) == list(expected_csv.columns)
        pd.testing.assert_frame_equal(rescored, expected_csv, check_exact=True)
        # scored rows read back with their integer dtypes despite the carried gaps
        scored = md_metrics.read_md_metric_csv(path)
        pd.testing.assert_frame_equal(scored, expected, check_exact=True)
        if sys.platform != "win32":
            assert os.stat(path).st_mode & 0o777 == 0o640
    assert [rollout.stat().st_mtime for rollout in rollouts] == rollout_mtimes

    # worker processes write the same CSVs as the serial rescore
    serial = {path: pd.read_csv(path, index_col="system") for path in csv_paths}
    for path, stale_csv in stale_bytes.items():
        Path(path).write_bytes(stale_csv)
    spawn_pool = functools.partial(
        md_mod.ProcessPoolExecutor,
        mp_context=mp.get_context("spawn"),
        initializer=set_reference_thermostats,
        initargs=(md_mod.REFERENCE_THERMOSTATS,),
    )
    with monkeypatch.context() as patch:
        patch.setattr(md_mod, "ProcessPoolExecutor", spawn_pool)
        assert rescore(workers=3) == csv_paths
    for path, df_serial in serial.items():
        df_parallel = pd.read_csv(path, index_col="system")
        pd.testing.assert_frame_equal(df_parallel, df_serial, check_exact=True)
    with pytest.raises(ValueError, match="workers=0 must be >= 1"):
        rescore(workers=0)

    def assert_rescore_raises(
        match: str, error: type[Exception] = ValueError, workers: int = 1
    ) -> None:
        """A failed rescore leaves every CSV as it was."""
        with pytest.raises(error, match=match):
            rescore(workers=workers)
        for path, stale in stale_frames.items():
            unchanged = pd.read_csv(path, index_col="system")
            pd.testing.assert_frame_equal(unchanged, stale, check_exact=True)

    # never re-simulates or scores a rollout the runner would not reuse: another
    # seed, a missing thermostat entry, a truncated file, a row without reference
    stale_frames = make_stale()
    with pytest.raises(ValueError, match=r"Cannot rescore .* seed=1"):
        rescore(seed=1)
    with monkeypatch.context() as patch:
        patch.delitem(md_mod.REFERENCE_THERMOSTATS, TEST_SYSTEMS[1])
        assert_rescore_raises(f"No reference thermostat for '{TEST_SYSTEMS[1]}'")
    with monkeypatch.context() as patch:
        patch.setattr(md_metrics, "SPLICE_STEP_RATIO", 0.0)
        assert_rescore_raises("joins independent runs")
    # the last CSV (the full run) fails: no earlier CSV is rewritten either
    stale = stale_frames[csv_paths[-1]].rename(
        index={TEST_SYSTEMS[1]: "unknown_system"}
    )
    stale.to_csv(csv_paths[-1])
    stale_frames[csv_paths[-1]] = stale
    assert_rescore_raises(r"rows \['unknown_system'\] not in reference")
    stale_frames = make_stale()
    bulk_cu_rollout = str(out_dir / f"{TEST_SYSTEMS[0]}-nvt-emt.extxyz")
    ase.io.write(bulk_cu_rollout, read_trajectory(bulk_cu_rollout)[:-1])
    assert_rescore_raises(f"Cannot rescore {TEST_SYSTEMS[0]}")
    # a worker process's error reaches the parent before any CSV is rewritten
    with monkeypatch.context() as patch:
        patch.setattr(md_mod, "ProcessPoolExecutor", spawn_pool)
        assert_rescore_raises(f"Cannot rescore {TEST_SYSTEMS[0]}", workers=2)


@pytest.mark.parametrize(
    ("private_system", "private_atoms", "error_class", "match"),
    [
        ("bulkCu_300K_test", None, None, None),
        # stale file: right group name but different (4 vs 32 atom) structure
        ("bulkCu_300K_test", bulk("Cu", cubic=True), ValueError, "different atoms"),
        # incomplete file: system missing entirely
        ("other_system", None, KeyError, "bulkCu_300K_test"),
    ],
    ids=["matching", "stale", "incomplete"],
)
def test_run_md_benchmark_private_ref(
    tmp_path: Path,
    cu_emt_frames: list[Atoms],
    private_system: str,
    private_atoms: Atoms | None,
    error_class: type[Exception] | None,
    match: str | None,
) -> None:
    """Matching private labels add energy/force RMSEs; stale or incomplete fail."""
    ref_file = _make_reference_h5(tmp_path, cu_emt_frames)
    private_frames = (
        cu_emt_frames
        if private_atoms is None
        else _run_cu_reference_rollout(private_atoms)
    )
    private_ref_file = _make_reference_h5(
        tmp_path, private_frames, system=private_system, labeled=True
    )
    run = functools.partial(
        _run_tiny_benchmark,
        ref_file,
        tmp_path / "out",
        private_ref_file=private_ref_file,
        dry_run=True,
    )
    if error_class is not None:
        with pytest.raises(error_class, match=match):
            run()
        return

    df_private_md = run()
    # EMT scored against its own EMT labels: identical single points -> zero RMSE
    for col in ("energy_rmse", "force_rmse"):
        assert df_private_md.loc["bulkCu_300K_test", col] == pytest.approx(0, abs=1e-9)


def test_run_md_benchmark_all_systems_by_name(
    tmp_path: Path, cu_emt_frames: list[Atoms]
) -> None:
    """Naming all scored systems keeps the CSV's file name within 255 bytes, and only
    a process's first rollout carries its model load.
    """
    names = sorted(REFERENCE_THERMOSTATS)
    ref_file = str(tmp_path / "ref.h5")
    reference = Trajectory.from_ase(cu_emt_frames)
    write_reference_h5(ref_file, [(name, reference, 0.25, 300) for name in names])
    df_md = _run_tiny_benchmark(ref_file, tmp_path / "out", systems=names)
    assert df_md["load_time_sec"].tolist() == [1.5] + [0] * (len(names) - 1)
    assert df_md["n_processes"].tolist() == [1] + [0] * (len(names) - 1)
    (csv_path,) = find_md_metric_csvs(str(tmp_path / "out"), "emt")
    assert f"-md-metrics-{len(names)}-systems-" in csv_path


def test_run_md_benchmark_resume_matches_single_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, cu_emt_frames: list[Atoms]
) -> None:
    """Repeated benchmark resume matches one uninterrupted benchmark run."""
    import matbench_discovery.md as md_mod

    ref_file = _make_reference_h5(tmp_path, cu_emt_frames)

    def run(out_dir: Path) -> pd.DataFrame:
        """Run the tiny benchmark with explicit args to keep ty types narrow."""
        return _run_tiny_benchmark(ref_file, out_dir)

    single = run(tmp_path / "single")

    # checkpoint every 2 frames so the short run actually checkpoints, and raise after
    # the first 3 checkpoint writes to mimic repeated job timeouts
    real_resumable = md_mod.run_nvt_md_resumable
    monkeypatch.setattr(
        md_mod,
        "run_nvt_md_resumable",
        functools.partial(real_resumable, checkpoint_every_n_frames=2),
    )
    save_count = _fail_save_checkpoint_after(monkeypatch)

    out_dir = tmp_path / "resumed"
    resumed = _resume_until_complete(lambda: run(out_dir))
    assert save_count["count"] >= 3, "test did not exercise interruptions"

    # wall time and memory high-water marks are process state, not trajectory
    # observables - deterministic reproduction doesn't apply to them
    process_cost_cols = ["run_time_sec", "load_time_sec", "n_processes"]
    numeric_columns = single.select_dtypes("number").columns.drop(
        [*process_cost_cols, "max_rss_gb", "max_gpu_mem_gb"], errors="ignore"
    )
    for column in numeric_columns:
        np.testing.assert_allclose(
            resumed[column].to_numpy(),
            single[column].to_numpy(),
            rtol=0,
            atol=1e-9,
            equal_nan=True,
            err_msg=f"metric {column} differs after resume",
        )
    # completed rollout promoted
    rollout = out_dir / "bulkCu_300K_test-nvt-emt.extxyz"
    assert len(read_trajectory(str(rollout))) == 21


@pytest.mark.parametrize(
    ("systems", "dt_factor", "match"),
    [
        ([], 1, "No systems found"),
        (["does_not_exist"], 1, r"Unknown systems \['does_not_exist'\]"),
        (DROPPED_SHORT_MD_SYSTEMS[:1], 1, "in metrics.md.DROPPED_REFERENCE_SYSTEMS"),
        # a partly matching selection must not silently drop the unknown name
        (
            ["bulkCu_300K_test", "typo_system"],
            1,
            r"Unknown systems \['typo_system'\].*available: \['bulkCu_300K_test'\]",
        ),
        (None, 5.0, "mislabeled or stale"),
        (None, 0.2, "mislabeled or stale"),
    ],
)
def test_run_md_benchmark_rejects_bad_systems_or_reference_dt(
    tmp_path: Path,
    cu_emt_frames: list[Atoms],
    systems: list[str] | None,
    dt_factor: float,
    match: str,
) -> None:
    """Empty, unknown or dropped system selections and mislabeled reference dt_fs
    fail early.
    """
    ref_file = _make_reference_h5(tmp_path, cu_emt_frames)
    with h5py.File(ref_file, "r+") as file:
        file["bulkCu_300K_test"].attrs["dt_fs"] *= dt_factor

    with pytest.raises(ValueError, match=match):
        _run_tiny_benchmark(ref_file, tmp_path / "out", systems=systems, dry_run=True)


def test_run_md_benchmark_rejects_system_without_thermostat(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, cu_emt_frames: list[Atoms]
) -> None:
    """A system missing from REFERENCE_THERMOSTATS fails before any rollout."""
    import matbench_discovery.md as md_mod

    monkeypatch.setattr(md_mod, "REFERENCE_THERMOSTATS", {})
    ref_file = _make_reference_h5(tmp_path, cu_emt_frames)
    out_dir = tmp_path / "out"
    with pytest.raises(ValueError, match=r"No reference thermostat for \['bulkCu_300K"):
        _run_tiny_benchmark(ref_file, out_dir)
    assert not out_dir.exists()


def test_run_md_benchmark_rejects_splice(
    tmp_path: Path, cu_emt_frames: list[Atoms]
) -> None:
    """A full run fails before any rollout on a reference that joins two runs."""
    ref_file = _make_reference_h5(tmp_path, cu_emt_frames)
    steps = md_metrics.mic_steps(cu_emt_frames)
    median_step = np.median(np.sqrt((steps**2).sum(axis=-1).mean(axis=-1)))
    # every frame from 40 on jumps by 8x the median step: a splice the dt
    # (equipartition) check misses, since the velocity spike spans just 2 frames
    with h5py.File(ref_file, "r+") as file:
        file["bulkCu_300K_test/positions"][40:] += 8 * median_step / np.sqrt(3)
    out_dir = tmp_path / "out"
    with pytest.raises(ValueError, match=r"joins independent runs at frames \(40,\)"):
        _run_tiny_benchmark(ref_file, out_dir)
    assert not list(out_dir.glob("*.extxyz"))
