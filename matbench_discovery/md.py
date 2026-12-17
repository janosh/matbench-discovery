"""Molecular dynamics rollout helpers for the MD benchmark task.

Runs 20 ps NVT simulations with MLIP calculators, each integrated with its DynaMat
v1.0 reference's own settings: the reference's time step, thermostat and thermostat
time constant (REFERENCE_THERMOSTATS), with every step recorded.
"""

import contextlib
import dataclasses
import functools
import glob
import hashlib
import json
import os
import time
import zipfile
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import UTC, datetime
from typing import Any, Final, Literal, cast

import ase
import ase.io
import h5py
import numpy as np
import pandas as pd
from ase import Atoms, units
from ase.calculators.calculator import (
    Calculator,
    PropertyNotImplementedError,
    all_changes,
)
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import FixCom
from ase.md.md import MolecularDynamics
from ase.md.nose_hoover_chain import NoseHooverChainNVT
from ase.md.nvtberendsen import NVTBerendsen
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from packaging.version import Version
from tqdm import tqdm

from matbench_discovery import atomic_output_path, atomic_write_json, today
from matbench_discovery.calculators import CalcModel, model_key_of
from matbench_discovery.cost import LOAD_ALREADY_CHARGED, merge_audit_metadata
from matbench_discovery.metrics import md as md_metrics
from matbench_discovery.runs import (
    check_resume_labels,
    memory_peaks,
    model_supports_elements,
    reset_gpu_peak_memory,
)
from matbench_discovery.trajectory import RAW_TRAJECTORY_SCHEMA, Trajectory

# === rollout protocol: each system's reference settings ===
# A rollout integrates at its reference's time step (the HDF5 dt_fs attr: DynaMat saved
# every AIMD step) with the reference's thermostat and time constant tau from DynaMat's
# md_metadata.json. "nose_hoover" is a single Nose-Hoover thermostat (ASE NHC with
# tchain=1) whose tau is the kinetic-temperature oscillation period, VASP's SMASS=0
# default of 40 time steps: the 1 fs references oscillate at 37-41 fs.
# "velocity_rescaling" is isokinetic rescaling every step (Berendsen with taut = 1 fs =
# dt): the MoS2 reference's kinetic temperature fluctuates 1.2 K vs 25 K for a
# canonical ensemble.
Thermostat = Literal["nose_hoover", "velocity_rescaling"]
REFERENCE_THERMOSTATS: Final[dict[str, tuple[Thermostat, float]]] = {
    name: ("velocity_rescaling", 1.0)
    if name == "bulkMoS2_300K_NO-VdW_J.Kioseoglou_VASP"
    else ("nose_hoover", 40.0)
    for name in md_metrics.REFERENCE_FRAMES
}
# ASE 3.29's NoseHooverChainNVT ignores FixCom: it thermostats 3N instead of 3N - 3
# degrees of freedom, so a 108-atom cell runs 0.9% hot, and lets the COM drift. Checked
# at run time since a model's own ASE pin (uv run --with) overrides pyproject's floor
MIN_ASE_VERSION: Final = "3.30"
# every step, like the references: frames pair 1:1 with the reference's, and the vDOS
# finite difference keeps 97% of a 92 THz C-H stretch's power at 0.5 fs (47% at 2.5 fs)
RECORD_INTERVAL: Final = 1

# === single-file multi-system reference dataset ===
# DynaMat v1.0 references ship as one HDF5 with a group per system, each carrying the
# trajectory arrays (guarded by per-group TRAJECTORY_SCHEMA_VERSION) plus its
# saved-frame interval (dt_fs) and target temperature as group attrs. Self-describing
# -> no separate settings CSV or system-name matching.


def default_md_reference_path() -> str:
    """Path to the auto-downloaded DynaMat v1.0 reference HDF5."""
    from matbench_discovery.enums import DataFiles

    return DataFiles.dynamat_v1_0_md_trajectories.path


def _reference_signatures(
    trajectory: Trajectory, dt_fs: float, temperature_kelvin: float
) -> dict[str, tuple[str, tuple[int, ...], bytes]]:
    """Fingerprint every public array and setting without retaining all systems."""
    arrays = {
        field.name: array
        for field in dataclasses.fields(trajectory)
        if (array := getattr(trajectory, field.name)) is not None
    }
    arrays["dt_fs"] = np.asarray(dt_fs, dtype=np.float64)
    arrays["temperature_kelvin"] = np.asarray(temperature_kelvin, dtype=np.float64)
    return {
        name: (
            array.dtype.str,
            array.shape,
            hashlib.sha256(np.ascontiguousarray(array)).digest(),
        )
        for name, array in arrays.items()
    }


def write_reference_h5(
    path: str,
    entries: Iterable[tuple[str, Trajectory, float, float]],
    *,
    overwrite: bool = True,
) -> None:
    """Atomically write a multi-system reference HDF5: one group per system holding the
    label-free trajectory arrays plus ``dt_fs`` (saved-frame interval) and
    ``temperature_kelvin`` attrs. ``entries`` yields (system_name, trajectory, dt_fs,
    temperature_kelvin); it may be a lazy generator so the converter parses one
    trajectory at a time. Verify every decoded field after reopening the file before
    publishing it locally.
    """
    expected = {}
    with atomic_output_path(path, overwrite=overwrite) as tmp_path:
        with h5py.File(tmp_path, "w") as file:
            for name, trajectory, dt_fs, temperature in entries:
                # Withhold supervised labels from the public benchmark.
                public = dataclasses.replace(trajectory, energy=None, forces=None)
                expected[name] = _reference_signatures(public, dt_fs, temperature)
                group = file.create_group(name)
                public.to_h5_group(group, pack_positions=True)
                group.attrs["dt_fs"] = float(dt_fs)
                group.attrs["temperature_kelvin"] = float(temperature)
        if not expected:
            raise ValueError("Cannot write a reference file with no systems")
        with h5py.File(tmp_path, "r") as file:
            if set(file) != set(expected):
                raise ValueError("Reference system names changed on disk")
            for name, group in file.items():
                actual = _reference_signatures(
                    Trajectory.from_h5_group(group),
                    group.attrs["dt_fs"],
                    group.attrs["temperature_kelvin"],
                )
                if actual != expected[name]:
                    raise ValueError(f"{name}: reference failed lossless round trip")


def repack_reference_h5(source: str, dest: str) -> None:
    """Convert every public schema 1 system, including those omitted from scoring.

    Refuse unrecognized data or labels instead of silently discarding them. Require
    a new output path so a migration cannot replace its own input.
    """
    allowed = {"atomic_numbers", "positions", "cell", "pbc", "stress", "md_step"}

    def entries() -> Iterable[tuple[str, Trajectory, float, float]]:
        with h5py.File(source, "r") as file:
            if file.attrs:
                raise ValueError("Unexpected root attributes in public reference")
            for name, group in file.items():
                if (
                    not isinstance(group, h5py.Group)
                    or set(group.attrs) != {"schema", "dt_fs", "temperature_kelvin"}
                    or group.attrs["schema"] != RAW_TRAJECTORY_SCHEMA
                    or set(group) - allowed
                    or any(
                        not isinstance(dataset, h5py.Dataset)
                        or dataset.attrs
                        or dataset.scaleoffset is not None
                        for dataset in group.values()
                    )
                    or any(
                        not isinstance(group.attrs[key], np.float64)
                        for key in ("dt_fs", "temperature_kelvin")
                    )
                ):
                    raise ValueError(f"{name}: unexpected public reference data")
                yield (
                    name,
                    Trajectory.from_h5_group(group),
                    group.attrs["dt_fs"],
                    group.attrs["temperature_kelvin"],
                )

    write_reference_h5(dest, entries(), overwrite=False)


def list_reference_systems(path: str) -> list[str]:
    """Sorted system names (group keys) in a reference HDF5 file, minus
    metrics.md.DROPPED_REFERENCE_SYSTEMS.
    """
    with h5py.File(path, "r") as file:
        return sorted(
            name
            for name in file
            if isinstance(file[name], h5py.Group)
            and name not in md_metrics.DROPPED_REFERENCE_SYSTEMS
        )


def read_reference_trajectory(
    path: str, system_name: str, *, max_frames: int | None = None
) -> tuple[Trajectory, float, float]:
    """Read one system from a reference HDF5, returning (trajectory, dt_fs,
    temperature_kelvin). Only the requested frames are read/decompressed, so dry-run
    head reads (``max_frames``) of huge references stay fast.
    """
    frames = slice(0, max_frames)
    with h5py.File(path, "r") as file:
        if system_name not in file:
            raise KeyError(
                f"{system_name!r} not in reference {path!r}; e.g. {sorted(file)[:5]}"
            )
        group = file[system_name]
        trajectory = Trajectory.from_h5_group(group, frames=frames)
        dt_fs = float(group.attrs["dt_fs"])
        temperature_kelvin = float(group.attrs["temperature_kelvin"])
    return trajectory, dt_fs, temperature_kelvin


def read_trajectory(file_path: str, *, index: str = ":") -> list[Atoms]:
    """Frames of an ASE-readable (optionally compressed) trajectory file. ``index``
    is an ASE slice string, e.g. ':' for all frames or ':64' for the first 64.
    """
    frames = ase.io.read(file_path, index=index)
    return [frames] if isinstance(frames, Atoms) else list(frames)


@dataclass(frozen=True)
class NvtParams:
    """The rollout parameters a checkpoint must match to be safely resumable, i.e.
    those defining the deterministic trajectory and recording cadence. ``n_steps`` (run
    length) is deliberately excluded: a checkpoint at step N resumes for any target
    length >= N, so it's bound-checked rather than matched for equality.
    """

    temperature_kelvin: float
    time_step_fs: float
    thermostat: Thermostat
    # REFERENCE_THERMOSTATS tau: Nose-Hoover oscillation period or rescaling time
    thermostat_time_scale_fs: float
    record_interval: int = RECORD_INTERVAL
    seed: int = 0


def run_nvt_md(
    atoms: Atoms,
    calculator: Calculator,
    *,
    params: NvtParams,
    n_steps: int,
    progress_interval: int = 1_000,
    progress_label: str = "MD rollout",
) -> list[Atoms]:
    """Run one NVT MD simulation and return recorded frames.

    Velocities are initialized from a Maxwell-Boltzmann distribution. Each recorded
    frame carries energy, forces and (when the calculator supports it) stress via an
    attached SinglePointCalculator, plus velocities, so trajectories written to
    extxyz retain everything needed for RDF/vDOS/pressure evaluation.

    Args:
        atoms: Initial structure (not modified).
        calculator: ASE calculator providing energies, forces and ideally stress.
        params: Temperature, time step, thermostat, recording cadence and seed.
        n_steps: Number of MD steps.
        progress_interval: Update the progress bar every this many steps (useful for
            monitoring long rollouts in batch job logs). 0 disables the progress bar.
        progress_label: Description shown beside the progress bar.

    Returns:
        list[Atoms]: Recorded frames including the initial one, i.e.
            n_steps // params.record_interval + 1 frames.
    """
    atoms, dynamics = _thermalized_nvt_dynamics(atoms, calculator, params)

    frames: list[Atoms] = []
    # ASE calls observers at step 0 and every record_interval steps thereafter
    dynamics.attach(
        lambda: frames.append(_snapshot_frame(atoms, dynamics.nsteps)),
        interval=params.record_interval,
    )
    _run_dynamics_with_progress(
        dynamics,
        n_steps=n_steps,
        interval=progress_interval,
        label=progress_label,
    )

    return frames


class _StressWithForces(Calculator):
    """Evaluate energy, forces and stress together. Every step is recorded with its
    stress, so a calculator that computes stress only on request would otherwise run
    a second full evaluation per step: one for the integrator's forces, one for the
    recorded stress.
    """

    def __init__(self, calculator: Calculator) -> None:
        super().__init__()
        self.calculator = calculator
        self.implemented_properties = calculator.implemented_properties

    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: Sequence[str] = ("energy",),
        system_changes: Sequence[str] = all_changes,
    ) -> None:
        """One evaluation of the wrapped calculator for energy, forces and stress
        (dropped for good if it raises PropertyNotImplementedError).
        """
        super().calculate(atoms, properties, system_changes)
        inner, wanted = self.calculator, {*properties, "energy", "forces", "stress"}
        while True:
            inner.results = {}  # no result of an earlier structure survives
            try:
                inner.calculate(
                    self.atoms,
                    sorted(wanted & {*self.implemented_properties}),
                    system_changes,
                )
                break
            except PropertyNotImplementedError:
                if "stress" not in self.implemented_properties:
                    raise
                # declared stress it can't compute here: stop asking for it
                self.implemented_properties = [
                    prop for prop in self.implemented_properties if prop != "stress"
                ]
        self.results = dict(inner.results)


def _thermalized_nvt_dynamics(
    atoms: Atoms, calculator: Calculator, params: NvtParams
) -> tuple[Atoms, MolecularDynamics]:
    """Copy ``atoms``, attach the calculator, seed Maxwell-Boltzmann velocities and
    build the NVT integrator. Single deterministic setup shared by the in-memory and
    resumable rollouts so both thermalize identically for a given seed.

    The center of mass starts and stays at rest (Stationary + FixCom), as in the
    references, so both thermostats count the 3N - 3 degrees of freedom that carry
    kinetic energy: with ASE's default 3N a 32-atom cell runs 3% hot.
    """
    if Version(ase.__version__) < Version(MIN_ASE_VERSION):
        raise RuntimeError(
            f"MD needs ase>={MIN_ASE_VERSION}, got {ase.__version__}: its Nose-Hoover "
            "thermostat ignores the fixed center of mass; override the model's ase pin"
        )
    atoms = atoms.copy()
    records_stress = params.record_interval == 1 and atoms.pbc.all()
    if records_stress and "stress" in calculator.implemented_properties:
        calculator = _StressWithForces(calculator)
    atoms.calc = calculator
    MaxwellBoltzmannDistribution(
        atoms,
        temperature_K=params.temperature_kelvin,
        rng=np.random.default_rng(params.seed),
    )
    Stationary(atoms)
    atoms.set_constraint(FixCom())
    timestep = params.time_step_fs * units.fs
    time_scale = params.thermostat_time_scale_fs * units.fs
    if params.thermostat == "nose_hoover":
        dynamics: MolecularDynamics = NoseHooverChainNVT(
            atoms,
            timestep=timestep,
            temperature_K=params.temperature_kelvin,
            # ASE's thermostat mass Q = ndof kT tdamp^2 oscillates with period
            # pi sqrt(2) tdamp, the reference tau
            tdamp=time_scale / (np.pi * np.sqrt(2)),
            tchain=1,
        )
    elif params.thermostat == "velocity_rescaling":
        dynamics = NVTBerendsen(
            atoms, timestep, temperature_K=params.temperature_kelvin, taut=time_scale
        )
    else:
        raise ValueError(f"Unknown thermostat {params.thermostat!r}")
    return atoms, dynamics


def _snapshot_frame(atoms: Atoms, md_step: int) -> Atoms:
    """Copy of the current state with energy/forces/(stress) + velocities attached.
    Raises FloatingPointError once the rollout diverged: no later step can recover.
    """
    # FixCom projects forces by mass. Store the calculator's forces and keep
    # integration constraints off the snapshot so readers don't project them again.
    results = {
        "energy": atoms.get_potential_energy(),
        "forces": atoms.get_forces(apply_constraint=False),
    }
    state = (*results.values(), atoms.positions, atoms.get_momenta())
    if not all(np.isfinite(values).all() for values in state):
        raise FloatingPointError(
            "MD diverged: non-finite energy, forces, positions or momenta at "
            f"{md_step=}"
        )
    with contextlib.suppress(PropertyNotImplementedError):
        results["stress"] = atoms.get_stress(voigt=True)
    frame = atoms.copy()
    frame.set_constraint()
    frame.info["md_step"] = md_step
    frame.calc = SinglePointCalculator(frame, **results)
    return frame


def _run_dynamics_with_progress(
    dynamics: MolecularDynamics, *, n_steps: int, interval: int, label: str
) -> None:
    """Run remaining MD steps with a tqdm progress bar (0 interval disables it)."""
    remaining_steps = n_steps - dynamics.nsteps
    if interval <= 0:
        dynamics.run(remaining_steps)
        return

    with tqdm(
        total=n_steps,
        initial=dynamics.nsteps,
        desc=label,
        unit="step",
        mininterval=5,
        leave=True,
    ) as pbar:

        def update_progress() -> None:
            """Advance the progress bar to the dynamics' current step count."""
            if (step_delta := dynamics.nsteps - pbar.n) > 0:
                pbar.update(step_delta)

        dynamics.attach(update_progress, interval=interval)
        dynamics.run(remaining_steps)
        update_progress()


# === crash-safe checkpointing for resumable rollouts ===
# Both thermostats are deterministic after the seeded velocity init (no per-step RNG),
# so the full state is positions + momenta (+ Nose-Hoover's eta, p_eta) + step count;
# restoring it reproduces an uninterrupted run. Schema-tagged so a checkpoint of older
# code recomputes; one from other package versions (incl. ASE) raises like any other
# changed run label (check_resume_labels).
# Schema 3: the cost units of the sessions so far (runtime + steady-state run time +
# memory peaks), whose run labels a resume must match (never mixing GPUs).
# Schema 4: per-system reference thermostat (NvtParams.thermostat), fixed COM.
# Schema 5: part_bytes, the trajectory's size at the checkpoint.
# Schema 6: initial positions, so a changed reference invalidates a checkpoint.
CHECKPOINT_SCHEMA_VERSION = 6
NpzValue = np.ndarray | np.generic | str | int | float | bool


def run_info_path(traj_path: str) -> str:
    """Path of the JSON sidecar storing rollout cost and hardware provenance.

    Written next to the trajectory once a rollout completes so later jobs that reuse
    the cached rollout (e.g. metric recomputes) can still report its cost. Trajectory
    files carry no timestamps, so this data is unrecoverable once lost - hence a
    persistent sidecar rather than an in-memory return value.
    """
    return f"{traj_path.removesuffix('.extxyz')}-run-info.json"


def read_run_info(traj_path: str) -> dict[str, object]:
    """Load a rollout's run-info sidecar, or an empty dict when absent. A corrupt
    sidecar raises: silently dropping it would publish the rollout without its cost
    provenance or reuse it without a parameter check.
    """
    path = run_info_path(traj_path)
    if not os.path.isfile(path):
        return {}
    with open(path, encoding="utf-8") as file:
        try:
            run_info = json.load(file)
        except json.JSONDecodeError as exc:
            raise ValueError(f"Corrupt MD run-info sidecar {path}: {exc}") from exc
    if not isinstance(run_info, dict):
        raise TypeError(f"MD run-info sidecar {path} must hold a JSON object")
    return run_info


def run_info_row(run_info: Mapping[str, object]) -> dict[str, float | int | str]:
    """A run-info sidecar's cost fields as per-system CSV columns. ``acceleration``
    is ``+``-joined, ``none`` for [] (decoded by metrics.md.aggregate_md_cost).
    """
    row: dict[str, float | int | str] = {}
    for key in md_metrics.MD_COST_COLS:
        value = run_info.get(key)
        if key == "acceleration" and isinstance(value, list):
            row[key] = "+".join(map(str, value)) or "none"
        elif isinstance(value, str | int | float) and not isinstance(value, bool):
            row[key] = value
    return row


def _atomic_savez(path: str, **arrays: NpzValue) -> None:
    """Write an NPZ file through a temp path, then atomically promote it."""
    with atomic_output_path(path) as tmp_path, open(tmp_path, "wb") as file:
        np.savez(file, **cast("dict[str, Any]", arrays))


def _dynamics_state(dynamics: MolecularDynamics) -> dict[str, np.ndarray]:
    """The integrator's mutable state arrays: positions q and momenta p, plus the
    Nose-Hoover thermostat's eta and p_eta. Raises if ASE renamed the attributes.
    """
    if not isinstance(dynamics, NoseHooverChainNVT):  # Berendsen: atoms hold it all
        return {"q": dynamics.atoms.get_positions(), "p": dynamics.atoms.get_momenta()}
    try:
        thermostat = dynamics._thermostat  # noqa: SLF001
        state = {
            "q": dynamics._q,  # noqa: SLF001
            "p": dynamics._p,  # noqa: SLF001
            "eta": thermostat._eta,  # noqa: SLF001
            "p_eta": thermostat._p_eta,  # noqa: SLF001
        }
    except AttributeError as exc:
        raise RuntimeError(
            f"ASE {ase.__version__} NoseHooverChainNVT state attributes changed "
            f"({exc}); MD checkpoint/resume needs updating"
        ) from exc
    return state


def _load_checkpoint(
    ckpt_path: str, *, atoms: Atoms, params: NvtParams, n_steps: int
) -> tuple[dict[str, np.ndarray], list[dict[str, Any]]] | None:
    """Load a checkpoint with its sessions' cost units if present, uncorrupted and
    schema/parameter-matched; else None (so the caller recomputes from scratch rather
    than resuming a stale/foreign state). A read error (e.g. no permission) raises: it
    says nothing about the checkpoint, so it must not discard the rollout.
    """
    if not os.path.isfile(ckpt_path):
        return None
    try:
        with np.load(ckpt_path, allow_pickle=False) as data:
            ckpt = {key: data[key] for key in data.files}
    except (ValueError, EOFError, zipfile.BadZipFile) as exc:
        print(f"  ignoring corrupt checkpoint {ckpt_path}: {exc}")
        return None

    target_frames = n_steps // params.record_interval + 1
    try:
        schema = int(ckpt["schema"])
    except KeyError, TypeError, ValueError:
        print(f"  ignoring checkpoint {ckpt_path}: missing/corrupt schema metadata")
        return None
    if schema != CHECKPOINT_SCHEMA_VERSION:
        print(f"  ignoring checkpoint {ckpt_path}: schema mismatch")
        return None

    try:
        sessions = json.loads(str(ckpt["sessions"]))
        stored = NvtParams(
            **{
                field.name: ckpt[field.name].item()
                for field in dataclasses.fields(params)
            }
        )
        nsteps = int(ckpt["nsteps"])
        n_frames = int(ckpt["n_frames"])
        consistent = (
            stored == params
            and 0 <= nsteps <= n_steps
            and 1 <= n_frames <= target_frames
            and isinstance(sessions, list)
            and len(sessions) > 0
            and all(isinstance(session, dict) for session in sessions)
            and nsteps == (n_frames - 1) * params.record_interval
            and list(ckpt["symbols"]) == atoms.get_chemical_symbols()
            and np.array_equal(ckpt["initial_positions"], atoms.positions)
            and np.array_equal(ckpt["cell"], atoms.cell.array)
            and np.array_equal(ckpt["pbc"], atoms.pbc)
        )
    except KeyError, TypeError, ValueError:  # JSONDecodeError is a ValueError
        consistent = False
    if not consistent:
        print(f"  ignoring checkpoint {ckpt_path}: parameters mismatch")
        return None
    return ckpt, sessions


def _restore_dynamics_state(
    dynamics: MolecularDynamics, ckpt: dict[str, np.ndarray]
) -> None:
    """Restore integrator + thermostat + atoms state from a loaded checkpoint."""
    _dynamics_state(dynamics)  # validate the attributes exist before assigning
    if isinstance(dynamics, NoseHooverChainNVT):
        dynamics._q = ckpt["q"]  # noqa: SLF001
        dynamics._p = ckpt["p"]  # noqa: SLF001
        dynamics._thermostat._eta = ckpt["eta"]  # noqa: SLF001
        dynamics._thermostat._p_eta = ckpt["p_eta"]  # noqa: SLF001
    dynamics.nsteps = int(ckpt["nsteps"])
    # The checkpoint already satisfies FixCom. Projecting it again would shift
    # the restored positions to the center of mass of the initial structure.
    dynamics.atoms.set_positions(ckpt["q"], apply_constraint=False)
    dynamics.atoms.set_momenta(ckpt["p"], apply_constraint=False)


def run_nvt_md_resumable(
    atoms: Atoms,
    calculator: Calculator,
    *,
    out_path: str,
    params: NvtParams,
    n_steps: int,
    progress_interval: int = 1_000,
    progress_label: str = "MD rollout",
    checkpoint_every_n_frames: int = 20,
    runtime: Mapping[str, Any],
) -> list[Atoms]:
    """Run an NVT rollout that survives interruption (timeouts/preemption).

    Frames stream to ``{out_path}.part`` and the integrator state is checkpointed to
    ``{out_path}.ckpt.npz`` every ``checkpoint_every_n_frames`` frames. A rerun resumes
    from the last checkpoint (truncating any un-checkpointed tail), continuing the same
    deterministic trajectory. Only on completion is ``.part`` atomically promoted to
    ``out_path`` and the checkpoint removed. Returns the full trajectory.

    To move a running rollout to another machine, copy the checkpoint before ``.part``,
    so that ``.part`` holds at least the checkpointed frames.

    Each session's cost unit (``runtime`` from calculators.load_calculator,
    steady-state run time, memory peaks) persists in the checkpoint and, on
    completion, all are merged into a ``run_info_path(out_path)`` sidecar, so the
    rollout's cost survives later reuse.

    Raises:
        ValueError: If a checkpoint written under other run labels would be resumed, or
            its ``.part`` is missing or shorter than when it was written.
        RuntimeError: If another process writes to the same ``.part``, or the finished
            one doesn't hold every recorded step once.
        FloatingPointError: If the rollout diverges.
    """
    # .part.extxyz (not .part) so ASE infers the extxyz format on read/write/append
    part_path = f"{out_path.removesuffix('.extxyz')}.part.extxyz"
    ckpt_path = f"{out_path}.ckpt.npz"
    target_frames = n_steps // params.record_interval + 1
    if checkpoint_every_n_frames < 1:
        raise ValueError(
            f"{checkpoint_every_n_frames=} must be positive for MD checkpointing"
        )

    # attribute peak VRAM to this rollout even when one process runs several systems
    reset_gpu_peak_memory(runtime)
    # thermalized setup, the step-zero evaluation (incl. lazy compilation) and a
    # resume's checkpoint read are rollout cost: the model loader's timer has stopped
    session_start = time.perf_counter()
    initial_positions = atoms.get_positions()
    atoms, dynamics = _thermalized_nvt_dynamics(atoms, calculator, params)

    loaded = _load_checkpoint(ckpt_path, atoms=atoms, params=params, n_steps=n_steps)
    frames_written = part_bytes = 0
    sessions: list[dict[str, Any]] = []  # cost units of earlier (timed-out) sessions
    if loaded is not None:
        ckpt, sessions = loaded
        check_resume_labels(sessions[-1], runtime, ckpt_path)
        part_bytes = int(ckpt["part_bytes"])
        n_bytes = os.path.getsize(part_path) if os.path.isfile(part_path) else 0
        if n_bytes < part_bytes:
            raise ValueError(
                f"{part_path} has {n_bytes:,} bytes but its checkpoint needs "
                f"{part_bytes:,}: restore the file or delete {ckpt_path} to start over"
            )
        _restore_dynamics_state(dynamics, ckpt)
        os.truncate(part_path, part_bytes)  # drop frames after the checkpoint
        frames_written = int(ckpt["n_frames"])
        print(f"  resuming {out_path} from frame {frames_written}/{target_frames}")

    def session_unit() -> dict[str, Any]:
        """This session's cost unit so far (after MD steps ran)."""
        run_time_sec = time.perf_counter() - session_start
        return {**runtime, "run_time_sec": run_time_sec} | memory_peaks(
            runtime, calculator, succeeded=True
        )

    if frames_written == 0:  # fresh start: clear any stale partial files
        for stale in (part_path, ckpt_path):
            with contextlib.suppress(FileNotFoundError):
                os.remove(stale)

    def record_and_checkpoint() -> None:
        """Append the current frame and periodically checkpoint the NVT state."""
        nonlocal frames_written, part_bytes
        if dynamics.nsteps == 0 and frames_written:
            return  # ASE calls observers again when resuming at step zero
        frame = _snapshot_frame(atoms, dynamics.nsteps)
        n_bytes = os.path.getsize(part_path) if frames_written else 0
        if n_bytes != part_bytes:
            raise RuntimeError(
                f"{part_path} changed from {part_bytes:,} to {n_bytes:,} bytes between "
                "two frames: is another process running this rollout?"
            )
        ase.io.write(part_path, frame, append=True)
        frames_written += 1
        part_bytes = os.path.getsize(part_path)
        if frames_written % checkpoint_every_n_frames == 0:
            _atomic_savez(
                ckpt_path,
                schema=CHECKPOINT_SCHEMA_VERSION,
                nsteps=dynamics.nsteps,
                n_frames=frames_written,
                part_bytes=part_bytes,
                **_dynamics_state(dynamics),
                **dataclasses.asdict(params),
                initial_positions=initial_positions,
                symbols=np.array(dynamics.atoms.get_chemical_symbols()),
                cell=dynamics.atoms.cell.array,
                pbc=dynamics.atoms.pbc,
                # so a killed session's cost still counts after resume
                sessions=json.dumps([*sessions, session_unit()]),
            )

    dynamics.attach(record_and_checkpoint, interval=params.record_interval)
    _run_dynamics_with_progress(
        dynamics,
        n_steps=n_steps,
        interval=progress_interval,
        label=progress_label,
    )

    final_unit = session_unit()  # reading the trajectory back is no rollout cost

    frames = read_trajectory(part_path)
    md_steps = [frame.info["md_step"] for frame in frames]
    if md_steps != list(range(0, n_steps + 1, params.record_interval)):
        raise RuntimeError(
            f"{part_path} has {len(frames)} frames that aren't the {target_frames} "
            f"recorded steps in order; delete it and {ckpt_path} to start over"
        )
    # cost keys only from the merge, never one session's values; nvt_params make a
    # later run with other settings recompute (validate_pred_trajectory)
    cost_cols = md_metrics.MD_COST_COLS
    run_info = {key: val for key, val in runtime.items() if key not in cost_cols} | {
        **merge_audit_metadata([*sessions, final_unit], strict=True),
        "nvt_params": dataclasses.asdict(params),
        "completed_at": datetime.now(UTC).isoformat(),
    }
    # drop an older rollout of other params first: if killed before the promotion, it
    # must not pair with the new sidecar
    with contextlib.suppress(FileNotFoundError):
        os.remove(out_path)
    atomic_write_json(run_info_path(out_path), run_info, indent=2)
    os.replace(part_path, out_path)  # atomic promote only once complete
    with contextlib.suppress(FileNotFoundError):
        os.remove(ckpt_path)
    return frames


def validate_pred_trajectory(
    path: str,
    *,
    expected_frames: int,
    ref_atoms: Atoms,
    params: NvtParams,
    model: CalcModel,
    runtime: Mapping[str, Any] | None,
) -> list[Atoms] | None:
    """Read and validate a cached predicted rollout, returning its frames if sound or
    None (printing why) if it must not be scored: run_md_benchmark then recomputes
    it, rescore_md_run raises.

    A truncated or otherwise inconsistent rollout would silently evaluate as a shorter
    trajectory (evaluate_md_system time-matches to the shorter span), so reuse only
    when the file is complete and consistent: run with ``params`` and an ASE of at least
    MIN_ASE_VERSION as recorded in its run-info sidecar (a missing sidecar or one from
    an older protocol recomputes),
    readable, exactly ``expected_frames`` frames with a strict ``md_step`` sequence 0,
    record_interval, 2*record_interval, ...; matching atom count and chemical symbols,
    initial positions, cell and pbc of ``ref_atoms`` and finite positions and
    velocities.
    """
    run_info = cast("dict[str, Any]", read_run_info(path))
    recorded_params = run_info.get("nvt_params")
    if recorded_params != (expected_params := dataclasses.asdict(params)):
        print(f"  rejecting {path}: run with {recorded_params} != {expected_params}")
        return None
    # CPU-only rescoring has no calculator. A live run must also match the
    # original weights and environment, just like checkpoint resumption.
    if runtime is not None:
        check_resume_labels(run_info, runtime, path)
    elif "model_key" in run_info and run_info["model_key"] != model_key_of(model):
        raise ValueError(
            f"{path}: rollout belongs to {run_info['model_key']}, expected {model}"
        )
    if Version(ase_version := run_info["versions"]["ase"]) < Version(MIN_ASE_VERSION):
        print(f"  rejecting {path}: run with ase {ase_version} < {MIN_ASE_VERSION}")
        return None
    record_interval = params.record_interval
    try:
        frames = read_trajectory(path)
    except (OSError, ValueError, IndexError, StopIteration) as exc:
        print(f"  rejecting {path}: unreadable ({exc})")
        return None

    if (n_frames := len(frames)) != expected_frames:
        print(f"  rejecting {path}: {n_frames} frames != expected {expected_frames}")
        return None

    ref_symbols = ref_atoms.get_chemical_symbols()
    for idx, frame in enumerate(frames):
        velocities = frame.get_velocities()
        reason = None
        if frame.info.get("md_step") != idx * record_interval:
            reason = f"md_step {frame.info.get('md_step')} != {idx * record_interval}"
        elif frame.get_chemical_symbols() != ref_symbols:
            reason = "chemical symbols differ from reference"
        elif not np.array_equal(frame.cell.array, ref_atoms.cell.array) or np.any(
            frame.pbc != ref_atoms.pbc
        ):
            reason = "cell or pbc differ from reference"
        elif idx == 0 and not np.allclose(
            frame.positions, ref_atoms.positions, rtol=0, atol=1e-5
        ):  # 3x what scripts/md_pack_rollouts.py may round by
            reason = "initial positions differ from reference"
        elif not frame.has("momenta"):
            reason = "missing momenta"
        elif (
            not np.isfinite(frame.positions).all() or not np.isfinite(velocities).all()
        ):
            reason = "non-finite positions or velocities"
        if reason:
            print(f"  rejecting {path}: frame {idx} {reason}")
            return None

    return frames


def find_md_metric_csvs(run_dir: str, model: CalcModel) -> list[str]:
    """Sorted per-system metric CSVs run_md_benchmark wrote to ``run_dir`` for
    ``model``: its full-run ``<date>-<model>-md-metrics.csv.gz`` and the
    ``-md-metrics-<systems>.csv.gz`` shards of ``systems`` subset runs.
    """
    pattern = f"{glob.escape(run_dir)}/*-{model}-md-metrics*.csv.gz"
    if not (paths := sorted(glob.glob(pattern))):
        raise FileNotFoundError(f"No {model} MD metric CSVs match {pattern!r}")
    return paths


def _load_system_rollout(
    ref_file: str,
    system_name: str,
    *,
    model: CalcModel,
    out_dir: str,
    seed: int,
    duration_fs: float | None,
    runtime: Mapping[str, Any] | None,
) -> tuple[Trajectory, NvtParams, str, list[Atoms] | None]:
    """One system's reference trajectory, rollout protocol and rollout path, plus the
    frames of the rollout stored there if it is complete and ran with that protocol
    for ``duration_fs`` (validate_pred_trajectory), else None. ``duration_fs=None``
    is a dry run: a capped reference slice and no stored rollout.
    """
    # the HDF5 reader only decompresses the frames it returns
    ref_trajectory, ref_time_step_fs, temperature_kelvin = read_reference_trajectory(
        ref_file, system_name, max_frames=64 if duration_fs is None else None
    )
    if system_name not in REFERENCE_THERMOSTATS:
        raise ValueError(f"No reference thermostat for {system_name!r}")
    thermostat, time_scale_fs = REFERENCE_THERMOSTATS[system_name]
    md_metrics.check_reference_dt(
        ref_trajectory[:256],
        time_step_fs=ref_time_step_fs,
        temperature_kelvin=temperature_kelvin,
        label=f"reference {system_name!r} in {ref_file!r}",
    )
    if duration_fs is not None:  # splice detection needs the full trajectory
        md_metrics.check_reference_splices(ref_trajectory, system_name=system_name)
    params = NvtParams(
        temperature_kelvin=temperature_kelvin,
        time_step_fs=ref_time_step_fs,
        thermostat=thermostat,
        thermostat_time_scale_fs=time_scale_fs,
        seed=seed,
    )
    pred_traj_path = f"{out_dir}/{system_name}-nvt-{model}.extxyz"
    pred_frames = None
    # reuse only a complete, consistent rollout; a truncated file would otherwise
    # silently evaluate as a shorter trajectory
    if duration_fs is not None and os.path.isfile(pred_traj_path):
        pred_frames = validate_pred_trajectory(
            pred_traj_path,
            expected_frames=round(
                duration_fs / (params.time_step_fs * params.record_interval)
            )
            + 1,
            ref_atoms=ref_trajectory.frame_as_atoms(0),
            params=params,
            model=model,
            runtime=runtime,
        )
    return ref_trajectory, params, pred_traj_path, pred_frames


def _system_row(
    system_name: str,
    ref_trajectory: Trajectory,
    pred_frames: list[Atoms],
    params: NvtParams,
    *,
    pred_traj_path: str | None,
    progress_label: str,
) -> dict[str, float | int | str]:
    """One per-system CSV row: protocol columns, the run-info cost of the rollout at
    ``pred_traj_path`` (None for a dry run's in-memory one) and its scores.
    """
    row: dict[str, float | int | str] = {
        "system": system_name,
        "temperature_kelvin": params.temperature_kelvin,
        "n_atoms": ref_trajectory.n_atoms,
        "scoring_protocol": md_metrics.MD_SCORING_PROTOCOL,
        "rollout_duration_fs": (len(pred_frames) - 1)
        * params.time_step_fs
        * params.record_interval,
    }
    if pred_traj_path is not None:
        row |= run_info_row(read_run_info(pred_traj_path))
    return row | md_metrics.evaluate_md_system(
        ref_trajectory,
        pred_frames,  # evaluate_md_system coerces the Atoms list to a Trajectory
        ref_time_step_fs=params.time_step_fs,
        pred_time_step_fs=params.time_step_fs * params.record_interval,
        progress_label=progress_label,
    )


def run_md_benchmark(
    *,
    calculator: Calculator,
    model: CalcModel,
    out_dir: str,
    ref_file: str | None = None,
    private_ref_file: str | None = None,
    systems: list[str] | None = None,
    duration_fs: float = md_metrics.ROLLOUT_DURATION_FS,
    seed: int = 0,
    dry_run: bool = False,
    runtime: Mapping[str, Any],
) -> pd.DataFrame:
    """Run NVT rollouts and compute MD metrics for one model across reference systems.

    For each system in the reference HDF5, this rolls out an NVT trajectory from the
    reference initial structure with the reference's time step and thermostat
    (REFERENCE_THERMOSTATS), reusing an existing rollout if present, then compares
    it to the reference via RDF, ADF, vDOS and pressure observables. If a private
    labeled reference file is provided, diagnostic energy/force RMSEs are computed from
    that file's hidden labels. Writes one gzipped per-system metrics CSV and returns
    the per-system DataFrame. Each row also carries ``n_atoms``, the
    ``scoring_protocol`` version that scored it (metrics.md.MD_SCORING_PROTOCOL, which
    scripts/evals/md.py requires to be current) plus the rollout's cost
    provenance (metrics.md.MD_COST_COLS) read from the trajectory's run-info sidecar,
    which survives metric-recompute jobs that reuse cached rollouts.

    Args:
        calculator: ASE calculator for the model under test.
        model: Calculator model. Output filenames hold its enum name (which
            scripts/evals/md.py globs), so cached rollouts stay reusable.
        out_dir: Directory for rollout trajectories and the metrics CSV.
        ref_file: Reference HDF5 (one group per system, each carrying dt_fs and
            temperature_kelvin attrs). Defaults to the auto-downloaded DynaMat v1.0 set.
        private_ref_file: Optional private HDF5 with matching system groups and
            energy/force labels for maintainer-only diagnostic RMSEs.
        systems: Subset of system names to run. Defaults to all in ref_file.
        duration_fs: Simulated time per rollout (default 20 ps), rounded to whole
            recorded frames.
        seed: Maxwell-Boltzmann velocity seed.
        dry_run: Smoke test: one system, a handful of MD steps, and a capped reference
            slice, to verify the model + pipeline run error-free in seconds without
            writing outputs. Returned metrics are not meaningful.
        runtime: calculators.load_calculator(task="md") provenance, recorded in
            each new rollout's run info.

    Returns:
        pd.DataFrame: One row per system indexed by system name.
    """
    if runtime.get("model_key") != model_key_of(model):
        raise ValueError(f"Expected {model} runtime from load_calculator(task='md')")
    if ref_file is None:
        ref_file = default_md_reference_path()

    all_systems = list_reference_systems(ref_file)
    if dropped := sorted(set(systems or ()) & md_metrics.DROPPED_REFERENCE_SYSTEMS):
        raise ValueError(
            f"Systems {dropped} are in metrics.md.DROPPED_REFERENCE_SYSTEMS, so they "
            "are neither run nor scored"
        )
    if systems is not None and (unknown := sorted(set(systems) - set(all_systems))):
        raise ValueError(
            f"Unknown systems {unknown} not in reference {ref_file!r}, available: "
            f"{all_systems}"
        )
    system_names = (
        all_systems
        if systems is None
        else [name for name in all_systems if name in systems]
    )
    if not system_names:  # clearer than the downstream empty-DataFrame KeyError
        raise ValueError(f"No systems found in reference {ref_file!r} for {systems=}")
    # before any rollout, not mid-loop after earlier systems spent GPU hours
    if missing := [name for name in system_names if name not in REFERENCE_THERMOSTATS]:
        raise ValueError(
            f"No reference thermostat for {missing}; add each system's DynaMat "
            "thermostat type and time constant to md.REFERENCE_THERMOSTATS"
        )
    if dry_run:  # one system the model supports, a few steps, capped reference slice
        supported_names = (
            name
            for name in system_names
            if model_supports_elements(
                model,
                read_reference_trajectory(ref_file, name, max_frames=1)[0]
                .frame_as_atoms(0)
                .get_chemical_symbols(),
            )
        )
        if (dry_run_name := next(supported_names, None)) is None:
            raise ValueError(
                f"No system in {system_names} has elements {model} supports"
            )
        system_names = [dry_run_name]
    else:
        os.makedirs(out_dir, exist_ok=True)  # for rollout trajectories and metrics CSV

    rows: list[dict[str, float | int | str]] = []
    for system_name in tqdm(system_names, desc=f"MD systems ({model})"):
        progress_label = f"{model} {system_name}"
        ref_trajectory, params, pred_traj_path, pred_frames = _load_system_rollout(
            ref_file,
            system_name,
            model=model,
            out_dir=out_dir,
            seed=seed,
            duration_fs=None if dry_run else duration_fs,
            runtime=runtime,
        )
        initial_atoms = ref_trajectory.frame_as_atoms(0)
        # dry run: 20 frames, plenty for time-matching to the reference grid
        pred_time_step_fs = params.time_step_fs * params.record_interval
        n_frames = 20 if dry_run else round(duration_fs / pred_time_step_fs)
        n_steps = n_frames * params.record_interval
        if dry_run:  # in-memory run, no checkpoint/output files
            pred_frames = run_nvt_md(
                initial_atoms,
                calculator,
                params=params,
                n_steps=n_steps,
                progress_label=progress_label,
            )
        elif pred_frames is None:  # crash-safe resumable rollout to pred_traj_path
            pred_frames = run_nvt_md_resumable(
                initial_atoms,
                calculator,
                out_path=pred_traj_path,
                params=params,
                n_steps=n_steps,
                progress_label=progress_label,
                runtime=runtime,
            )
            # its first rollout carries the model load; copy, never mutate
            runtime = {**runtime, **LOAD_ALREADY_CHARGED}

        row = _system_row(
            system_name,
            ref_trajectory,
            pred_frames,
            params,
            pred_traj_path=None if dry_run else pred_traj_path,  # dry: no sidecar
            progress_label=progress_label,
        )
        if private_ref_file is not None:
            # only the labeled trajectory is needed here; the private file's dt_fs and
            # temperature are already validated on the public reference above
            private_ref_trajectory = read_reference_trajectory(
                private_ref_file, system_name, max_frames=64 if dry_run else None
            )[0]
            # guard against a stale/mismatched private file: matching group names
            # with different structures would yield plausible-but-wrong diagnostics
            if not np.array_equal(
                private_ref_trajectory.atomic_numbers, ref_trajectory.atomic_numbers
            ):
                raise ValueError(
                    f"private reference {system_name!r} has different atoms than the "
                    f"public reference ({private_ref_trajectory.n_atoms} vs "
                    f"{ref_trajectory.n_atoms}); stale {private_ref_file=}?"
                )
            row |= md_metrics.calc_energy_force_rmse(private_ref_trajectory, calculator)
        rows.append(row)

    df_md = pd.DataFrame(rows).set_index("system")
    if dry_run:
        print(f"Dry run OK for {model}: pipeline ran on {system_names}")
        return df_md

    # suffix avoids collisions when parallel single-system jobs share out_dir
    suffix = f"-{'-'.join(system_names)}" if systems is not None else ""
    if len(suffix) > 150:  # file names are limited to 255 bytes
        digest = hashlib.sha256(suffix.encode()).hexdigest()[:8]
        suffix = f"-{len(system_names)}-systems-{digest}"
    csv_path = f"{out_dir}/{today}-{model}-md-metrics{suffix}.csv.gz"
    df_md.to_csv(csv_path)
    print(f"Per-system MD metrics for {model} saved to {csv_path!r}")
    return df_md


def _rescore_system(
    csv_path: str,
    system_name: str,
    *,
    ref_file: str,
    model: CalcModel,
    out_dir: str,
    seed: int,
    duration_fs: float,
) -> dict[str, float | int | str]:
    """One rescore_md_run row of ``system_name`` from ``csv_path``, minus the
    carried-over private-label columns. Module-level so worker processes can run it.
    """
    ref_trajectory, params, pred_traj_path, pred_frames = _load_system_rollout(
        ref_file,
        system_name,
        model=model,
        out_dir=out_dir,
        seed=seed,
        duration_fs=duration_fs,
        runtime=None,
    )
    if pred_frames is None:
        raise ValueError(
            f"Cannot rescore {system_name} in {csv_path}: no complete rollout "
            f"with the current protocol and {seed=} at {pred_traj_path}; "
            "rerun scripts/run_md.py for it"
        )
    return _system_row(
        system_name,
        ref_trajectory,
        pred_frames,
        params,
        pred_traj_path=pred_traj_path,
        progress_label=f"{model} {system_name}",
    )


def rescore_md_run(
    *,
    model: CalcModel,
    out_dir: str,
    ref_file: str | None = None,
    duration_fs: float = md_metrics.ROLLOUT_DURATION_FS,
    seed: int = 0,
    workers: int = 1,
) -> list[str]:
    """Rescore a finished run directory on CPU, without a calculator: rebuild every
    row of the model's per-system CSVs in ``out_dir`` (find_md_metric_csvs) from its
    stored rollout, run-info sidecar and the reference with the current scoring code,
    as run_md_benchmark would write it, and replace each CSV in place (atomically,
    keeping its file mode). Returns the rewritten CSV paths. Rows of
    metrics.md.DROPPED_REFERENCE_SYSTEMS are carried over verbatim after the
    rescored ones, never rescored or deleted (scoring ignores them), and a CSV holding
    only such rows is left as is.

    For CSVs scored by an older metrics.md.MD_SCORING_PROTOCOL, which
    metrics.md.check_scoring_protocol rejects. Only the private-label energy/force
    RMSEs, which need the calculator and use no scoring window, are carried over
    from the old rows. Rollouts must pass the validate_pred_trajectory check
    run_md_benchmark reuses them under (``duration_fs`` and ``seed`` as in that
    run), else this raises instead of re-simulating. ``workers > 1`` scores that
    many systems at once in separate processes (identical rows: each system is
    scored independently), each holding one system's rollout and reference in memory.
    """
    if workers < 1:
        raise ValueError(f"{workers=} must be >= 1")
    if ref_file is None:
        ref_file = default_md_reference_path()
    ref_systems = set(list_reference_systems(ref_file))
    csv_frames: dict[str, pd.DataFrame] = {}
    for csv_path in find_md_metric_csvs(out_dir, model):
        df_csv = pd.read_csv(csv_path, index_col="system")
        is_dropped = df_csv.index.isin(list(md_metrics.DROPPED_REFERENCE_SYSTEMS))
        if (df_old := df_csv[~is_dropped]).empty:
            continue
        if not df_csv.index.is_unique:
            raise ValueError(f"{csv_path} has duplicate system rows")
        if unknown := sorted(set(df_old.index) - ref_systems):
            raise ValueError(f"{csv_path} rows {unknown} not in reference {ref_file!r}")
        csv_frames[csv_path] = df_csv

    # each system's first CSV: a system in several (a --systems shard and a full run
    # reusing its rollout) is scored once
    system_csvs: dict[str, str] = {}
    for csv_path, df_csv in csv_frames.items():
        for system_name in df_csv.index:
            if system_name not in md_metrics.DROPPED_REFERENCE_SYSTEMS:
                system_csvs.setdefault(system_name, csv_path)
    score = functools.partial(
        _rescore_system,
        ref_file=ref_file,
        model=model,
        out_dir=out_dir,
        seed=seed,
        duration_fs=duration_fs,
    )
    if (n_workers := min(workers, len(system_csvs))) <= 1:
        scored_rows = list(map(score, system_csvs.values(), system_csvs, strict=True))
    else:  # map cancels the pending systems once one raises
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            scored_rows = list(pool.map(score, system_csvs.values(), system_csvs))
    scored = dict(zip(system_csvs, scored_rows, strict=True))

    rescored: dict[str, pd.DataFrame] = {}  # all scored before any CSV is replaced
    for csv_path, df_csv in csv_frames.items():
        is_dropped = df_csv.index.isin(list(md_metrics.DROPPED_REFERENCE_SYSTEMS))
        private_cols = [col for col in ("energy_rmse", "force_rmse") if col in df_csv]
        rows = [
            scored[system_name] | df_csv.loc[system_name, private_cols].to_dict()
            for system_name in df_csv.index[~is_dropped]
        ]
        df_new = pd.DataFrame(rows).set_index("system")
        # nullable ints: carried rows missing an integer column must not make it float
        int_cols = dict.fromkeys(df_new.select_dtypes("integer").columns, "Int64")
        rescored[csv_path] = pd.concat([df_new, df_csv[is_dropped]]).astype(int_cols)
    for csv_path, df_md in rescored.items():
        with atomic_output_path(csv_path) as temporary_path:
            df_md.to_csv(temporary_path, compression="gzip")
        print(f"Rescored {csv_path!r} ({len(df_md)} rows)")
    return list(rescored)
