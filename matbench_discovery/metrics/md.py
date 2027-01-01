"""Metrics comparing MLIP molecular dynamics trajectories to ab-initio references.

Implements the finite-temperature observables proposed for the MD benchmark task
(https://github.com/janosh/matbench-discovery/pull/344): radial distribution
function (RDF) error, angular distribution function (ADF) error, pressure metrics
from the stress tensor trace, vibrational density of states (vDOS) error from the
velocity autocorrelation function, and private-label energy/force diagnostics.
The combined MD score (CMDS) is computed on the fly by the site from these
components (like CPS), never here or in model YAMLs.
"""

import gzip
import math
import time
from collections.abc import Mapping
from fractions import Fraction
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
from ase import units
from ase.data import atomic_masses, covalent_radii
from ase.geometry import find_mic, get_distances, minkowski_reduce
from ase.geometry.geometry import naive_find_mic
from scipy.stats import wasserstein_distance

from matbench_discovery import artifact_name, artifact_path, atomic_output_path
from matbench_discovery.cost import COST_KEYS, merge_audit_metadata, with_cost_block
from matbench_discovery.model_yaml import (
    commented_map_with_units,
    make_file_ref,
    update_yaml_file,
)
from matbench_discovery.trajectory import Trajectory

if TYPE_CHECKING:
    from ase.calculators.calculator import Calculator

    from matbench_discovery.enums import Model

# model-level units of the metric columns (no combined_score: CMDS is site-computed).
# Per-system CSV energy_rmse/force_rmse are in eV/atom and eV/Å; calc_md_metrics x1000
METRIC_UNITS = {
    "energy_rmse": "meV/atom",
    "force_rmse": "meV/Å",
    "rdf_error": "%",
    "adf_error": "%",
    "vdos_error": "%",
    "pressure_mae": "GPa",
    "pressure_wasserstein": "GPa",
    "pressure_error": "%",  # pressure-histogram overlap error (paper Eq. 9)
    "n_systems": "count",
}
# mean-aggregated per-system error columns
PER_SYSTEM_METRIC_COLS = tuple(key for key in METRIC_UNITS if key != "n_systems")
# W1 in GPa that earns a system half of its pressure score: the mean standard deviation
# of the pressure over the eight scored reference windows
PRESSURE_SCALE = 0.292112
# Unspliced references step at most 2.8x their median RMS frame-to-frame step (Pt3Co;
# the 2.1-2.2x steps in Ag, Au and Cu are single dropped frames, which bias vDOS by
# <1%); the splices below are 22-52x, so 5x separates them with margin on both sides.
SPLICE_STEP_RATIO = 5.0
# DynaMat v1.0 references neither run nor scored. naphthalene and pentacene
# concatenate independent runs (find_splices), and DynaMat itself removed them: a
# splice injects a velocity spike that dominates the vDOS. bulkCuAu (1.25 ps) and
# bulkCuZrAl (1.42 ps up to its splice at frame 1418) are too short to tell models
# apart: model median rdf_error (2.87, 2.47) is below the reference's own split-half
# noise floor (7.1, 3.6). The remaining molecular crystals (anthracene, picene,
# tetracene) left the DynaMat benchmark: their AIMD used other DFT settings than the
# inorganic references and is being redone with the shared VASP settings. MAPbBr3 and
# bulkPt3Co never reach equilibrium: MAPbBr3's kinetic energy does not equipartition
# (H at 390-425 K, Pb and Br at 100-170 K over all 30 ps) and Pt3Co's single Nose-Hoover
# thermostat swings 44-897 K (1st-99th percentile) for the whole run. Their scores show
# it: Pt3Co alone ranks models' pressure opposite to the other systems (Spearman -0.65
# vs the mean of the rest; others -0.29 to 0.44), and MAPbBr3 has the lowest vDOS rank
# agreement (0.09; others 0.29-0.80).
# md.list_reference_systems skips them all, and read_md_metric_csv drops their rows
# from runs that predate the drop.
DROPPED_REFERENCE_SYSTEMS = frozenset(
    {
        "anthracene_293K_Sharma_S",
        "bulkCuAu_500K-Artrith_VASP",
        "bulkCuZrAl_1500K_A.Wadowski-J.Schmidt_VASP",
        "bulkPt3Co_300K_J.Kioseoglou_VASP",
        "MAPbBr3_300K_Ivor_VASP",
        "naphthalene_295K_Sharma_S",
        "pentacene_295K_Sharma_S",
        "picene_295K_Sharma_S",
        "tetracene_295K_Sharma_S",
    }
)
# atoms closer than this times the sum of their covalent radii are bonded (calc_rdf_adf)
BOND_TOLERANCE = 1.25
# Equilibration crop: reference and rollout both start from the same, mostly
# ideal-lattice frame, so both carry a start-up transient that is not equilibrium
# sampling. Scoring drops the same leading interval from both: 1 ps, capped at a
# quarter of the matched span (scored_frame_windows) so the two references shorter
# than 4 ps (bulkLiMgAlZnSn, 2.18 and 3.01 ps) keep >= 75% of their frames.
EQUILIBRATION_FS = 1000
ROLLOUT_DURATION_FS = 20_000
# DynaMat v1.0, all at 1 fs. Validate submissions without fetching the HDF5.
REFERENCE_FRAMES = {
    "CsSnI3_500K_Ivor_VASP": 14_758,
    "TiSe2_400K_Ivor_VASP": 14_716,
    "bulkAg_600K_Kapil": 24_881,
    "bulkAu_1500K_Kapil": 20_162,
    "bulkCu_1000K_Kapil": 36_007,
    "bulkLiMgAlZnSn_600K_J_Schmidt_VASP": 3_015,
    "bulkLiMgAlZnSn_900K_J_Schmidt_VASP": 2_181,
    "bulkMoS2_300K_NO-VdW_J.Kioseoglou_VASP": 20_000,
}
# Version of the per-system scoring protocol, written to each per-system CSV row as
# scoring_protocol. Bump on any change that moves per-system scores, so
# check_scoring_protocol rejects CSVs scored by other code until they are rescored
# (md.rescore_md_run). 2: symmetric equilibration crop (rows without the column
# predate it).
MD_SCORING_PROTOCOL = 2
# per-system CSV cost columns: flat rollout run-info keys (md.run_info_row)
MD_COST_COLS = tuple(
    "cost_source" if key == "source" else key for key in COST_KEYS if key != "n_shards"
)


def min_image_radius(cells: np.ndarray, pbc: np.ndarray) -> float:
    """Largest radius at which minimum-image pair distances count each pair at most
    once = half the shortest lattice vector (Minkowski first successive minimum),
    minimized over frames.

    Minimum-image distances record only the nearest periodic image of each atom, so a
    histogram (RDF) is complete only while no two images of an atom lie within the
    cutoff sphere; two distinct images are at least one shortest lattice vector apart,
    giving the half-shortest-vector limit. For skewed or non-reduced cells a lattice-
    vector combination can be shorter than every basis vector, so half the shortest
    *basis* vector overestimates this and silently corrupts g(r) at large r.
    """

    def shortest_lattice_vector(cell: np.ndarray) -> float:
        """Shortest periodic lattice vector length of the Minkowski-reduced cell."""
        reduced, _ = minkowski_reduce(cell, pbc)
        lengths = np.linalg.norm(reduced, axis=1)
        periodic = lengths[pbc]  # only periodic directions are true lattice vectors
        return float(periodic.min() if periodic.size else lengths.min())

    # cells are usually constant (NVT) -> reduce once; else minimize over frames
    unique_cells = cells[:1] if np.all(cells == cells[0]) else cells
    return min(shortest_lattice_vector(cell) for cell in unique_cells) / 2


def calc_rdf_error(
    radii: np.ndarray, g_r_ref: np.ndarray, g_r_pred: np.ndarray
) -> float:
    """RDF error in percent (paper Eq. 3) between two g(r) on a shared radii grid.

        error = 100 * min(1, integral |g_ref - g_pred| dr / integral |g_ref - 1| dr)

    0 means perfect match, 100 means as different from the reference as an ideal
    gas (also returned if the reference itself is indistinguishable from an ideal
    gas, i.e. zero denominator).
    """
    denominator = np.trapezoid(np.abs(g_r_ref - 1), x=radii)
    if denominator == 0:
        return 100.0
    numerator = np.trapezoid(np.abs(g_r_ref - g_r_pred), x=radii)
    # np.minimum keeps NaN, which min(1, nan) would score as 100
    return float(np.minimum(1, numerator / denominator) * 100)


def calc_rdf_adf(
    traj: Trajectory, *, r_max: float | None = None
) -> tuple[tuple[np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]]:
    """Time-averaged radial distribution function (RDF) and bond-angle distribution
    function (ADF) of a trajectory, in one pass over the frames so both share each
    frame's minimum-image distance matrix, their dominant cost.

    The RDF is bin-center distances in Angstrom and the all-pair g(r) between 0 and
    r_max, which defaults to the minimum-image radius (half the shortest lattice vector,
    minimized over all frames, see min_image_radius) and must not exceed it.

    The ADF is bin-center angles in degrees and a unit-area angular density over 0-180
    degrees. For each frame and central atom, every unordered pair of *bonded* neighbors
    contributes one angle. A pair (i, j) counts as bonded when its minimum-image
    distance is within ``BOND_TOLERANCE * (r_cov[Z_i] + r_cov[Z_j])`` (ASE covalent
    radii). Species-aware cutoffs capture first-coordination-shell bonding angles
    (tetrahedral, octahedral, aromatic, ...) across mixed bond length scales (e.g. Pb-Br
    vs C-H in a hybrid perovskite). A single global cutoff instead lets the many
    long-range neighbor pairs dominate, collapsing every structure's ADF onto the
    universal sin(theta) background and washing out the bonding-angle signal.
    """
    if not (np.isfinite(traj.positions).all() and np.isfinite(traj.cell).all()):
        raise ValueError("Trajectory has non-finite positions or cell")
    n_atoms = traj.n_atoms
    mic_radius = min_image_radius(traj.cell, traj.pbc)
    if r_max is None:
        r_max = mic_radius
    if not 0 < r_max <= mic_radius + 1e-12:
        raise ValueError(
            f"{r_max=} must be positive and at most the minimum-image validity limit "
            f"{mic_radius:.6g} A of every trajectory frame"
        )
    rdf_edges = np.linspace(0, r_max, 501)
    rdf_counts = np.zeros(len(rdf_edges) - 1)
    upper_tri_idx = np.triu_indices(n_atoms, k=1)
    inv_volume_sum = 0.0  # per-frame densities make this exact for varying cells

    # Clamp only periodic systems to the minimum-image limit; isolated molecules
    # have no image ambiguity, so keep their full covalent-radius cutoff.
    r_cov = covalent_radii[traj.atomic_numbers]
    bond_cutoffs = BOND_TOLERANCE * (r_cov[:, None] + r_cov[None, :])
    if traj.pbc.any():
        np.minimum(bond_cutoffs, mic_radius, out=bond_cutoffs)
    adf_edges = np.linspace(0, 180, 181)
    adf_counts = np.zeros(len(adf_edges) - 1)

    for positions, cell in zip(traj.positions, traj.cell, strict=True):
        # the same kernel Atoms.get_all_distances(mic=True) uses
        mic_vectors, distances = get_distances(positions, cell=cell, pbc=traj.pbc)
        rdf_counts += np.histogram(distances[upper_tri_idx], bins=rdf_edges)[0]
        inv_volume_sum += 1 / abs(float(np.linalg.det(cell)))
        bond_angles = _bond_angles(mic_vectors, distances, bond_cutoffs)
        adf_counts += np.histogram(bond_angles, bins=adf_edges)[0]

    if not adf_counts.any():
        raise ValueError("Cannot compute ADF: no bonded neighbor angle pairs found")
    radii = (rdf_edges[:-1] + rdf_edges[1:]) / 2
    shell_volumes = 4 / 3 * np.pi * np.diff(rdf_edges**3)
    # Paper Eq. 4 normalization: rho*N shell volume. The upper-triangle histogram
    # counts unordered pairs, hence the /2 relative to Eq. 4's ordered i != j sum.
    ideal_counts = n_atoms**2 / 2 * inv_volume_sum * shell_volumes
    angles = (adf_edges[:-1] + adf_edges[1:]) / 2
    adf = adf_counts / np.sum(adf_counts * np.diff(adf_edges))
    return (radii, rdf_counts / ideal_counts), (angles, adf)


def _bond_angles(
    mic_vectors: np.ndarray, distances: np.ndarray, bond_cutoffs: np.ndarray
) -> np.ndarray:
    """Angles in degrees between every unordered pair of bonded neighbors of each
    atom in one frame, from its (n_atoms, n_atoms[, 3]) minimum-image pair vectors
    and distances and per-pair bond cutoffs (calc_rdf_adf).
    """
    bonded = (distances > 1e-12) & (distances <= bond_cutoffs)
    # directed bonds (center -> neighbor); np.nonzero is row-major so ``centers`` is
    # non-decreasing and each center's neighbors form one contiguous run
    centers, neighbors = np.nonzero(bonded)
    bond_unit_vecs = (
        mic_vectors[centers, neighbors] / distances[centers, neighbors][:, None]
    )
    # all unordered neighbor pairs per center, computed only over bonded pairs (so
    # this is O(n * coord^2), not the O(n^3) of a full all-triplet cosine tensor):
    # bond ``left`` pairs with each later bond ``right`` of its center's run
    # (the same pairs in the same order as per-center np.triu_indices(count, k=1))
    run_ends = np.cumsum(np.bincount(centers))[centers]
    n_later = run_ends - 1 - np.arange(len(centers))
    left = np.repeat(np.arange(len(centers)), n_later)
    # offsets 1, 2, ..., n_later[bond] within each bond's block of pairs
    block_starts = np.repeat(np.cumsum(n_later) - n_later, n_later)
    right = left + 1 + np.arange(len(left)) - block_starts
    cosines = np.einsum("pd,pd->p", bond_unit_vecs[left], bond_unit_vecs[right])
    return np.degrees(np.arccos(np.clip(cosines, -1, 1)))


def calc_adf_error(
    angles: np.ndarray, adf_ref: np.ndarray, adf_pred: np.ndarray
) -> float:
    """Bond-angle distribution error in percent, the ADF analog of the RDF metric. A
    Matbench addition (the paper's structural/dynamical observables are RDF, pressure
    and vDOS only).

        error = 100 * min(1, W1(adf_ref, adf_pred) / W1(adf_ref, sin-background))

    W1 is the Wasserstein-1 (earth-mover) distance in degrees between the two area-
    normalized angular densities. Normalizing by the reference's own distance to the
    structureless ``sin(theta)`` random-neighbor background (the angular 'ideal gas',
    the angular analog of g(r) = 1) makes this a fractional structural error:
    0 = perfect match, 100 = as different from the reference as a featureless
    distribution (also returned when the reference is itself indistinguishable from
    the background).

    Wasserstein distance, not the L1 overlap used for RDF/pressure, is deliberate: it
    grows with *how far* bonding-angle peaks are shifted (e.g. tetrahedral 109.5 deg ->
    square-planar 90 deg) instead of saturating once peaks stop overlapping. Its lack
    of a histogram-binning noise floor keeps resolving the small angular errors that
    separate otherwise-good MLIPs.
    """
    # sin(theta) random-neighbor background = the angular ideal gas.
    # wasserstein_distance normalizes weights, so unnormalized densities are fine.
    background = np.sin(np.radians(angles))
    w1_pred = wasserstein_distance(
        angles, angles, u_weights=adf_ref, v_weights=adf_pred
    )
    w1_background = wasserstein_distance(
        angles, angles, u_weights=adf_ref, v_weights=background
    )
    if w1_background <= 0:  # featureless reference -> structural error undefined
        return 100.0
    return float(min(1, w1_pred / w1_background) * 100)


def calc_velocities(traj: Trajectory, *, time_step_fs: float) -> np.ndarray:
    """Finite-difference velocities of shape (n_frames, n_atoms, 3) in Angstrom/fs.

    Positions are unwrapped via minimum-image displacements between consecutive
    frames before differentiating, so periodic boundary crossings don't produce
    velocity spikes. Using the same estimator for reference and MLIP trajectories
    keeps vDOS comparisons unbiased even when one stores explicit velocities.
    """
    if not 0 < time_step_fs < math.inf:
        raise ValueError(f"{time_step_fs=} must be positive and finite")

    unwrapped = np.concatenate((np.zeros_like(traj.positions[:1]), mic_steps(traj)))
    np.cumsum(unwrapped, axis=0, out=unwrapped)
    unwrapped += traj.positions[0]
    return np.gradient(unwrapped, time_step_fs, axis=0)


def mic_steps(traj: Trajectory) -> np.ndarray:
    """Minimum-image displacements between consecutive frames, shape
    (n_frames - 1, n_atoms, 3) in Angstrom.
    """
    if not (np.isfinite(traj.positions).all() and np.isfinite(traj.cell).all()):
        raise ValueError("Trajectory has non-finite positions or cell")
    # float64 like ASE: no integer overflow, no float32 safety limit
    steps = np.subtract(traj.positions[1:], traj.positions[:-1], dtype=float)
    if not steps.size or not traj.pbc.any():
        return steps
    cell = traj.cell[0].astype(float, copy=False)
    if not (traj.pbc & cell.any(axis=1)).all() or not np.all(traj.cell == cell):
        for idx, step in enumerate(steps):
            steps[idx] = find_mic(step, traj.cell[idx], traj.pbc)[0]
        return steps

    # Batch ASE's NVT fast path, keeping find_mic's per-frame safety test: one
    # large jump must not switch the whole batch to general_find_mic.
    limit = np.linalg.norm(cell, axis=1).min() / 2
    batch = max(1, 8192 // traj.n_atoms)  # frames per block, bounds peak memory
    for start in range(0, len(steps), batch):
        block = steps[start : start + batch]
        vectors, lengths = naive_find_mic(block.reshape(-1, 3), cell)
        vectors = vectors.reshape(block.shape)
        for idx in np.flatnonzero(~(lengths.reshape(block.shape[:2]) < limit).all(1)):
            vectors[idx] = find_mic(block[idx], cell, traj.pbc)[0]
        block[:] = vectors
    return steps


def find_splices(traj: Trajectory) -> tuple[int, ...]:
    """Frame indices that start a new segment of a spliced trajectory.

    A frame starts a new segment when the RMS minimum-image step reaching it exceeds
    SPLICE_STEP_RATIO times the trajectory's median RMS step, i.e. the saved frames
    jump to an unrelated configuration (independent runs or restarts concatenated
    into one file) instead of following continuous dynamics.
    """
    rms_steps = np.sqrt((mic_steps(traj) ** 2).sum(axis=-1).mean(axis=-1))
    median_step = float(np.median(rms_steps))
    if median_step <= 0:  # frozen trajectory: any motion at all would be a splice
        raise ValueError("median frame-to-frame step is zero, cannot detect splices")
    return tuple(
        int(idx) + 1
        for idx in np.flatnonzero(rms_steps > SPLICE_STEP_RATIO * median_step)
    )


def check_reference_splices(traj: Trajectory, *, system_name: str) -> None:
    """Raise if a reference joins independent runs (see find_splices), so a new or
    changed reference file fails before any GPU time is spent. Pass the full
    trajectory: the median step of a short head read is biased by cold-start frames
    (MAPbBr3 moves ~50x slower than its median in its first 30 frames).
    """
    if splices := find_splices(traj):
        raise ValueError(
            f"reference {system_name!r} joins independent runs at frames {splices}. "
            "Drop it (DROPPED_REFERENCE_SYSTEMS) only after inspecting the trajectory"
        )


def equipartition_temperature(traj: Trajectory, *, time_step_fs: float) -> float:
    """Mean kinetic temperature (K) implied by finite-difference velocities.

    From equipartition, the mean kinetic energy is ``(3/2) N k_B T``, so
    ``T = mean(sum_i m_i |v_i|^2) / (3 N k_B)``. This is a cheap physical
    sanity check on the saved-frame interval: velocities scale
    as 1/dt, so kinetic energy and hence T scale as 1/dt^2. A reference trajectory whose
    ``dt_fs`` is wrong by a factor f therefore reports a temperature off by f^2 from its
    thermostat target (e.g. dt 5x too large -> T 25x too low), which is how a mislabeled
    ``dt_fs`` silently corrupts the dt-dependent vDOS metric. Pure finite differencing
    slightly underestimates T for trajectories with modes near the Nyquist limit, so
    compare against the target with a generous tolerance, not for exact equality.
    """
    velocities = calc_velocities(traj, time_step_fs=time_step_fs)  # Angstrom/fs
    masses = atomic_masses[traj.atomic_numbers]  # amu
    # 1 amu * (Angstrom/fs)^2 in eV.
    amu_ang2_fs2_in_ev = 1e10 * units.J / units.kg
    kinetic_ev = 0.5 * amu_ang2_fs2_in_ev * np.einsum("a,tad->t", masses, velocities**2)
    return float((2 * kinetic_ev / (3 * traj.n_atoms * units.kB)).mean())


def check_reference_dt(
    traj: Trajectory,
    *,
    time_step_fs: float,
    temperature_kelvin: float,
    label: str,
) -> float:
    """Reject a reference whose saved-frame interval contradicts its temperature.

    Finite-difference kinetic temperature scales as 1/dt_fs**2, so a mislabeled or
    stale dt_fs puts the equipartition temperature far off the thermostat target and
    would silently corrupt vDOS and every time-matched metric.

    Args:
        traj: Reference frames to estimate the kinetic temperature from.
        time_step_fs: Claimed time between saved frames in fs.
        temperature_kelvin: Thermostat target temperature in K.
        label: Names the system (and dt_fs source) in the error message.

    Returns:
        float: Equipartition temperature in K.

    Raises:
        ValueError: If the equipartition temperature is >=3x off temperature_kelvin.
    """
    kinetic_temp = equipartition_temperature(traj, time_step_fs=time_step_fs)
    if not 0 < temperature_kelvin < math.inf or not 0 < kinetic_temp < math.inf:
        raise ValueError(f"{label}: invalid {kinetic_temp=} or {temperature_kelvin=}")
    ratio = kinetic_temp / temperature_kelvin
    if not 1 / 3 < ratio < 3:
        raise ValueError(
            f"{label}: equipartition T={kinetic_temp:.0f} K from dt_fs={time_step_fs}"
            f" fs is >=3x off temperature_kelvin={temperature_kelvin:.0f} K (ratio "
            f"{ratio:.2f}), so dt_fs is likely wrong (off by ~{ratio**-0.5:.1f}x), "
            "i.e. mislabeled or stale. Fix the reference before evaluating"
        )
    return kinetic_temp


def read_md_metric_csv(path: str) -> pd.DataFrame:
    """Per-system MD metric rows of a CSV, indexed by system, minus the rows of
    DROPPED_REFERENCE_SYSTEMS that runs started before a drop still contain, so no
    metric, cost, coverage check or protocol check counts them.
    """
    df_md = pd.read_csv(path, index_col="system")
    df_md = df_md[~df_md.index.isin(list(DROPPED_REFERENCE_SYSTEMS))]
    # dropped rows from older code that lack an integer column leave gaps that read
    # as float64, so scored rows would be re-written as e.g. scoring_protocol 2.0
    for col in ("n_atoms", "n_processes", "scoring_protocol"):
        if col in df_md and df_md[col].notna().all():
            if not df_md[col].mod(1).eq(0).all():
                raise ValueError(f"{path}: expected integers in {col}")
            df_md[col] = df_md[col].astype(int)
    return df_md


def check_scoring_protocol(df_md: pd.DataFrame, *, source: str) -> None:
    """Raise unless every per-system row was scored under the current
    MD_SCORING_PROTOCOL, so no model-level metric or comparison mixes scoring
    protocols. A missing column (CSVs from before versioning) or value is stale.
    """
    # float NaN for a missing column, like the gaps of concatenated mixed shards
    protocols = df_md.get("scoring_protocol", pd.Series(index=df_md.index, dtype=float))
    other = protocols[protocols.isna() | protocols.ne(MD_SCORING_PROTOCOL)]
    if other.empty:
        return
    found = sorted(set(other.dropna().tolist()))
    if found and min(found) > MD_SCORING_PROTOCOL:
        fix = "This checkout's scoring code is older than those rows: update it."
    else:
        fix = (
            "Rescore them from their stored rollouts: uv run scripts/run_md.py "
            "--model <model> --out-dir <run-dir> --rescore (CPU-only), then "
            "scripts/evals/md.py --md-run-dir <run-dir>."
        )
    raise ValueError(
        f"{source}: {len(other)} of {len(df_md)} systems were scored with MD scoring "
        f"protocol {found or 'none'} != current {MD_SCORING_PROTOCOL}, e.g. "
        f"{other.index[0]}. {fix}"
    )


def coverage_problems(index: pd.Index, expected: set[str]) -> list[str]:
    """Return duplicate, missing, and unexpected system coverage problems."""
    present = set(index)
    problems = []
    if index.has_duplicates:
        duplicates = sorted(index[index.duplicated()].unique())
        problems.append(f"duplicate systems {duplicates}")
    if missing := expected - present:
        problems.append(f"{len(missing)} missing e.g. {sorted(missing)[:3]}")
    if extra := present - expected:
        problems.append(f"{len(extra)} unexpected e.g. {sorted(extra)[:3]}")
    return problems


def calc_vdos(
    velocities: np.ndarray, *, time_step_fs: float
) -> tuple[np.ndarray, np.ndarray]:
    """Vibrational density of states from velocities of shape (n_frames, n_atoms, 3).

    Returns frequencies in THz and vDOS intensities: the one-sided power spectrum of
    each Hann-windowed velocity component (the Fourier transform of its
    autocorrelation function by the Wiener-Khinchin theorem), normalized to unit
    total power per component before summing. Per-component normalization weights
    every degree of freedom equally as required by equipartition (a raw sum would
    overweight light atoms by 1/mass) and mirrors the paper's normalized-VACF
    estimator. Components with zero total power (frozen atoms) are skipped.
    """
    n_frames = len(velocities)
    window = np.hanning(n_frames)[:, None, None]
    spectra = np.abs(np.fft.rfft(velocities * window, axis=0)) ** 2
    total_power = spectra.sum(axis=0, keepdims=True)
    np.divide(spectra, total_power, out=spectra, where=total_power > 0)
    freqs_thz = np.fft.rfftfreq(n_frames, d=time_step_fs * 1e-3)  # fs -> ps = 1/THz
    return freqs_thz, spectra.sum(axis=(1, 2))


def calc_vdos_error(
    freqs_ref: np.ndarray,
    vdos_ref: np.ndarray,
    freqs_pred: np.ndarray,
    vdos_pred: np.ndarray,
) -> float:
    """Wasserstein vDOS error in percent: ``100 * min(1, W1(ref, pred) / sigma_ref)``.
    Matbench W1 variant of the paper's vDOS error (its Eq. 10 uses L1 spectral overlap).

    Wasserstein-1 (earth-mover) distance between the area-normalized reference and MLIP
    vibrational power spectra, normalized by the reference's own spectral std
    ``sigma_ref`` (its frequency spread). Unlike an L1 overlap, W1 grows with how far
    vibrational weight is displaced (systematic phonon softening/hardening) instead of
    saturating (or even inverting) once peaks stop overlapping; on this benchmark it
    roughly doubles the model-discriminating spread (see
    site/src/routes/benchmarks/md/md-metrics-design.md). The reference high-frequency
    tail beyond 99.9% of its cumulative power is clipped first so W1 is not dominated
    by spectral noise far from the physical bands. 0% = perfect match, 100% = displaced
    by at least the reference's own spectral width (capped). A degenerate
    single-frequency reference (zero spread) returns 0 if the prediction matches it else
    100; a prediction with no power in the reference band also returns 100.
    """
    f_max = min(np.max(freqs_ref), np.max(freqs_pred))
    grid = np.union1d(freqs_ref, freqs_pred)
    grid = grid[grid <= f_max]
    ref = np.interp(grid, freqs_ref, vdos_ref)
    pred = np.interp(grid, freqs_pred, vdos_pred)
    for label, spectrum in (("reference", ref), ("predicted", pred)):
        if not 0 < spectrum.sum() < math.inf:  # zero if no atom moves
            raise ValueError(f"{label} vDOS has no or non-finite power")

    # convert densities to trapezoidal bin masses (density x local cell width) so the
    # score tracks spectral mass, not the (generally non-uniform) merged-grid sampling.
    # Trapezoidal half-cells at the endpoints avoid over-weighting the omega=0 (DC) bin,
    # which carries real weight for diffusive/high-temperature systems.
    bin_widths = np.gradient(grid)
    bin_widths[[0, -1]] /= 2
    ref_mass, pred_mass = ref * bin_widths, pred * bin_widths

    # clip the noisy high-frequency tail beyond 99.9% of the reference's power
    n_bins = 1 + np.searchsorted(np.cumsum(ref_mass), 0.999 * ref_mass.sum())
    grid, ref_mass, pred_mass = grid[:n_bins], ref_mass[:n_bins], pred_mass[:n_bins]
    if pred_mass.sum() <= 0:  # no MLIP power in the reference band -> max disagreement
        return 100.0

    # wasserstein_distance normalizes weights, so unnormalized masses are fine
    w1 = wasserstein_distance(grid, grid, u_weights=ref_mass, v_weights=pred_mass)
    mean_freq = np.average(grid, weights=ref_mass)
    sigma_ref = float(np.sqrt(np.average((grid - mean_freq) ** 2, weights=ref_mass)))
    if sigma_ref <= 0:  # degenerate single-frequency reference (no spread)
        return 0.0 if w1 <= 0 else 100.0
    return float(min(1, w1 / sigma_ref) * 100)


def calc_pressures(stress: np.ndarray) -> np.ndarray:
    """Per-frame pressures in GPa from (n_frames, 6) Voigt stresses (paper Eq. 5)."""
    return -stress[:, :3].sum(axis=1) / 3 / units.GPa


def _time_strides(ref_time_step_fs: float, pred_time_step_fs: float) -> tuple[int, int]:
    """Frame strides (ref, pred) that subsample two trajectories with different
    saved-frame intervals onto their common (least common multiple) time grid, i.e.
    frames i * ref_stride and i * pred_stride share identical timestamps.
    """
    ref_time_step = Fraction(str(ref_time_step_fs))
    pred_time_step = Fraction(str(pred_time_step_fs))
    common_time_step = Fraction(
        math.lcm(ref_time_step.numerator, pred_time_step.numerator),
        math.gcd(ref_time_step.denominator, pred_time_step.denominator),
    )
    return int(common_time_step / ref_time_step), int(common_time_step / pred_time_step)


def calc_pressure_metrics(
    pressures_ref: np.ndarray, pressures_pred: np.ndarray
) -> dict[str, float]:
    """All pressure metrics: the mean-pressure bias (MAE) and Wasserstein-1 distance in
    GPa, plus the histogram-overlap error E_P (paper Eq. 9) in percent.

    The MAE is the absolute difference of the separately-averaged trajectory pressures,
    ``|mean(P_ref) - mean(P_pred)|`` (paper Eq. 6-7). It deliberately does not pair
    frames: reference and MLIP trajectories are independently thermalized, so paired
    instantaneous pressures decorrelate and a frame-paired MAE would measure fluctuation
    noise rather than model bias. W1 and E_P compare the full pressure distributions,
    capturing both the mean offset and fluctuation-width differences.
    """
    return {
        "pressure_mae": abs(float(pressures_ref.mean()) - float(pressures_pred.mean())),
        "pressure_wasserstein": float(
            wasserstein_distance(pressures_ref, pressures_pred)
        ),
        "pressure_error": calc_pressure_histogram_error(pressures_ref, pressures_pred),
    }


def calc_pressure_histogram_error(
    pressures_ref: np.ndarray, pressures_pred: np.ndarray
) -> float:
    """Pressure-distribution error E_P (paper Eq. 9): the non-overlap of the
    area-normalized reference and MLIP pressure histograms over 80 shared bins, in
    percent. 0% = identical distributions, 100% = disjoint.

    Eq. 9's denominator is identically 2 (each density integrates to 1), so this is
    ``50 * sum |density_ref - density_pred| * bin_width``.
    """
    all_pressures = np.concatenate([pressures_ref, pressures_pred])
    if not np.all(np.isfinite(all_pressures)):
        raise ValueError("Pressure histogram error requires finite pressure arrays")
    lo, hi = float(all_pressures.min()), float(all_pressures.max())
    if hi == lo:  # both distributions collapse to one identical value -> full overlap
        return 0.0
    edges = np.linspace(lo, hi, 81)
    density_ref, _ = np.histogram(pressures_ref, bins=edges, density=True)
    density_pred, _ = np.histogram(pressures_pred, bins=edges, density=True)
    # Even disjoint supports can integrate to 2.0000000000000004 in float64.
    distance = np.sum(np.abs(density_ref - density_pred) * np.diff(edges))
    return float(50 * min(distance, 2))


def calc_energy_force_rmse(
    traj: Trajectory, calculator: Calculator
) -> dict[str, float]:
    """Private-label energy-fluctuation (eV/atom) and force (eV/Å) RMSE of calculator
    single-points on labeled reference frames.

    The energy RMSE uses per-trajectory mean-subtracted energies, i.e. the energy
    *fluctuations* sampled along the trajectory, not absolute energies (invariant to
    the reference's arbitrary energy zero). Forces are reference-zero-invariant, so
    their RMSE stays absolute.
    """
    if traj.energy is None or traj.forces is None:
        raise ValueError("trajectory lacks private reference energy/forces for RMSE")

    energy_pred = np.empty(traj.n_frames)
    force_se = np.empty(traj.n_frames)
    for frame_idx in range(traj.n_frames):
        atoms = traj.frame_as_atoms(frame_idx)
        atoms.calc = calculator
        energy_pred[frame_idx] = atoms.get_potential_energy()
        forces, ref_forces = atoms.get_forces(), traj.forces[frame_idx]
        if forces.shape != ref_forces.shape:  # would broadcast silently
            raise ValueError(
                f"Expected forces of shape {ref_forces.shape}, got {forces.shape}"
            )
        force_se[frame_idx] = ((forces - ref_forces) ** 2).sum()

    pred_dev = (energy_pred - energy_pred.mean()) / traj.n_atoms
    ref_dev = (traj.energy - traj.energy.mean()) / traj.n_atoms
    n_force_components = traj.n_frames * traj.n_atoms * 3
    return {
        "energy_rmse": float(np.sqrt(np.mean((pred_dev - ref_dev) ** 2))),
        "force_rmse": float(np.sqrt(force_se.sum() / n_force_components)),
    }


def scored_frame_windows(
    *,
    n_ref_frames: int,
    n_pred_frames: int,
    ref_time_step_fs: float,
    pred_time_step_fs: float,
) -> tuple[slice, slice, float, float]:
    """Frame slices (ref, pred) covering the identical closed scoring interval
    [t_crop, t_match] in both trajectories, plus t_crop and the scored span
    t_match - t_crop in fs. t_match is the largest multiple of the common (LCM) time
    grid that fits both durations (n frames saved every dt span (n - 1) * dt) and
    t_crop the equilibration crop: EQUILIBRATION_FS, at most a quarter of t_match,
    rounded down to that grid so both windows start on a shared timestamp. Raises
    ValueError if fewer than 4 common-grid frames remain: Hann windows of fewer have at
    most one non-zero sample, which makes the vDOS featureless.
    """
    ref_stride, pred_stride = _time_strides(ref_time_step_fs, pred_time_step_fs)
    # common-grid steps in [0, t_match]
    n_common = min((n_ref_frames - 1) // ref_stride, (n_pred_frames - 1) // pred_stride)
    # exact rationals: in floats 1000.0 // 0.2 is 4999.0, one step short
    common_time_step = Fraction(str(ref_time_step_fs)) * ref_stride
    n_skip = min(int(EQUILIBRATION_FS / common_time_step), n_common // 4)
    if (n_scored := n_common - n_skip) < 3:
        raise ValueError(
            f"Trajectories too short after time matching: {n_ref_frames=} and "
            f"{n_pred_frames=} give {n_scored + 1} < 4 frames on the common grid after "
            f"dropping {n_skip} equilibration steps"
        )
    return (
        slice(n_skip * ref_stride, n_common * ref_stride + 1),
        slice(n_skip * pred_stride, n_common * pred_stride + 1),
        float(n_skip * common_time_step),
        float(n_scored * common_time_step),
    )


def benchmark_window(n_frames: int, dt_fs: float) -> tuple[slice, float, float]:
    """Reference slice, equilibration and scored duration for a standard rollout."""
    window, _, crop, span = scored_frame_windows(
        n_ref_frames=n_frames,
        n_pred_frames=round(ROLLOUT_DURATION_FS / dt_fs) + 1,
        ref_time_step_fs=dt_fs,
        pred_time_step_fs=dt_fs,
    )
    return window, crop, span


def evaluate_md_system(
    ref: Trajectory,
    pred: Trajectory,
    *,
    ref_time_step_fs: float,
    pred_time_step_fs: float,
    progress_label: str | None = None,
) -> dict[str, float]:
    """All per-system MD metrics for one reference/predicted trajectory pair, keyed
    by METRIC_UNITS column names, plus the informational ``equilibration_fs`` and
    ``scored_span_fs`` of the scored window.

    Both trajectories are scored on the same closed time interval [t_crop, t_match]
    (scored_frame_windows): truncated to the same total simulation time t_match
    (given their respective time steps in fs between saved frames), matching the
    paper's same-simulation-length protocol, with the same leading equilibration
    interval t_crop = min(EQUILIBRATION_FS, t_match / 4) dropped from both, since
    both start from the same unequilibrated frame. The vDOS of both is computed
    on their common (LCM) frame grid, so both velocity estimates share one
    finite-difference spacing. Pressure metrics are NaN when either trajectory lacks
    stress data.

    Args:
        ref: Ab-initio reference trajectory.
        pred: Model-predicted trajectory.
        ref_time_step_fs: Time between saved reference frames in fs.
        pred_time_step_fs: Time between saved predicted frames in fs.
        progress_label: Optional label for coarse per-metric progress logging.
    """

    def log_progress(stage: str) -> None:
        """Print a coarse metric-stage marker for long Slurm jobs."""
        if progress_label:
            print(f"{time.strftime('%H:%M:%S')} {progress_label}: {stage}", flush=True)

    ref_window, pred_window, equilibration_fs, scored_span_fs = scored_frame_windows(
        n_ref_frames=ref.n_frames,
        n_pred_frames=pred.n_frames,
        ref_time_step_fs=ref_time_step_fs,
        pred_time_step_fs=pred_time_step_fs,
    )
    ref_stride, pred_stride = _time_strides(ref_time_step_fs, pred_time_step_fs)
    ref, pred = ref[ref_window], pred[pred_window]

    log_progress("RDF + ADF")
    (radii, g_r_ref), (angles, adf_ref) = calc_rdf_adf(ref)
    r_max = float(radii[-1] + (radii[1] - radii[0]) / 2)
    (_, g_r_pred), (_, adf_pred) = calc_rdf_adf(pred, r_max=r_max)
    metrics = {
        "equilibration_fs": equilibration_fs,
        "scored_span_fs": scored_span_fs,
        "rdf_error": calc_rdf_error(radii, g_r_ref, g_r_pred),
        "adf_error": calc_adf_error(angles, adf_ref, adf_pred),
    }

    log_progress("vDOS")
    # a central-difference velocity at spacing h damps a mode's power by
    # sinc^2(omega h), so differencing each trajectory at its own spacing scored even
    # a perfect model 5x coarser than its reference up to 26% vDOS error (C-H
    # stretches); on the common grid the estimators are identical
    common_time_step_fs = ref_time_step_fs * ref_stride
    (freqs_ref, vdos_ref), (freqs_pred, vdos_pred) = (
        calc_vdos(
            calc_velocities(traj[::stride], time_step_fs=common_time_step_fs),
            time_step_fs=common_time_step_fs,
        )
        for traj, stride in ((ref, ref_stride), (pred, pred_stride))
    )
    metrics["vdos_error"] = calc_vdos_error(freqs_ref, vdos_ref, freqs_pred, vdos_pred)

    log_progress("pressure")
    if ref.stress is not None and pred.stress is not None:
        metrics |= calc_pressure_metrics(
            calc_pressures(ref.stress), calc_pressures(pred.stress)
        )
    else:  # one or both trajectories lack stress -> undefined pressure metrics
        metrics |= dict.fromkeys(
            ("pressure_mae", "pressure_wasserstein", "pressure_error"), float("nan")
        )

    log_progress("metrics done")
    return metrics


def aggregate_md_cost(df_md: pd.DataFrame) -> dict[str, object]:
    """Model-level cost of the per-system CSV cost columns (MD_COST_COLS), merged
    like any other run units by cost.merge_audit_metadata (parallel per-system jobs ~
    one serial sweep). A mixed or partly present label (e.g. a straggler rerun
    reusing a cached pre-provenance rollout) drops the whole block with a warning.
    """
    cols = [col for col in MD_COST_COLS if col in df_md]
    rows = df_md[cols].astype(object).where(df_md[cols].notna(), None)
    units = rows.to_dict("records")
    for unit in units:  # CSV encoding of md.run_info_row
        if isinstance(flags := unit.get("acceleration"), str):
            unit["acceleration"] = [] if flags == "none" else flags.split("+")
    return merge_audit_metadata(units)


def calc_md_metrics(
    df_md: pd.DataFrame,
    *,
    expected_systems: set[str] | None = None,
    source: str = "per-system MD metrics",
) -> dict[str, object]:
    """Aggregate per-system MD metric rows (one row per system with a subset of
    PER_SYSTEM_METRIC_COLS columns) into model-level metrics.

    Means are taken over all systems, never a subset: a missing RDF, ADF or vDOS error
    raises, and a missing pressure metric (a model without stress support) or private-
    label RMSE drops that group. The combined MD score (CMDS) is
    deliberately absent: it is site-computed (see module docstring). Private-label
    energy/force RMSE rows are in eV but reported here in meV for readability.
    Cost columns aggregate via aggregate_md_cost. For publication or comparison,
    pass expected_systems to require full coverage and the current scoring protocol.
    """
    required_cols = {"rdf_error", "adf_error", "vdos_error"}
    if expected_systems is not None:
        if problems := coverage_problems(df_md.index, expected_systems):
            raise ValueError(f"{source}: {'; '.join(problems)}")
        check_scoring_protocol(df_md, source=source)
        if missing := required_cols - set(df_md):
            raise ValueError(f"{source}: missing MD metric columns {sorted(missing)}")
        # Older CSVs recorded only the overlap with the reference.
        if (
            "rollout_duration_fs" in df_md
            and not df_md["rollout_duration_fs"].isin([ROLLOUT_DURATION_FS]).all()
        ):
            raise ValueError(f"{source}: expected {ROLLOUT_DURATION_FS} fs per rollout")
        window_cols = ["equilibration_fs", "scored_span_fs"]
        if missing := set(window_cols) - set(df_md):
            raise ValueError(f"{source}: missing MD window columns {sorted(missing)}")
        for system, crop, span in df_md[window_cols].itertuples(name=None):
            expected = benchmark_window(REFERENCE_FRAMES[system], 1)[1:]
            if pd.isna(crop) or pd.isna(span) or (crop, span) != expected:
                raise ValueError(
                    f"{source}: invalid scoring window for {system}: expected "
                    f"{expected} fs (equilibration, span), got {(crop, span)}"
                )
    metric_cols = [col for col in PER_SYSTEM_METRIC_COLS if col in df_md]
    metrics: dict[str, object] = aggregate_md_cost(df_md)
    # float64 view: the mean of an all-missing nullable column is pd.NA,
    # which float() rejects, where float64 gives the NaN the drop rules below expect
    df_scores = df_md[metric_cols].astype(float)
    percentages = required_cols | {"pressure_error"}
    for col, values in df_scores.items():
        present = values.dropna()
        if (
            not np.isfinite(present).all()
            or (present < 0).any()
            or (col in percentages and (present > 100).any())
        ):
            raise ValueError(f"{source}: invalid {col} values")
    metrics |= {
        col: float(df_scores[col].mean())
        * (1000 if col in {"energy_rmse", "force_rmse"} else 1)
        for col in metric_cols
    }
    # a NaN-skipping subset mean would silently misrepresent the model while n_systems
    # suggests full coverage
    nan_cols = {col for col in metric_cols if df_scores[col].isna().any()}
    pressure_cols = {col for col in metric_cols if col.startswith("pressure_")}
    if required := sorted(nan_cols & required_cols):
        raise ValueError(f"NaN {required} for some systems:\n{df_scores[required]}")
    for col in nan_cols | (pressure_cols if nan_cols & pressure_cols else set()):
        del metrics[col]
    # Score each system before averaging: Ag, Au and Cu have 83% of the summed W1 and
    # would dominate a score of the mean
    if "pressure_wasserstein" in metrics:
        pressure_scores = PRESSURE_SCALE / (
            PRESSURE_SCALE + df_scores["pressure_wasserstein"]
        )
        metrics["pressure_score"] = float(pressure_scores.mean())
    metrics["n_systems"] = len(df_md)
    return metrics


def register_md_predictions(
    model: Model,
    df_md: pd.DataFrame,
    metrics: Mapping[str, object],
    pred_file: str,
    *,
    replace_author_reported: bool,
) -> None:
    """Keep the old CSV if the YAML rejects a new run, e.g. a protected cost."""
    if "rollout_duration_fs" not in df_md:
        raise ValueError(f"{pred_file}: missing rollout_duration_fs, rescore the run")
    try:
        old_csv = model.md_path
    except FileNotFoundError:  # never uploaded and gone, so nothing to compare with
        old_csv = None
    # a rescore keeps each rollout's run and load time
    same_run, times = False, ["run_time_sec", "load_time_sec"]
    if old_csv and {*times} <= {*df_md}:
        old_times = pd.read_csv(old_csv, index_col=0).reindex(columns=times)
        same_run = df_md[times].to_dict() == old_times.to_dict()
    out_csv = artifact_path(pred_file)
    # Omit timestamp and file name so recombining identical rows needs no upload.
    with atomic_output_path(out_csv) as tmp_csv:
        with open(tmp_csv, mode="wb") as file:
            file.write(gzip.compress(df_md.to_csv().encode(), mtime=0))
        write_metrics_to_yaml(
            model,
            metrics,
            pred_file_path=out_csv,
            same_run=same_run,
            replace_author_reported=replace_author_reported,
        )


def write_metrics_to_yaml(
    model: Model,
    metrics: Mapping[str, object],
    pred_file_path: str | None = None,
    *,
    same_run: bool = False,
    replace_author_reported: bool = False,
) -> dict[str, Any]:
    """Write model-level MD metrics from calc_md_metrics to the metrics.md section
    of a model YAML file, with unit comments and optional pred_file references.

    The ``cost`` mapping comes atomically from the ``metrics`` cost keys via
    cost.with_cost_block. ``pred_file_path=None`` recomputes the registered CSV
    (keeping its file ref), a path registers a new CSV. ``same_run`` marks a new CSV
    as a rescore of the registered rollouts: these and a cost timed in a separate run
    still belong to it. Returns the written section.
    """
    artifact_cost = {key: val for key, val in metrics.items() if key in MD_COST_COLS}
    scores: dict[str, Any] = {}
    for key, value in metrics.items():
        if key in MD_COST_COLS:
            continue
        if not isinstance(value, int | float):
            raise TypeError(f"MD metric {key}={value!r} must be a number")
        scores[key] = int(value) if key == "n_systems" else float(round(value, 4))

    def replace_metrics(existing: dict[str, Any]) -> dict[str, Any]:
        """Keep the registered file ref on recompute, never stale metrics or costs."""
        if "status" in existing:  # blanked on purpose, e.g. until the authors rerun MD
            raise ValueError(
                f"{model.name} metrics.md has status {existing['status']!r} "
                f"({existing.get('reason')}); delete it to register MD results"
            )
        block: dict[str, Any] = {}
        if pred_file_path is not None:
            block["pred_file"] = make_file_ref(artifact_name(pred_file_path))
        elif "pred_file" in existing:
            block["pred_file"] = existing["pred_file"]
        if "rollout_file" in existing and (pred_file_path is None or same_run):
            block["rollout_file"] = existing["rollout_file"]
        block = with_cost_block(
            block | scores,
            artifact_cost,
            after=next(reversed(block), "pred_file"),
            existing=existing,
            same_artifact=pred_file_path is None or same_run,
            context=f"{model.name} metrics.md",
            replace_author_reported=replace_author_reported,
        )
        # a recompute of the same CSV keeps its reproducibility verdict (rerun
        # scripts/evals/reproducibility.py if a metric code change moved its scores);
        # registering a new CSV invalidates it
        if pred_file_path is None and "reproducibility" in existing:
            block["reproducibility"] = existing["reproducibility"]
        return commented_map_with_units(block, METRIC_UNITS)

    return update_yaml_file(model.yaml_path, "metrics.md", replace_metrics)["metrics"][
        "md"
    ]
