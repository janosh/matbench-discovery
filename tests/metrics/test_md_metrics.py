"""Tests for molecular dynamics trajectory metrics."""

import dataclasses
import itertools
import re
from pathlib import Path
from typing import override

import numpy as np
import pandas as pd
import pytest
import yaml
from ase import Atoms, units
from ase.calculators.calculator import Calculator, all_changes
from ase.data import atomic_masses, covalent_radii
from ase.geometry import find_mic, get_distances

from matbench_discovery import ROOT, artifact_path
from matbench_discovery.enums import Model
from matbench_discovery.metrics import md as md_metrics
from matbench_discovery.model_yaml import update_yaml_file
from matbench_discovery.trajectory import Trajectory
from tests.utils import patch_model_metadata

PRESSURE_COLS = ("pressure_mae", "pressure_wasserstein", "pressure_error")
PRESSURE_KEYS = (*PRESSURE_COLS, "pressure_score")


class LinearCalculator(Calculator):
    """Energy rises with the sum of all coordinates, forces are constant."""

    implemented_properties = ["energy", "forces"]  # noqa: RUF012

    @override
    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: list[str] | None = None,
        system_changes: list[str] = all_changes,
    ) -> None:
        """Return the summed coordinates and -1 eV/Å along each axis."""
        super().calculate(atoms, properties, system_changes)
        assert atoms is not None
        energy = atoms.positions.sum()
        self.results = {"energy": energy, "forces": -np.ones((len(atoms), 3))}


# === RDF and ADF ===


# fixed cell, and alternating very different volumes (probes per-frame densities)
@pytest.mark.parametrize("box_lens", [(10,), (10, 16)])
def test_rdf_of_ideal_gas_is_flat(box_lens: tuple[float, ...]) -> None:
    """g(r) of uniformly random positions should match paper Eq. 4 normalization."""
    rng = np.random.default_rng(seed=0)
    n_atoms = 64
    frames = [
        Atoms(
            "Ar64", positions=rng.random((n_atoms, 3)) * box, cell=[box] * 3, pbc=True
        )
        for _ in range(40)
        for box in box_lens
    ]
    (radii, g_r), _ = md_metrics.calc_rdf_adf(Trajectory.from_ase(frames))
    # Paper Eq. 4 uses rho*N, so finite-N ideal gas plateaus at (N - 1) / N.
    expected = (n_atoms - 1) / n_atoms
    for shell in (radii < 3, radii > 3):
        mean = np.average(g_r[shell], weights=radii[shell] ** 2)
        assert mean == pytest.approx(expected, abs=0.02)


@pytest.mark.parametrize(
    ("cells", "mic_radius"),
    [
        ([np.eye(3) * 5], 2.5),
        # varying cells: the default grid follows the 4 A cell, not the 10 A one
        ([np.eye(3) * 10, np.eye(3) * 4], 2.0),
        ([np.eye(3) * 10, np.eye(3) * 9.99992], 4.99996),  # within np.allclose
        # basis vectors all ~5 A, but the b-a lattice vector is 0.5 A: half the
        # shortest basis vector (2.5 A) would over-cut and corrupt g(r) at large r
        ([[[5.0, 0, 0], [5.0, 0.5, 0], [0, 0, 5.0]]] * 4, 0.25),
    ],
    ids=["cubic", "shrunken_cell", "slight_contraction", "skewed"],
)
def test_min_image_radius_bounds_rdf_r_max(
    cells: list[np.ndarray], mic_radius: float
) -> None:
    """The RDF's default r_max is the MIC radius; larger explicit ones raise."""
    # MIC radius = half the shortest (Minkowski) lattice vector, minimized over frames
    positions = [[0, 0, 0], [0.1, 0, 0], [0, 0.1, 0]]
    traj = Trajectory.from_ase(
        [Atoms("H3", positions=positions, cell=cell, pbc=True) for cell in cells]
    )
    assert md_metrics.min_image_radius(traj.cell, traj.pbc) == pytest.approx(mic_radius)
    (radii, _), _ = md_metrics.calc_rdf_adf(traj)
    # the last of 500 bin centers sits half a bin below r_max
    assert radii[-1] == pytest.approx(mic_radius * (1 - 1 / 1000))
    for r_max in (mic_radius + 1e-8, 0, np.nan):
        with pytest.raises(ValueError, match="minimum-image validity limit"):
            md_metrics.calc_rdf_adf(traj, r_max=r_max)


def test_rdf_matches_direct_ase_histogram() -> None:
    """g(r) matches a direct get_all_distances(mic=True) histogram (triclinic)."""
    rng = np.random.default_rng(seed=0)
    cell = np.array([[6.0, 0, 0], [0.8, 6.0, 0], [0.3, -0.4, 6.0]])  # triclinic
    frames = [
        Atoms("Cu8", positions=rng.random((8, 3)) * 5, cell=cell, pbc=True)
        for _ in range(3)
    ]
    traj = Trajectory.from_ase(frames)
    (_, g_r), _ = md_metrics.calc_rdf_adf(traj)

    bin_edges = np.linspace(0, md_metrics.min_image_radius(traj.cell, traj.pbc), 501)
    upper_tri = np.triu_indices(8, k=1)
    distances = [atoms.get_all_distances(mic=True)[upper_tri] for atoms in frames]
    counts, _ = np.histogram(distances, bins=bin_edges)
    shell_volumes = 4 / 3 * np.pi * np.diff(bin_edges**3)
    n_ideal = 8**2 / 2 * len(frames) / frames[0].get_volume() * shell_volumes
    np.testing.assert_allclose(g_r, counts / n_ideal, rtol=1e-12, atol=0)


@pytest.mark.parametrize(
    ("g_r_ref", "g_r_pred", "expected"),
    [
        ([0, 2, 1], [0, 2, 1], 0),  # perfect match
        ([0, 2, 1], [1, 1, 1], 100),  # prediction equals ideal gas
        ([1, 1, 1], [0, 2, 1], 100),  # reference equals ideal gas (zero denominator)
        # trapezoid(|3-5|)=2 vs trapezoid(|[0,3,0]-1|)=3 -> 2/3
        ([0, 3, 0], [0, 5, 0], 200 / 3),
        ([0, 1.5, 1], [50, 50, 50], 100),  # capped at 100%
        ([0, 2, 1], [0, np.nan, 1], np.nan),  # calc_md_metrics raises on NaN
    ],
)
def test_calc_rdf_error(
    g_r_ref: list[float], g_r_pred: list[float], expected: float
) -> None:
    """RDF error should match hand-computed values on small grids."""
    radii = np.array([1.0, 2.0, 3.0])
    err = md_metrics.calc_rdf_error(radii, np.array(g_r_ref), np.array(g_r_pred))
    assert err == pytest.approx(expected, nan_ok=True)


RIGHT_ANGLE = [(0, 0, 0), (0.6, 0, 0), (0, 0.6, 0)]
TETRAHEDRON = [(0, 0, 0), (1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]


@pytest.mark.parametrize(
    ("atoms", "bond_length", "angle"),
    [
        (Atoms("H3", RIGHT_ANGLE, cell=[6] * 3, pbc=True), 0.6, 90),
        (
            Atoms("CH4", np.array(TETRAHEDRON) / np.sqrt(3), cell=[8] * 3, pbc=True),
            1,
            np.degrees(np.arccos(-1 / 3)),
        ),
        (
            Atoms(
                "H3",
                [(0.1, 0.1, 0.1), (3.5, 0.1, 0.1), (0.1, 3.5, 0.1)],
                cell=[4] * 3,
                pbc=True,
            ),
            0.6,
            90,
        ),
        # the 0.636 A pair is within the H-H cutoff (0.775 A) but beyond the
        # minimum-image radius (0.6 A), so only atom 1 has two neighbors
        (
            Atoms(
                "H3",
                [(0, 0, 0), (0.5, 0, 0), (0.45, 0.45, 0)],
                cell=[1.2] * 3,
                pbc=True,
            ),
            np.hypot(0.05, 0.45),
            83.66,
        ),
        # molecules have no periodic images, so a small cell doesn't cut their bonds
        (Atoms("H3", RIGHT_ANGLE, cell=[1] * 3), None, 90),
    ],
    ids=["right", "tetrahedral", "wrapped", "clamped", "non_pbc_small_cell"],
)
def test_rdf_adf_peak_positions(
    atoms: Atoms, bond_length: float | None, angle: float
) -> None:
    """RDF and ADF recover known bonds, including minimum-image neighbor vectors."""
    (radii, g_r), (angles, adf) = md_metrics.calc_rdf_adf(Trajectory.from_ase([atoms]))
    if bond_length is not None:
        half_bin = radii[0]
        assert radii[np.argmax(g_r)] == pytest.approx(bond_length, abs=half_bin * 1.01)
    assert angles[np.argmax(adf)] == pytest.approx(angle, abs=0.501)
    assert adf.sum() * (angles[1] - angles[0]) == pytest.approx(1, rel=1e-12)


def test_adf_without_bonds_raises() -> None:
    """Atoms too far apart for any bond angle have no ADF, non-finite ones no RDF."""
    atoms = Atoms("H3", np.array(RIGHT_ANGLE) * 3, cell=[6] * 3, pbc=True)
    with pytest.raises(ValueError, match="no bonded neighbor angle pairs"):
        md_metrics.calc_rdf_adf(Trajectory.from_ase([atoms]))
    broken = atoms.copy()
    broken.positions[0, 0] = np.nan
    with pytest.raises(ValueError, match="non-finite positions or cell"):
        md_metrics.calc_rdf_adf(Trajectory.from_ase([atoms, broken]))


def test_adf_rigid_transform_invariant() -> None:
    """ADF should be invariant to rigid rotations and translations."""
    positions = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.2, -0.1],
            [-0.3, 1.1, 0.4],
            [0.5, -0.7, 1.2],
            [-1.0, -0.4, 0.6],
        ]
    )
    rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    adfs = [
        md_metrics.calc_rdf_adf(
            Trajectory.from_ase([Atoms("C5", positions=pos, cell=[50] * 3)])
        )[1][1]
        for pos in (positions, positions @ rotation.T + [7, -3, 2])
    ]
    assert np.count_nonzero(adfs[0]) > 10
    np.testing.assert_allclose(adfs[1], adfs[0], rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("bond_tolerance", [1.25, 1.6])
def test_bond_angles(bond_tolerance: float) -> None:
    """_bond_angles yields every unordered bonded-neighbor pair of each center in
    per-center itertools.combinations order.
    """
    rng = np.random.default_rng(seed=0)
    grid = 2.4 * np.array(list(itertools.product(range(2), repeat=3)))
    atoms = Atoms("CSi2CSi2CSi", cell=[6] * 3, pbc=True)  # per-pair cutoffs
    r_cov = covalent_radii[atoms.numbers]
    cutoffs = np.minimum(bond_tolerance * (r_cov[:, None] + r_cov[None, :]), 3)
    for _ in range(3):  # varying coordination
        vectors, distances = get_distances(
            grid + rng.normal(scale=0.05, size=(8, 3)), cell=atoms.cell, pbc=atoms.pbc
        )
        bonded = (distances > 1e-12) & (distances <= cutoffs)
        pairs = [
            (center, left, right)
            for center in range(len(atoms))
            for left, right in itertools.combinations(np.flatnonzero(bonded[center]), 2)
        ]
        centers, lefts, rights = np.array(pairs).T
        unit_left = vectors[centers, lefts] / distances[centers, lefts][:, None]
        unit_right = vectors[centers, rights] / distances[centers, rights][:, None]
        cosines = np.einsum("pd,pd->p", unit_left, unit_right)
        expected = np.degrees(np.arccos(np.clip(cosines, -1, 1)))
        angles = md_metrics._bond_angles(vectors, distances, cutoffs)  # noqa: SLF001
        np.testing.assert_array_equal(angles, expected)


@pytest.mark.parametrize(
    ("adf_ref", "adf_pred", "expected"),
    [
        ([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0),  # identical -> W1 = 0
        # half the mass shifted 0->90 deg: W1 = 45 deg, background W1 = 90 deg -> 50%
        ([1.0, 0.0, 0.0], [0.5, 0.5, 0.0], 50),
        # prediction equals the sin background ([0,1,0]): W1 == background W1 -> 100%
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 100),
        # mass shifted further than the background (0->180 deg): capped at 100%
        ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 100),
    ],
    ids=["identical", "half_shift", "equals_background", "disjoint"],
)
def test_calc_adf_error(
    adf_ref: list[float], adf_pred: list[float], expected: float
) -> None:
    """ADF error = W1(ref,pred) / W1(ref, sin-background), capped at 100%."""
    angles = np.array([0.0, 90.0, 180.0])  # coarse grid with an exact sin background
    error = md_metrics.calc_adf_error(angles, np.array(adf_ref), np.array(adf_pred))
    assert error == pytest.approx(expected)


def test_calc_adf_error_featureless_reference() -> None:
    """A reference equal to the random-neighbor background has no error scale."""
    angles = np.arange(0.5, 180)
    background = np.sin(np.radians(angles))
    assert md_metrics.calc_adf_error(angles, background, background) == 100


# === velocities and vDOS ===


@pytest.mark.parametrize(
    ("velocity", "time_step_fs", "box_len"),
    [
        ((0.02, -0.01, 0.005), 2.0, 100.0),  # slow, -y wraps once at the origin
        ((0.4, 0.0, 0.0), 1.0, 5.0),  # crosses the periodic boundary repeatedly
    ],
    ids=["linear", "pbc_crossings"],
)
def test_calc_velocities_constant_motion(
    velocity: tuple[float, float, float], time_step_fs: float, box_len: float
) -> None:
    """Constant motion gives that exact velocity per frame, even across PBC wraps."""
    n_frames = 20
    frames = [  # positions wrapped into the box by the % operator
        Atoms(
            "H",
            positions=[np.multiply(velocity, time_step_fs * step) % box_len],
            cell=[box_len] * 3,
            pbc=True,
        )
        for step in range(n_frames)
    ]
    traj = Trajectory.from_ase(frames)
    velocities = md_metrics.calc_velocities(traj, time_step_fs=time_step_fs)
    np.testing.assert_allclose(
        velocities, np.tile(velocity, (n_frames, 1, 1)), rtol=1e-12, atol=1e-12
    )
    for bad_step in (0, np.nan):
        with pytest.raises(ValueError, match="must be positive and finite"):
            md_metrics.calc_velocities(traj, time_step_fs=bad_step)


def make_random_walk(n_frames: int, jumps: dict[int, float]) -> Trajectory:
    """Wrapped 4-atom random walk (0.05 A RMS steps) whose step into frame idx is
    replaced by a jump of the given size, mimicking concatenated runs.
    """
    rng = np.random.default_rng(0)
    steps = rng.normal(scale=0.05 / np.sqrt(3), size=(n_frames - 1, 4, 3))
    for frame_idx, size in jumps.items():
        steps[frame_idx - 1] = rng.choice([-1, 1], size=(4, 3)) * size / np.sqrt(3)
    positions = np.concatenate([np.zeros((1, 4, 3)), np.cumsum(steps, axis=0)])
    cell = np.tile(6 * np.eye(3), (n_frames, 1, 1))
    return Trajectory(np.array([29] * 4), positions % 6, cell, np.ones(3, bool))


@pytest.mark.parametrize("variable_cell", [False, True])
def test_mic_steps_with_large_jump(variable_cell: bool) -> None:
    """One large jump in a skew cell must not change neighboring displacements."""
    traj = make_random_walk(100, {11: 4.0})
    traj.cell[:, 1] = [3, 5, 0]
    if variable_cell:
        traj.cell[:, 1, 1] += np.arange(100) / 100
    expected = [
        find_mic(end - start, cell, traj.pbc)[0]
        for (start, end), cell in zip(
            itertools.pairwise(traj.positions), traj.cell[:-1], strict=True
        )
    ]
    np.testing.assert_array_equal(md_metrics.mic_steps(traj), expected)


@pytest.mark.parametrize(
    ("cell", "positions"),
    [
        # Half a lattice vector: rounding the safety limit up skips the skew-cell MIC.
        (
            np.array([[1, 2, 0], [2, 3, 0], [0, 0, 20]], dtype=np.float32),
            np.array([[0, 0, 0], [0.5, 1, 0]]),
        ),
        (10 * np.eye(3), np.array([[8, 0, 0], [1, 0, 0]], dtype=np.uint8)),
    ],
)
def test_mic_steps_dtype(cell: np.ndarray, positions: np.ndarray) -> None:
    """Direct trajectory arrays must preserve the same image as ASE."""
    traj = Trajectory(
        np.array([1]), positions[:, None], np.stack([cell, cell]), np.ones(3, bool)
    )
    expected, _ = find_mic(np.diff(positions.astype(float), axis=0), cell, traj.pbc)
    np.testing.assert_array_equal(md_metrics.mic_steps(traj)[0], expected)


@pytest.mark.parametrize(
    ("jumps", "expected"),
    [
        ({}, ()),  # thousands of PBC wraps alone are not splices
        ({40: 2.0}, (40,)),
        ({7: 2.0, 70: 1.5}, (7, 70)),
        ({40: 0.2}, ()),  # 4x the RMS step stays below the 5x threshold
    ],
    ids=["clean", "one_splice", "two_splices", "below_threshold"],
)
def test_find_splices(jumps: dict[int, float], expected: tuple[int, ...]) -> None:
    """Splices are frames reached by an outsized minimum-image step, wraps are not."""
    traj = make_random_walk(100, jumps)
    assert md_metrics.find_splices(traj) == expected
    if expected:
        message = f"'Cu' joins independent runs at frames {expected}"
        with pytest.raises(ValueError, match=re.escape(message)):
            md_metrics.check_reference_splices(traj, system_name="Cu")
    else:
        md_metrics.check_reference_splices(traj, system_name="Cu")


def test_find_splices_invalid_input() -> None:
    """Frozen and non-finite trajectories raise."""
    traj = make_random_walk(10, {})
    traj.positions[2, 0, 0] = np.nan
    with pytest.raises(ValueError, match="non-finite positions or cell"):
        md_metrics.find_splices(traj)
    traj.positions[:] = 0
    with pytest.raises(ValueError, match="median frame-to-frame step is zero"):
        md_metrics.find_splices(traj)


def test_equipartition_temperature() -> None:
    """Equipartition T recovers the velocities' temperature and scales as 1/dt**2."""
    rng = np.random.default_rng(0)
    n_atoms, n_frames, dt = 32, 6, 1.5  # fs
    velocity = rng.normal(scale=0.01, size=(n_atoms, 3))  # A/fs, constant per atom
    base = rng.uniform(0, 10, size=(n_atoms, 3))
    traj = Trajectory.from_ase(
        [
            Atoms("Cu32", positions=base + velocity * (step * dt), cell=[80] * 3)
            for step in range(n_frames)
        ]
    )
    temp = md_metrics.equipartition_temperature(traj, time_step_fs=dt)
    # independent expectation from the same constant velocities (linear motion -> exact)
    factor = 1e10 * units.J / units.kg  # 1 amu*(A/fs)^2 in eV
    ke_ev = 0.5 * atomic_masses[29] * (velocity**2).sum() * factor
    expected = 2 * ke_ev / (3 * n_atoms * units.kB)
    assert temp == pytest.approx(expected, rel=1e-9)
    # halving the assumed dt quadruples the inferred temperature
    half_dt = md_metrics.equipartition_temperature(traj, time_step_fs=dt / 2)
    assert half_dt == pytest.approx(4 * temp, rel=1e-9)


@pytest.mark.parametrize(
    ("moving", "target"), [(False, 300), (True, 0), (True, np.nan), (True, np.inf)]
)
def test_check_reference_dt_invalid_temperature(moving: bool, target: float) -> None:
    """Reject frozen frames and non-positive or non-finite targets before dividing."""
    traj = make_random_walk(5, {})
    if not moving:
        traj.positions[:] = 0
    with pytest.raises(ValueError, match="invalid kinetic_temp"):
        md_metrics.check_reference_dt(
            traj, time_step_fs=1, temperature_kelvin=target, label="Cu"
        )


def test_calc_vdos_spectrum() -> None:
    """VDOS peaks at each atom's frequency, per-DOF normalized (quiet == loud)."""
    times_ps = np.arange(2000) * 2e-3
    velocities = np.zeros((len(times_ps), 2, 3))  # each atom oscillates along x
    velocities[:, 0, 0] = np.cos(2 * np.pi * 5 * times_ps)
    velocities[:, 1, 0] = 0.1 * np.cos(2 * np.pi * 12.5 * times_ps)
    freqs, vdos = md_metrics.calc_vdos(velocities, time_step_fs=2.0)

    bands = [abs(freqs - center) < 2.5 for center in (5, 12.5)]
    for band, center in zip(bands, (5, 12.5), strict=True):
        peak = freqs[band][np.argmax(vdos[band])]
        assert peak == pytest.approx(center, abs=freqs[1])  # one frequency bin
    # a raw (unnormalized) power sum would give a weight ratio of ~100
    weights = [vdos[band].sum() for band in bands]
    assert weights == pytest.approx([1, 1], abs=1e-6)


def gaussian(freqs: np.ndarray, center: float, sigma: float = 1) -> np.ndarray:
    """Spectrum with one Gaussian peak."""
    return np.exp(-(((freqs - center) / sigma) ** 2) / 2)


def test_calc_vdos_error_w1_shift_monotonic() -> None:
    """W1 VDOS error is 0 if identical, 100*shift/sigma_ref, capped at 100%."""
    freqs = np.linspace(0, 40, 801)
    ref = gaussian(freqs, 10)  # sigma_ref = 1 THz
    errs = [
        md_metrics.calc_vdos_error(freqs, ref, freqs, gaussian(freqs, 10 + shift))
        for shift in (0, 0.25, 0.5, 0.75, 1.5)
    ]
    assert errs[0] == 0
    # clipping at 99.9% of the reference's power also cuts the shifted peaks' tails; a
    # shift beyond the reference's own spectral width saturates at the 100% cap
    assert errs == pytest.approx([0, 25, 50, 75, 100], abs=2)


@pytest.mark.parametrize("bad_value", [0, np.inf, np.nan])
@pytest.mark.parametrize("label", ["reference", "predicted"])
def test_calc_vdos_error_invalid_input(bad_value: float, label: str) -> None:
    """Spectra of frozen atoms or non-finite velocities are never scored."""
    freqs = np.linspace(0, 10, 11)
    bad, good = np.full(11, float(bad_value)), np.ones(11)
    ref, pred = (bad, good) if label == "reference" else (good, bad)
    with pytest.raises(ValueError, match=f"{label} vDOS has no or non-finite power"):
        md_metrics.calc_vdos_error(freqs, ref, freqs, pred)


def test_calc_vdos_error_edge_cases() -> None:
    """Power outside the reference band only counts if there is none inside, and a
    delta reference is 0 only for the same line.
    """
    freqs = np.linspace(0, 40, 401)
    ref = gaussian(freqs, 8)
    pred_far = gaussian(freqs, 35)  # all power above the clipped band
    assert md_metrics.calc_vdos_error(freqs, ref, freqs, pred_far) == 100
    # a spurious high-frequency peak beside the right one is clipped
    error = md_metrics.calc_vdos_error(freqs, ref, freqs, ref + 0.3 * pred_far)
    assert error == pytest.approx(0, abs=1e-9)

    # single non-zero frequency bins -> sigma_ref == 0
    deltas = {idx: np.eye(401)[idx] for idx in (50, 100, 200)}
    for idx, expected in ((50, 100), (100, 0), (200, 100)):
        error = md_metrics.calc_vdos_error(freqs, deltas[100], freqs, deltas[idx])
        assert error == expected, idx


def test_calc_vdos_error_grid_sampling_invariant() -> None:
    """VDOS error is invariant to each side's (incommensurate) rfftfreq grid."""
    # raw-density weighting would drift with sampling density
    coarse = np.fft.rfftfreq(2001, 0.0025)  # ~5 ps trajectory, 2.5 fs step
    fine = np.fft.rfftfreq(5001, 0.001)  # ~5 ps trajectory, 1 fs step

    def error(freqs_ref: np.ndarray, freqs_pred: np.ndarray, shift: float) -> float:
        """Error of a 2 THz wide peak shifted from 10 THz."""
        ref, pred = gaussian(freqs_ref, 10, 2), gaussian(freqs_pred, 10 + shift, 2)
        return md_metrics.calc_vdos_error(freqs_ref, ref, freqs_pred, pred)

    # identical physical spectrum sampled on the two grids -> near-zero error
    assert error(coarse, fine, 0) == pytest.approx(0, abs=1e-3)
    # a 1 THz peak shift gives the same error regardless of each side's grid
    converged = error(fine, fine, 1)
    assert error(coarse, fine, 1) == pytest.approx(converged, abs=0.1)
    assert error(fine, coarse, 1) == pytest.approx(converged, abs=0.1)


# === pressure ===


def test_calc_pressures() -> None:
    """Pressures average the full 3D stress trace (anisotropic: 3 GPa, not 1.5)."""
    stress = np.full((4, 6), 9.0)  # shear components don't count
    stress[:, :3] = [[-0.5] * 3, [1.0] * 3, [-2.0] * 3, [-1.0, -2.0, -6.0]]
    pressures = md_metrics.calc_pressures(stress * units.GPa)
    np.testing.assert_allclose(pressures, [0.5, -1.0, 2.0, 3.0], rtol=1e-12, atol=0)


@pytest.mark.parametrize(
    ("p_ref", "p_pred", "expected"),
    [
        (np.arange(4.0), np.arange(4.0), (0, 0, 0)),
        # Unequal lengths: mean bias 0.5; W1 = (0.5 + 0.5 + 0.5 + 1.5) / 4.
        (np.arange(4.0), np.array([0.5, 1.5]), (0.5, 0.75, 100)),
        (np.arange(7.0), np.arange(7.0)[::-1], (0, 0, 0)),
        (np.arange(4.0), (np.arange(4.0) + 0.5)[::-1], (0.5, 0.5, 100)),
        (np.array([1.0, 2, 3, 4]), np.array([3.0, 4, 5, 6]), (2, 2, 50)),
        (np.full(8, 3.0), np.full(5, 3.0), (0, 0, 0)),  # no histogram range
    ],
    ids=["identical", "unequal-len", "reversed", "offset", "half-overlap", "constant"],
)
def test_calc_pressure_metrics(
    p_ref: np.ndarray, p_pred: np.ndarray, expected: tuple[float, float, float]
) -> None:
    """Mean bias, Wasserstein distance and histogram error E_P (Eq. 9) are symmetric and
    allow reordered and unequal series.
    """
    for pressures in ((p_ref, p_pred), (p_pred, p_ref)):
        metrics = md_metrics.calc_pressure_metrics(*pressures)
        assert tuple(metrics) == PRESSURE_COLS
        assert tuple(metrics.values()) == pytest.approx(expected, rel=1e-12, abs=1e-12)


def test_calc_pressure_histogram_error_bounds() -> None:
    """Round-off never lifts disjoint samples above 100%; NaN pressures raise."""
    # these disjoint densities sum to 2.0000000000000004 before bounding
    disjoint = np.arange(17.0), 100 + np.arange(3.0)
    assert md_metrics.calc_pressure_histogram_error(*disjoint) == 100
    with pytest.raises(ValueError, match="finite"):
        md_metrics.calc_pressure_histogram_error(np.array([0.0, np.nan]), np.ones(4))


# === private energy/force diagnostics ===


def test_calc_energy_force_rmse_uses_private_labels(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Energy fluctuations and force RMSE come from private reference labels, without
    which they raise.
    """
    traj = Trajectory(
        atomic_numbers=np.array([1, 1]),
        positions=np.random.default_rng(0).random((3, 2, 3)),
        cell=np.tile(5 * np.eye(3), (3, 1, 1)),
        pbc=np.zeros(3, bool),
        energy=np.array([1.0, 3.0, 8.0]),
        forces=np.stack([np.full((2, 3), force) for force in (0, 1, 2)]),
    )
    metrics = md_metrics.calc_energy_force_rmse(traj, LinearCalculator())
    # a constant offset doesn't count: the standard deviation of the energy error
    energy_errors = traj.positions.sum(axis=(1, 2)) - traj.energy
    assert metrics["energy_rmse"] == pytest.approx(np.std(energy_errors) / 2)
    assert metrics["force_rmse"] == pytest.approx(np.sqrt((1 + 4 + 9) / 3))
    for label in ("energy", "forces"):
        with pytest.raises(ValueError, match="energy/forces"):
            md_metrics.calc_energy_force_rmse(
                dataclasses.replace(traj, **{label: None}), LinearCalculator()
            )
    # forces of the wrong shape must not broadcast into a valid RMSE
    calculator = LinearCalculator()
    monkeypatch.setattr(calculator, "get_forces", lambda *_: np.zeros((1, 3)))
    with pytest.raises(ValueError, match=r"forces of shape \(2, 3\), got \(1, 3\)"):
        md_metrics.calc_energy_force_rmse(traj, calculator)


# === frame matching ===


@pytest.mark.parametrize(
    ("n_frames", "time_steps", "windows", "crop_and_span"),
    [
        # the 1 ps cap on long spans, for equal and unequal (ref, pred) time steps
        ((20_001, 20_001), (1, 1), ((1000, 20_001), (1000, 20_001)), (1000, 19_000)),
        # 10 fs common grid
        ((10_001, 4001), (2, 5), ((500, 10_001), (200, 4001)), (1000, 19_000)),
        ((10_001, 80_001), (2, 0.25), ((500, 10_001), (4000, 80_001)), (1000, 19_000)),
        ((80_001, 8001), (0.25, 2.5), ((4000, 80_001), (400, 8001)), (1000, 19_000)),
        # the ref's 10002.5 fs are its whole length on the common 2.5 fs grid
        ((4002, 80_001), (2.5, 0.25), ((400, 4002), (4000, 40_011)), (1000, 9002.5)),
        # exact arithmetic: in floats 1000.0 // 0.2 is 4999.0
        ((100_001,) * 2, (0.2, 0.2), ((5000, 100_001),) * 2, (1000, 19_000)),
        ((625, 10_001), (2, 2), ((156, 625), (156, 625)), (312, 936)),  # 25% cap
        # the 25% cap on the short DynaMat references against their 20 ps rollouts
        ((2181, 20_001), (1, 1), ((545, 2181), (545, 2181)), (545, 1635)),
        ((3015, 20_001), (1, 1), ((753, 3015), (753, 3015)), (753, 2261)),
        # the crop follows the matched span, so a short rollout is never emptied
        ((1418, 300), (1, 1), ((74, 300), (74, 300)), (74, 225)),
        ((1418, 31), (1, 10), ((70, 301), (7, 31)), (70, 230)),
        ((10, 20), (2, 1), ((2, 10), (4, 19)), (4, 14)),  # 18 fs vs 19 fs
        ((7, 100), (2.5, 1), ((0, 7), (0, 16)), (0, 15)),  # three common 5 fs steps
        ((8, 100), (2.5, 1), ((0, 7), (0, 16)), (0, 15)),  # 17.5 fs snap to 15 fs
        ((4, 4), (1, 1), ((0, 4), (0, 4)), (0, 3)),  # the minimum: 4 frames, no crop
        ((5, 5), (1, 1), ((1, 5), (1, 5)), (1, 3)),
        ((1, 10), (1, 1), None, None),
        ((10, 3), (1, 1), None, None),
        ((10, 4), (1, 5), None, None),  # 2 common frames
        ((0, 10), (1, 1), None, None),
    ],
)
def test_scored_frame_windows(
    n_frames: tuple[int, int],
    time_steps: tuple[float, float],
    windows: tuple[tuple[int, int], tuple[int, int]] | None,
    crop_and_span: tuple[float, float] | None,
) -> None:
    """Both windows cover the same [t_crop, t_match] with t_crop = min(1 ps, 25%), and
    fewer than 4 common-grid frames raise.
    """
    kwargs = {
        "n_ref_frames": n_frames[0],
        "n_pred_frames": n_frames[1],
        "ref_time_step_fs": time_steps[0],
        "pred_time_step_fs": time_steps[1],
    }
    if windows is None or crop_and_span is None:
        with pytest.raises(ValueError, match="too short after time matching"):
            md_metrics.scored_frame_windows(**kwargs)
        return
    expected = (*itertools.starmap(slice, windows), *crop_and_span)
    assert md_metrics.scored_frame_windows(**kwargs) == expected


# === aggregation and YAML output ===


def test_calc_md_metrics() -> None:
    """Aggregation averages metrics, sums times, maxes memory peaks."""
    df_md = pd.DataFrame(
        {
            "energy_rmse": [0.001, 0.003, 0.008],
            "force_rmse": [0.1, 0.3, 0.8],
            "rdf_error": [10.0, 20.0, 60.0],
            "adf_error": [50.0, 10.0, 0.0],
            "vdos_error": [30.0, 10.0, 5.0],
            "pressure_mae": [1.0, 2.0, 6.0],
            "pressure_wasserstein": [0, 3 * md_metrics.PRESSURE_SCALE, 0],
            "pressure_error": [40.0, 60.0, 5.0],
            "run_time_sec": [100.5, 200.25, 0.25],
            "load_time_sec": [3.0, 0.0, 0.0],  # one process ran all systems
            "n_processes": [1, 0, 0],
            "max_rss_gb": [4.2, 6.1, 5.0],
            "max_gpu_mem_gb": [11.5, 9.0, 9.0],
            "hardware": ["NVIDIA H200"] * 3,
            "cost_source": ["runner"] * 3,
            # md.run_info_row CSV encoding of the acceleration list
            "acceleration": ["cuequivariance"] * 3,
        }
    )
    metrics = md_metrics.calc_md_metrics(df_md)

    labels = {key: metrics.pop(key) for key in ("cost_source", "hardware")}
    assert labels == {"cost_source": "runner", "hardware": "NVIDIA H200"}
    assert metrics.pop("acceleration") == ["cuequivariance"]
    # exact-key equality also proves combined_score is absent (CMDS is site-computed)
    assert metrics == pytest.approx(
        {
            "run_time_sec": 301,  # summed, not averaged
            "load_time_sec": 3.0,
            "n_processes": 1,
            "max_rss_gb": 6.1,  # max over systems, not averaged
            "max_gpu_mem_gb": 11.5,
            "energy_rmse": 4,
            "force_rmse": 400,
            "rdf_error": 30,
            "adf_error": 20,
            "vdos_error": 15,
            "pressure_mae": 3,
            "pressure_wasserstein": md_metrics.PRESSURE_SCALE,
            "pressure_error": 35,
            # systems score 1, 1/4 and 1, the mean W1 alone would score 0.5
            "pressure_score": 0.75,
            "n_systems": 3,
        }
    )

    # the site quotes the scale in text
    md_page = f"{ROOT}/site/src/routes/benchmarks/md"
    for path, n_digits in (
        (f"{ROOT}/site/src/lib/labels.ts", 3),
        (f"{md_page}/+page.svelte", 3),
        (f"{md_page}/md-metrics-design.md", 6),
    ):
        with open(path, encoding="utf-8") as file:
            assert f"{md_metrics.PRESSURE_SCALE:.{n_digits}f}" in file.read(), path

    # partial columns work
    partial = md_metrics.calc_md_metrics(pd.DataFrame({"rdf_error": [10.0, 20.0]}))
    assert partial == {"rdf_error": 15, "n_systems": 2}
    with pytest.raises(ValueError, match="missing MD metric columns"):
        md_metrics.calc_md_metrics(
            df_md.drop(columns="vdos_error").assign(
                scoring_protocol=md_metrics.MD_SCORING_PROTOCOL
            ),
            expected_systems=set(df_md.index),
        )
    for col in ("rdf_error", "adf_error", "vdos_error"):  # no mean over a subset
        with pytest.raises(ValueError, match=rf"NaN \['{col}'\] for some systems"):
            md_metrics.calc_md_metrics(df_md.assign(**{col: [10.0, np.nan, 20.0]}))
    for col in ("rdf_error", "adf_error", "vdos_error", "pressure_error", "force_rmse"):
        for invalid in (-1, 101, np.inf):
            if col == "force_rmse" and invalid == 101:  # only percentages end at 100
                continue
            with pytest.raises(ValueError, match=f"invalid {col}"):
                md_metrics.calc_md_metrics(df_md.assign(**{col: [0, 10, invalid]}))
    # "none" decodes to no acceleration
    no_accel = df_md.assign(acceleration="none")
    assert md_metrics.calc_md_metrics(no_accel)["acceleration"] == []
    # a partial label (e.g. an untagged cached pre-provenance rollout) drops the
    # whole cost block, never the metrics
    with pytest.warns(UserWarning, match="mixed or partial cost_source"):
        mixed = md_metrics.calc_md_metrics(
            df_md.assign(cost_source=["runner", None, "runner"])
        )
    assert set(mixed).isdisjoint(md_metrics.MD_COST_COLS)
    assert mixed["rdf_error"] == pytest.approx(30)


@pytest.mark.parametrize(
    ("cols", "dropped"),
    [
        (
            {"energy_rmse": [0.001, np.nan], "force_rmse": [0.1, np.nan]},
            ("energy_rmse", "force_rmse"),
        ),
        (
            {"energy_rmse": [np.nan, np.nan], "force_rmse": [np.nan, np.nan]},
            ("energy_rmse", "force_rmse"),
        ),
        # model without stress support: no pressure mean to publish (NaN would land
        # in the YAML), while non-pressure metrics stay
        ({col: [np.nan, np.nan] for col in PRESSURE_COLS}, PRESSURE_KEYS),
        ({col: [1.0, np.nan] for col in PRESSURE_COLS}, PRESSURE_KEYS),
        (
            {
                "pressure_mae": [1.0, 2.0],
                "pressure_wasserstein": [0.5, np.nan],
                "pressure_error": [40.0, 30.0],
            },
            PRESSURE_KEYS,
        ),
    ],
    ids=[
        "partial_energy_force",
        "all_nan_energy_force",
        "all_nan_pressure",
        "partial_pressure",
        "mismatched_pressure_nans",
    ],
)
@pytest.mark.parametrize("dtype", ["float64", "Float64"])
def test_calc_md_metrics_all_or_nothing_columns(
    cols: dict[str, list[float]], dropped: tuple[str, ...], dtype: str
) -> None:
    """E/F and pressure means publish only with full per-system coverage."""
    df_md = pd.DataFrame({"rdf_error": [10.0, 20.0]} | cols)
    metrics = md_metrics.calc_md_metrics(df_md.astype(dtype))
    # missing values are pd.NA in nullable columns, same metrics regardless
    assert metrics == md_metrics.calc_md_metrics(df_md)
    assert set(dropped).isdisjoint(metrics)
    assert set(cols) - set(dropped) <= set(metrics)
    assert metrics["rdf_error"] == pytest.approx(15)
    assert metrics["n_systems"] == 2


def test_write_metrics_to_yaml(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """metrics.md gets units, rounding and the artifact's cost after pred_file."""
    yaml_path = artifact_cache / "model.yml"
    yaml_path.write_text("model_name: test\nmetrics: {}\n", encoding="utf-8")
    model = Model["mace_mp_0"]
    patch_model_metadata(monkeypatch, model, yaml_path=str(yaml_path))

    cost = {
        "cost_source": "runner",
        "hardware": "NVIDIA H200",
        "acceleration": ["cuequivariance"],
        "run_time_sec": 4521.484,
        "load_time_sec": 12.5,
    }
    metrics: dict[str, object] = {
        **cost,
        "energy_rmse": 1.23456,
        "force_rmse": 98.7654,
        "rdf_error": 12.34567,
        "n_systems": 17,
    }
    path = "models/mace/mace-mp-0/2026-07-01-md-metrics.csv.gz"
    url = "https://example.com/2026-07-01-md-metrics.csv.gz"
    # paths outside the cache's models/ dir never land in the YAML
    prior_yaml = yaml_path.read_bytes()
    with pytest.raises(ValueError, match="must be inside"):
        md_metrics.write_metrics_to_yaml(model, metrics, pred_file_path=path)
    assert yaml_path.read_bytes() == prior_yaml

    # the local cache path is recorded as its models/... artifact name
    written = md_metrics.write_metrics_to_yaml(
        model, metrics, pred_file_path=artifact_path(path)
    )

    text = yaml_path.read_text(encoding="utf-8")
    md = yaml.safe_load(text)["metrics"]["md"]
    assert written == md, "returns the written section"
    assert list(md)[:2] == ["pred_file", "cost"]
    assert md["pred_file"] == {"name": path}
    # the upload script later adds the URL, which a recompute must keep
    update_yaml_file(str(yaml_path), "metrics.md.pred_file", {"url": url})
    assert "  cost: {source: runner, hardware: NVIDIA H200, acceleration: " in text
    assert "energy_rmse: 1.2346 # meV/atom" in text
    assert "force_rmse: 98.7654 # meV/Å" in text
    assert "rdf_error: 12.3457 # %" in text
    assert "n_systems: 17 # count" in text
    # CMDS is site-computed, never persisted
    assert "combined_score" not in text

    # recomputing the registered CSV re-derives the whole cost block from it: a
    # recompute whose CSV has no cost contradicts the runner tag and raises
    recomputed = md_metrics.write_metrics_to_yaml(
        model, {**cost, "run_time_sec": 10.0, "rdf_error": 11.0, "n_systems": 17}
    )
    assert recomputed["cost"]["run_time_sec"] == 10.0
    assert recomputed["pred_file"] == {"name": path, "url": url}
    with pytest.raises(ValueError, match="records no cost"):
        md_metrics.write_metrics_to_yaml(model, {"rdf_error": 11.0, "n_systems": 17})

    # a new source without cost columns cannot inherit the old run's cost
    md_metrics.write_metrics_to_yaml(
        model, {"rdf_error": 3.0, "n_systems": 17}, pred_file_path=artifact_path(path)
    )
    assert yaml.safe_load(yaml_path.read_text())["metrics"]["md"] == {
        "pred_file": {"name": path},
        "rdf_error": 3.0,
        "n_systems": 17,
    }

    # a cost without a source can't be attributed
    legacy_cost = {"hardware": "NVIDIA H100", "run_time_sec": 7.0, "max_rss_gb": 2.4}
    with pytest.raises(ValueError, match="records no cost_source"):
        md_metrics.write_metrics_to_yaml(
            model, {**legacy_cost, "rdf_error": 3.0, "n_systems": 17}
        )

    # a recompute keeps the reproducibility verdict, trajectories and a cost timed in a
    # separate run, a rescore (same times) the last two, another run none of them
    repro = {"status": "reproduced", "rel_changes": {"rdf_error": 0.0}}
    refs = {"rollout_file": {"name": "x"}, "reproducibility": repro}
    scores = cost | {"rdf_error": 3.0, "n_systems": 17}
    times = {"run_time_sec": [90.5, 80.0], "load_time_sec": [7.5, 0.0]}
    df_md = pd.DataFrame({"rollout_duration_fs": 1.0, **times})
    yaml_path.write_text("model_name: test\nmetrics: {}\n", encoding="utf-8")
    for changed, recompute, old_csv_gone, kept in (
        ({}, True, False, {*refs, "retimed"}),
        ({}, False, False, {"rollout_file", "retimed"}),
        ({"load_time_sec": [8.0, 0.0]}, False, False, set()),
        ({"run_time_sec": [90.5, 81.0]}, False, False, set()),
        ({}, False, True, set()),  # can't tell whether it's the same run
    ):
        md_metrics.register_md_predictions(
            model, df_md, scores, path, replace_author_reported=False
        )
        update_yaml_file(str(yaml_path), "metrics.md", refs)
        retimed = {"source": "retimed", "run_time_sec": 4000.0}
        update_yaml_file(str(yaml_path), "metrics.md.cost", retimed)
        vars(model).pop("metadata", None)  # read the registered file from the YAML
        if recompute:
            md_metrics.write_metrics_to_yaml(model, scores)
        else:
            if old_csv_gone:
                Path(artifact_path(path)).unlink()
            md_metrics.register_md_predictions(
                model,
                df_md.assign(**changed),
                scores,
                path,
                replace_author_reported=False,
            )
        md = yaml.safe_load(yaml_path.read_text())["metrics"]["md"]
        assert refs.keys() & md.keys() | {md["cost"]["source"]} - {"runner"} == kept
        file_keys = ["pred_file", *({"rollout_file"} & kept), "cost"]
        assert list(md)[: len(file_keys)] == file_keys
