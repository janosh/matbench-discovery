"""Tests for molecular dynamics trajectory metrics."""

import itertools
from fractions import Fraction
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest
import yaml
from ase import Atoms, units
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.singlepoint import SinglePointCalculator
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
ANGLES = np.array([0.0, 90.0, 180.0])  # coarse ADF grid with an exact sin background


@pytest.fixture
def np_rng() -> np.random.Generator:
    """Fresh seeded generator per test so inputs don't depend on test order."""
    return np.random.default_rng(seed=0)


class ConstantCalculator(Calculator):
    """Predicts a fixed energy and uniform force regardless of geometry."""

    implemented_properties = ["energy", "forces"]  # noqa: RUF012

    def __init__(self, energy: float = 0, force: float = 0, **kwargs: object) -> None:
        """Store the constant energy and per-component force to return."""
        super().__init__(**kwargs)
        self.energy = energy
        self.force = force

    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: list[str] | None = None,
        system_changes: list[str] = all_changes,
    ) -> None:
        """Return the stored constant energy and a uniform force on every atom."""
        super().calculate(atoms, properties, system_changes)
        assert atoms is not None
        self.results["energy"] = self.energy
        self.results["forces"] = np.full((len(atoms), 3), self.force)


def make_jiggled_frames(n_frames: int, np_rng: np.random.Generator) -> list[Atoms]:
    """Periodic 8-atom cubic-lattice frames with small random displacements."""
    # 2.4 A spacing stays inside the ~2.78 A Si-Si covalent cutoff so calc_adf finds
    # bonded triplets
    base_positions = 2.4 * np.array(
        list(itertools.product(range(2), repeat=3)), dtype=float
    )
    return [
        Atoms(
            "Si8",
            positions=base_positions + np_rng.normal(scale=0.05, size=(8, 3)),
            cell=[6] * 3,
            pbc=True,
        )
        for _ in range(n_frames)
    ]


def h2_frame(energy: float, np_rng: np.random.Generator, *, force: float = 0) -> Atoms:
    """An H2 reference frame carrying private energy and uniform force labels."""
    atoms = Atoms("H2", positions=np_rng.random((2, 3)) * 2, cell=[5] * 3)
    forces = np.full((2, 3), force)
    atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces)
    return atoms


# === RDF ===


# fixed cell, and alternating very different volumes (probes per-frame densities)
@pytest.mark.parametrize("box_lens", [(10,), (10, 16)])
def test_calc_rdf_ideal_gas_is_flat(box_lens: tuple[float, ...]) -> None:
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
    radii, g_r = md_metrics.calc_rdf(frames, n_bins=50)
    # Paper Eq. 4 uses rho*N, so finite-N ideal gas plateaus at (N - 1) / N.
    np.testing.assert_allclose(
        g_r[radii > 2].mean(), (n_atoms - 1) / n_atoms, atol=0.01
    )


def test_calc_rdf_peak_position(np_rng: np.random.Generator) -> None:
    """g(r) of a near-rigid dimer should peak at the bond length."""
    frames = [
        Atoms(
            "Si2", positions=[(0, 0, 0), (2.35 + jitter, 0, 0)], cell=[10] * 3, pbc=True
        )
        for jitter in np_rng.normal(scale=0.01, size=20)
    ]
    radii, g_r = md_metrics.calc_rdf(frames, n_bins=100)
    assert radii[np.argmax(g_r)] == pytest.approx(2.35, abs=0.05)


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
    """calc_rdf's default r_max is the MIC radius; larger explicit ones raise."""
    # MIC radius = half the shortest (Minkowski) lattice vector, minimized over frames
    pbc = np.array([True, True, True])
    assert md_metrics.min_image_radius(np.array(cells), pbc) == pytest.approx(
        mic_radius
    )
    frames = [
        Atoms("H2", positions=[[0, 0, 0], [0.05 * idx, 0, 0]], cell=cell, pbc=True)
        for idx, cell in enumerate(cells)
    ]
    n_bins = 10
    radii, _ = md_metrics.calc_rdf(frames, n_bins=n_bins)
    # last bin center sits half a bin below r_max
    assert radii[-1] == pytest.approx(mic_radius * (1 - 1 / (2 * n_bins)))
    with pytest.raises(ValueError, match="minimum-image validity limit"):
        md_metrics.calc_rdf(frames, n_bins=n_bins, r_max=mic_radius + 1e-8)
    with pytest.raises(ValueError, match="finite"):
        md_metrics.calc_rdf(frames, r_max=np.nan)


def test_calc_rdf_matches_direct_ase_histogram(
    np_rng: np.random.Generator,
) -> None:
    """calc_rdf matches a direct get_all_distances(mic=True) histogram (triclinic)."""
    cell = np.array([[6.0, 0, 0], [0.8, 6.0, 0], [0.3, -0.4, 6.0]])  # triclinic
    frames = [
        Atoms("Cu8", positions=np_rng.random((8, 3)) * 5, cell=cell, pbc=True)
        for _ in range(3)
    ]
    n_bins = 40
    radii, g_r = md_metrics.calc_rdf(frames, n_bins=n_bins)

    r_max = float(radii[-1] + (radii[1] - radii[0]) / 2)
    bin_edges = np.linspace(0, r_max, n_bins + 1)
    counts = np.zeros(n_bins)
    inv_volume_sum = 0.0
    upper_tri = np.triu_indices(8, k=1)
    for atoms in frames:
        counts += np.histogram(
            atoms.get_all_distances(mic=True)[upper_tri], bins=bin_edges
        )[0]
        inv_volume_sum += 1 / atoms.get_volume()
    shell_volumes = 4 / 3 * np.pi * np.diff(bin_edges**3)
    g_r_direct = counts / (8**2 / 2 * inv_volume_sum * shell_volumes)
    np.testing.assert_allclose(g_r, g_r_direct, rtol=0, atol=1e-12)


@pytest.mark.parametrize(
    ("formulas", "n_bins", "err_msg"),
    [
        ([], 50, "zero frames"),
        (["H"], 50, "n_atoms=1 < 2"),
        (["H2", "H3"], 50, "Inconsistent atom counts"),
        # < 2 bins must raise instead of breaking downstream grid math
        (["H2"], 1, "Need >= 2 RDF bins"),
    ],
)
def test_calc_rdf_invalid_input(formulas: list[str], n_bins: int, err_msg: str) -> None:
    """RDF should reject bad bin counts and empty/single-atom/varying trajectories."""
    frames = [Atoms(formula, cell=[5] * 3, pbc=True) for formula in formulas]
    with pytest.raises(ValueError, match=err_msg):
        md_metrics.calc_rdf(frames, n_bins=n_bins)


@pytest.mark.parametrize(
    ("g_r_ref", "g_r_pred", "expected"),
    [
        ([0, 2, 1], [0, 2, 1], 0),  # perfect match
        ([0, 2, 1], [1, 1, 1], 100),  # prediction equals ideal gas
        ([1, 1, 1], [0, 2, 1], 100),  # reference equals ideal gas (zero denominator)
        # trapezoid(|3-5|)=2 vs trapezoid(|[0,3,0]-1|)=3 -> 2/3
        ([0, 3, 0], [0, 5, 0], 200 / 3),
        ([0, 1.5, 1], [50, 50, 50], 100),  # capped at 100%
    ],
)
def test_calc_rdf_error(
    g_r_ref: list[float], g_r_pred: list[float], expected: float
) -> None:
    """RDF error should match hand-computed values on small grids."""
    radii = np.array([1.0, 2.0, 3.0])
    err = md_metrics.calc_rdf_error(radii, np.array(g_r_ref), np.array(g_r_pred))
    assert err == pytest.approx(expected)


@pytest.mark.parametrize(
    ("g_r_ref", "g_r_pred", "err_msg"),
    [
        (np.ones(3), np.ones(4), "differ"),  # mismatched grid lengths
        (np.array([0.0, -1.0, 1.0]), np.ones(3), "negative"),
        (np.array([0.0, np.inf, 1.0]), np.ones(3), "non-finite"),
    ],
)
def test_calc_rdf_error_invalid_input(
    g_r_ref: np.ndarray, g_r_pred: np.ndarray, err_msg: str
) -> None:
    """RDF error should reject mismatched, negative and non-finite distributions."""
    with pytest.raises(ValueError, match=err_msg):
        md_metrics.calc_rdf_error(np.array([1.0, 2.0, 3.0]), g_r_ref, g_r_pred)


# === ADF ===


def right_angle_h3_frame(*, cell_len: float = 6, pbc: bool = True) -> Atoms:
    """Three-atom frame with a 90-degree angle at atom 0."""
    positions = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
    return Atoms("H3", positions=positions, cell=[cell_len] * 3, pbc=pbc)


def tetrahedral_ch4_frame() -> Atoms:
    """Five-atom frame with a tetrahedral angle around atom 0."""
    neighbor_dirs = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    positions = np.vstack([[0, 0, 0], neighbor_dirs]) / np.sqrt(3)
    return Atoms("CH4", positions=positions, cell=[8] * 3, pbc=True)


def wrapped_right_angle_h3_frame() -> Atoms:
    """Three-atom frame whose 90-degree angle crosses periodic boundaries."""
    positions = [(0.1, 0.1, 0.1), (3.1, 0.1, 0.1), (0.1, 3.1, 0.1)]
    return Atoms("H3", positions=positions, cell=[4] * 3, pbc=True)


@pytest.mark.parametrize(
    ("frame", "expected_angle", "abs_tol"),
    [
        (right_angle_h3_frame(), 90.5, 1e-12),
        (tetrahedral_ch4_frame(), np.degrees(np.arccos(-1 / 3)), 0.5),
        (wrapped_right_angle_h3_frame(), 90.5, 1e-12),
        (right_angle_h3_frame(cell_len=1, pbc=False), 90.5, 1e-12),
    ],
    ids=["right", "tetrahedral", "wrapped", "non_pbc_small_cell"],
)
def test_calc_adf_peak_position(
    frame: Atoms, expected_angle: float, abs_tol: float
) -> None:
    """ADF should recover known angles, including minimum-image neighbor vectors."""
    # bond_tolerance=2 so the artificial ~1 A H-H/C-H separations count as bonded
    angles, adf = md_metrics.calc_adf([frame], n_bins=180, bond_tolerance=2.0)
    assert angles[np.argmax(adf)] == pytest.approx(expected_angle, abs=abs_tol)
    np.testing.assert_allclose(
        np.sum(adf * (angles[1] - angles[0])), 1, rtol=1e-12, atol=1e-12
    )


def test_calc_adf_rigid_transform_invariant() -> None:
    """ADF should be invariant to rigid rotations and translations."""
    positions = [
        [0.0, 0.0, 0.0],
        [1.0, 0.2, -0.1],
        [-0.3, 1.1, 0.4],
        [0.5, -0.7, 1.2],
        [-1.0, -0.4, 0.6],
    ]
    rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    frame = Atoms("H5", positions=positions, cell=[50] * 3, pbc=False)
    transformed = Atoms(
        "H5", positions=positions @ rotation.T + [7, -3, 2], cell=[50] * 3, pbc=False
    )

    angles, adf = md_metrics.calc_adf([frame], n_bins=90, bond_tolerance=5.0)
    transformed_angles, transformed_adf = md_metrics.calc_adf(
        [transformed], n_bins=90, bond_tolerance=5.0
    )
    np.testing.assert_allclose(transformed_angles, angles, rtol=0, atol=0)
    np.testing.assert_allclose(transformed_adf, adf, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("bond_tolerance", [1.25, 1.6])
def test_bond_angles_and_single_pass(
    bond_tolerance: float, np_rng: np.random.Generator
) -> None:
    """_bond_angles yields every unordered bonded-neighbor pair of each center in
    per-center itertools.combinations order, and calc_rdf_adf's shared single pass
    equals calc_rdf plus calc_adf exactly.
    """
    frames = make_jiggled_frames(3, np_rng)
    for frame in frames:  # mixed species -> per-pair cutoffs, varying coordination
        frame.numbers[::3] = 6
    r_cov = covalent_radii[frames[0].numbers]
    cutoffs = np.minimum(bond_tolerance * (r_cov[:, None] + r_cov[None, :]), 3)
    for frame in frames:
        vectors, distances = get_distances(
            frame.positions, cell=frame.cell, pbc=frame.pbc
        )
        bonded = (distances > 1e-12) & (distances <= cutoffs)
        pairs = [
            (center, left, right)
            for center in range(len(frame))
            for left, right in itertools.combinations(np.flatnonzero(bonded[center]), 2)
        ]
        centers, lefts, rights = np.array(pairs, dtype=int).reshape(-1, 3).T
        unit_left = vectors[centers, lefts] / distances[centers, lefts][:, None]
        unit_right = vectors[centers, rights] / distances[centers, rights][:, None]
        cosines = np.einsum("pd,pd->p", unit_left, unit_right)
        expected = np.degrees(np.arccos(np.clip(cosines, -1, 1)))
        angles = md_metrics._bond_angles(vectors, distances, cutoffs)  # noqa: SLF001
        np.testing.assert_array_equal(angles, expected)

    combined = md_metrics.calc_rdf_adf(
        frames, n_rdf_bins=50, bond_tolerance=bond_tolerance
    )
    separate = {
        "rdf": md_metrics.calc_rdf(frames, n_bins=50),
        "adf": md_metrics.calc_adf(frames, bond_tolerance=bond_tolerance),
    }
    for key, (grid, density) in separate.items():
        np.testing.assert_array_equal(combined[key][0], grid)
        np.testing.assert_array_equal(combined[key][1], density)


@pytest.mark.parametrize(
    ("frames", "n_bins", "bond_tolerance", "err_msg"),
    [
        ([], 180, 1.25, "zero frames"),
        (
            [Atoms("H2", positions=[(0, 0, 0), (1, 0, 0)], cell=[6] * 3)],
            180,
            1.25,
            "n_atoms=2 < 3",
        ),
        ([right_angle_h3_frame()], 1, 1.25, "Need >= 2 ADF bins"),
        ([right_angle_h3_frame()], 180, 0.0, "must be positive"),
        ([right_angle_h3_frame()], 180, np.inf, "finite"),
        # tiny tolerance leaves no covalent bonds -> no angle triplets
        ([right_angle_h3_frame()], 180, 0.1, "no bonded neighbor angle pairs"),
        ([right_angle_h3_frame()], None, 1.25, "Pass n_rdf_bins and/or n_adf_bins"),
        (
            [Atoms("H3", positions=[(0, 0, 0), (1, 0, 0), (np.nan, 0, 0)])],
            180,
            1.25,
            "non-finite positions",
        ),
    ],
)
def test_calc_adf_invalid_input(
    frames: list[Atoms], n_bins: int | None, bond_tolerance: float, err_msg: str
) -> None:
    """ADF should reject invalid inputs and empty neighborhoods."""
    with pytest.raises(ValueError, match=err_msg):
        md_metrics.calc_rdf_adf(
            frames, n_rdf_bins=None, n_adf_bins=n_bins, bond_tolerance=bond_tolerance
        )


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
    error = md_metrics.calc_adf_error(ANGLES, np.array(adf_ref), np.array(adf_pred))
    assert error == pytest.approx(expected)


@pytest.mark.parametrize(
    ("angles", "adf_ref", "adf_pred", "err_msg"),
    [
        (ANGLES, np.ones(3), np.ones(4), "differ"),
        (ANGLES, np.zeros(3), np.ones(3), "non-positive area"),
        (ANGLES, np.array([1.0, np.nan, 0.0]), np.ones(3), "non-finite intensities"),
        (ANGLES, np.array([1.0, -0.1, 0.0]), np.ones(3), "negative intensities"),
        (np.array([0.0]), np.ones(1), np.ones(1), "angle grid"),
        (np.array([0.0, 2.0, 3.0]), np.ones(3), np.ones(3), "angle grid"),
    ],
    ids=["length_mismatch", "zero_area", "nan", "negative", "one_point", "irregular"],
)
def test_calc_adf_error_invalid_input(
    angles: np.ndarray, adf_ref: np.ndarray, adf_pred: np.ndarray, err_msg: str
) -> None:
    """ADF error should reject invalid grids and distributions."""
    with pytest.raises(ValueError, match=err_msg):
        md_metrics.calc_adf_error(angles, adf_ref, adf_pred)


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
    velocities = md_metrics.calc_velocities(frames, time_step_fs=time_step_fs)
    np.testing.assert_allclose(
        velocities, np.tile(velocity, (n_frames, 1, 1)), rtol=1e-12, atol=1e-12
    )


@pytest.mark.parametrize("variable_cell", [False, True])
def test_mic_steps_with_large_jump(variable_cell: bool) -> None:
    """One large jump in a skew cell must not change neighboring displacements."""
    frames = make_random_walk(100, {11: 4.0})
    for idx, frame in enumerate(frames):
        frame.cell = [[6, 0, 0], [3, 5 + variable_cell * idx / 100, 0], [0, 0, 6]]
    expected = [
        find_mic(end.positions - start.positions, start.cell, start.pbc)[0]
        for start, end in itertools.pairwise(frames)
    ]
    np.testing.assert_array_equal(md_metrics.mic_steps(frames), expected)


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


def make_random_walk(
    n_frames: int, jumps: dict[int, float], *, box_len: float = 6.0
) -> list[Atoms]:
    """Wrapped 4-atom random walk (0.05 A RMS steps) whose step into frame idx is
    replaced by a jump of the given size, mimicking concatenated runs.
    """
    rng = np.random.default_rng(0)
    steps = rng.normal(scale=0.05 / np.sqrt(3), size=(n_frames - 1, 4, 3))
    for frame_idx, size in jumps.items():
        steps[frame_idx - 1] = rng.choice([-1, 1], size=(4, 3)) * size / np.sqrt(3)
    positions = np.concatenate([np.zeros((1, 4, 3)), np.cumsum(steps, axis=0)])
    return [
        Atoms("Cu4", positions=pos % box_len, cell=[box_len] * 3, pbc=True)
        for pos in positions
    ]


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
    frames = make_random_walk(100, jumps)
    assert md_metrics.find_splices(frames) == expected


def test_find_splices_invalid_input() -> None:
    """Frozen trajectories raise, ones too short for a step median are clean."""
    frames = make_random_walk(10, {})
    with pytest.raises(ValueError, match="median frame-to-frame step is zero"):
        md_metrics.find_splices([frames[0]] * 5)
    assert md_metrics.find_splices(frames[:2]) == ()
    frames[2].positions[0, 0] = np.nan
    with pytest.raises(ValueError, match="non-finite positions or cell"):
        md_metrics.find_splices(frames)


def test_check_reference_splices() -> None:
    """Any splice in a reference raises, naming its frames."""
    md_metrics.check_reference_splices(make_random_walk(100, {}), system_name="clean")
    frames = make_random_walk(100, {40: 2.0})
    with pytest.raises(ValueError, match=r"'spliced' joins .* at frames \(40,\)"):
        md_metrics.check_reference_splices(frames, system_name="spliced")


def test_equipartition_temperature() -> None:
    """Equipartition T recovers the velocities' temperature and scales as 1/dt**2."""
    rng = np.random.default_rng(0)
    n_atoms, n_frames, dt = 32, 6, 1.5  # fs
    velocity = rng.normal(scale=0.01, size=(n_atoms, 3))  # A/fs, constant per atom
    base = rng.uniform(0, 10, size=(n_atoms, 3))
    frames = [
        Atoms("Cu32", positions=base + velocity * (step * dt), cell=[80] * 3, pbc=False)
        for step in range(n_frames)
    ]
    temp = md_metrics.equipartition_temperature(frames, time_step_fs=dt)
    # independent expectation from the same constant velocities (linear motion -> exact)
    factor = 1e10 * units.J / units.kg  # 1 amu*(A/fs)^2 in eV
    ke_ev = 0.5 * atomic_masses[29] * (velocity**2).sum() * factor
    expected = 2 * ke_ev / (3 * n_atoms * units.kB)
    assert temp == pytest.approx(expected, rel=1e-9)
    # halving the assumed dt quadruples the inferred temperature
    half_dt = md_metrics.equipartition_temperature(frames, time_step_fs=dt / 2)
    assert half_dt == pytest.approx(4 * temp, rel=1e-9)


@pytest.mark.parametrize(
    ("moving", "target"), [(False, 300), (True, 0), (True, np.nan), (True, np.inf)]
)
def test_check_reference_dt_invalid_temperature(moving: bool, target: float) -> None:
    """Reject frozen frames and non-positive or non-finite targets before dividing."""
    frames = make_random_walk(5, {}) if moving else [Atoms("Cu")] * 3
    with pytest.raises(ValueError, match="invalid kinetic_temp"):
        md_metrics.check_reference_dt(
            frames, time_step_fs=1, temperature_kelvin=target, label="Cu"
        )


@pytest.mark.parametrize(
    ("n_frames", "time_step_fs", "err_msg"),
    [(1, 1.0, "Need >= 2 frames"), (5, 0, "must be positive"), (5, np.nan, "finite")],
)
def test_calc_velocities_invalid_input(
    n_frames: int, time_step_fs: float, err_msg: str
) -> None:
    """Velocity estimation should validate frame count and time step."""
    frames = [Atoms("H", positions=[(0, 0, 0)], cell=[5] * 3, pbc=True)] * n_frames
    with pytest.raises(ValueError, match=err_msg):
        md_metrics.calc_velocities(frames, time_step_fs=time_step_fs)


def make_cosine_velocities(
    *freq_amp_pairs: tuple[float, float],
    n_frames: int = 2000,
    time_step_fs: float = 2.0,
) -> np.ndarray:
    """(n_frames, n_atoms, 3) velocities, atom i x-oscillating at freq_amp_pairs[i]."""
    times_ps = np.arange(n_frames) * time_step_fs * 1e-3
    velocities = np.zeros((n_frames, len(freq_amp_pairs), 3))
    for atom_idx, (freq_thz, amplitude) in enumerate(freq_amp_pairs):
        velocities[:, atom_idx, 0] = amplitude * np.cos(2 * np.pi * freq_thz * times_ps)
    return velocities


def test_calc_vdos_spectrum() -> None:
    """VDOS peaks at each atom's frequency, per-DOF normalized (quiet == loud)."""
    velocities = make_cosine_velocities((5.0, 1.0), (12.5, 0.1))  # loud + quiet atom
    freqs, vdos = md_metrics.calc_vdos(velocities, time_step_fs=2.0)

    low_band = (freqs > 2.5) & (freqs < 7.5)
    high_band = (freqs > 10) & (freqs < 15)
    freq_resolution = freqs[1] - freqs[0]
    assert freqs[low_band][np.argmax(vdos[low_band])] == pytest.approx(
        5.0, abs=freq_resolution
    )
    assert freqs[high_band][np.argmax(vdos[high_band])] == pytest.approx(
        12.5, abs=freq_resolution
    )
    # a raw (unnormalized) power sum would give a weight ratio of ~100
    assert vdos[low_band].sum() / vdos[high_band].sum() == pytest.approx(1, rel=0.05)


@pytest.mark.parametrize(
    ("velocities", "time_step_fs", "err_msg"),
    [
        (np.zeros((10, 3)), 1.0, "Expected shape"),
        # hanning(n < 4) windows are degenerate (all-zero for n=2), so 3 frames
        # must be rejected even though velocities only need 2
        (np.zeros((3, 2, 3)), 1.0, "Need >= 4 frames"),
        (np.zeros((10, 2, 3)), -1.0, "must be positive"),
        (np.zeros((10, 2, 3)), np.inf, "finite"),
        # a corrupt component must not be silently scored as a frozen one
        (np.full((10, 2, 3), np.nan), 1.0, "Non-finite velocity"),
    ],
)
def test_calc_vdos_invalid_input(
    velocities: np.ndarray, time_step_fs: float, err_msg: str
) -> None:
    """VDOS should validate velocity shape, finiteness and time step."""
    with pytest.raises(ValueError, match=err_msg):
        md_metrics.calc_vdos(velocities, time_step_fs=time_step_fs)


def test_calc_vdos_error_w1_shift_monotonic() -> None:
    """W1 VDOS error is 0 if identical, 100*shift/sigma_ref, capped at 100%."""
    freqs = np.linspace(0, 40, 801)
    ref = np.exp(-((freqs - 10) ** 2) / 2)  # sigma_ref = 1 THz, centered at 10 THz
    shifted = lambda delta: np.exp(-((freqs - (10 + delta)) ** 2) / 2)  # noqa: E731

    assert md_metrics.calc_vdos_error(
        freqs, ref, freqs, ref, band_frac=1.0
    ) == pytest.approx(0, abs=1e-9)
    errs = [
        md_metrics.calc_vdos_error(freqs, ref, freqs, shifted(delta), band_frac=1.0)
        for delta in (0.25, 0.5, 0.75)
    ]
    assert errs == pytest.approx([25, 50, 75], abs=1)  # error% == 100*shift/sigma_ref
    # a shift beyond the reference's own spectral width saturates at the 100% cap
    assert md_metrics.calc_vdos_error(
        freqs, ref, freqs, shifted(1.5), band_frac=1.0
    ) == pytest.approx(100)


@pytest.mark.parametrize(
    ("vdos_ref", "band_frac", "err_msg"),
    [
        (np.full(11, -1.0), 0.5, "negative intensities"),
        (np.zeros(11), 0.5, "non-positive area"),
        (np.full(11, np.inf), 0.5, "non-finite intensities"),
        *((np.ones(11), band_frac, "band_frac") for band_frac in (0.0, -0.1, 1.5)),
    ],
)
def test_calc_vdos_error_invalid_input(
    vdos_ref: np.ndarray, band_frac: float, err_msg: str
) -> None:
    """Reject negative, zero-area or non-finite spectra and band_frac outside (0, 1]."""
    freqs = np.linspace(0, 10, 11)
    with pytest.raises(ValueError, match=err_msg):
        md_metrics.calc_vdos_error(
            freqs, vdos_ref, freqs, np.ones(11), band_frac=band_frac
        )


def test_calc_vdos_error_edge_cases() -> None:
    """No in-band power caps at 100%; a delta reference is 0 only for the same line."""
    grid, ends = np.arange(3), np.array([1.0, 0.0, 1.0])
    assert md_metrics.calc_vdos_error(grid, ends, grid, ends) == 0
    freqs = np.linspace(0, 40, 401)
    ref = np.exp(-((freqs - 5) ** 2) / 2)  # low-frequency reference band
    pred_far = np.exp(-((freqs - 35) ** 2) / 2)  # all power above the clipped band
    assert md_metrics.calc_vdos_error(freqs, ref, freqs, pred_far) == pytest.approx(100)

    delta = np.zeros(401)
    delta[100] = 1.0  # single non-zero frequency bin -> sigma_ref == 0
    assert md_metrics.calc_vdos_error(freqs, delta, freqs, delta, band_frac=1.0) == 0
    other = np.zeros(401)
    other[200] = 1.0
    assert md_metrics.calc_vdos_error(
        freqs, delta, freqs, other, band_frac=1.0
    ) == pytest.approx(100)


def test_calc_vdos_error_band_clip_suppresses_tail() -> None:
    """band_frac < 1 penalizes a spurious far-tail prediction peak less than 1.0."""
    freqs = np.linspace(0, 40, 401)
    ref = np.exp(-((freqs - 8) ** 2) / 2)
    pred = ref + 0.3 * np.exp(-((freqs - 32) ** 2) / 2)  # spurious high-frequency peak
    clipped = md_metrics.calc_vdos_error(freqs, ref, freqs, pred, band_frac=0.999)
    unclipped = md_metrics.calc_vdos_error(freqs, ref, freqs, pred, band_frac=1.0)
    assert clipped < unclipped


def test_calc_vdos_error_grid_sampling_invariant() -> None:
    """VDOS error is invariant to each side's (incommensurate) rfftfreq grid."""
    # raw-density weighting would drift with sampling density
    shape = lambda freq, mu: np.exp(-((freq - mu) ** 2) / 8)  # noqa: E731
    coarse = np.fft.rfftfreq(2001, 0.0025)  # ~5 ps trajectory, 2.5 fs step
    fine = np.fft.rfftfreq(5001, 0.001)  # ~5 ps trajectory, 1 fs step
    # identical physical spectrum sampled on the two grids -> near-zero error
    assert md_metrics.calc_vdos_error(
        coarse, shape(coarse, 10), fine, shape(fine, 10)
    ) == pytest.approx(0, abs=0.1)
    # a 1 THz peak shift gives the same error regardless of each side's grid
    converged = md_metrics.calc_vdos_error(fine, shape(fine, 10), fine, shape(fine, 11))
    mixed_a = md_metrics.calc_vdos_error(
        coarse, shape(coarse, 10), fine, shape(fine, 11)
    )
    mixed_b = md_metrics.calc_vdos_error(
        fine, shape(fine, 10), coarse, shape(coarse, 11)
    )
    assert mixed_a == pytest.approx(converged, abs=0.1)
    assert mixed_b == pytest.approx(converged, abs=0.1)


# === pressure ===


def test_calc_pressures(np_rng: np.random.Generator) -> None:
    """Pressures average the full 3D stress trace (anisotropic: 3 GPa, not 1.5)."""
    stress_diagonals = [[-0.5] * 3, [1.0] * 3, [-2.0] * 3, [-1.0, -2.0, -6.0]]
    frames = make_jiggled_frames(len(stress_diagonals), np_rng)
    for atoms, diagonal in zip(frames, stress_diagonals, strict=True):
        stress = np.array([*diagonal, 0, 0, 0]) * units.GPa
        atoms.calc = SinglePointCalculator(atoms, stress=stress)
    np.testing.assert_allclose(
        md_metrics.calc_pressures(frames),
        [0.5, -1.0, 2.0, 3.0],
        rtol=1e-10,
        atol=1e-12,
    )


@pytest.mark.parametrize(
    ("p_ref", "p_pred", "expected_mae", "expected_w1"),
    [
        (np.arange(4.0), np.arange(4.0), 0.0, 0.0),
        (np.arange(4.0), np.arange(4.0) + 0.5, 0.5, 0.5),
        # Unequal lengths: mean bias 0.5; W1 = (0.5 + 0.5 + 0.5 + 1.5) / 4.
        (np.arange(4.0), np.array([0.5, 1.5]), 0.5, 0.75),
        (np.arange(7.0), np.arange(7.0)[::-1], 0.0, 0.0),
        (np.arange(4.0), (np.arange(4.0) + 0.5)[::-1], 0.5, 0.5),
    ],
    ids=["identical", "offset", "unequal-lengths", "reversed", "reversed-offset"],
)
def test_calc_pressure_metrics(
    p_ref: np.ndarray, p_pred: np.ndarray, expected_mae: float, expected_w1: float
) -> None:
    """Pressure bias and Wasserstein distance allow reordered and unequal series."""
    metrics = md_metrics.calc_pressure_metrics(p_ref, p_pred)
    assert metrics["pressure_mae"] == pytest.approx(expected_mae)
    assert metrics["pressure_wasserstein"] == pytest.approx(
        expected_w1, rel=1e-6, abs=0
    )


# === private energy/force diagnostics ===


def test_calc_energy_force_rmse_uses_private_labels(
    np_rng: np.random.Generator,
) -> None:
    """Energy fluctuations and force RMSE come from private reference labels."""
    frames = [
        h2_frame(1.0, np_rng, force=0),
        h2_frame(3.0, np_rng, force=1),
    ]

    metrics = md_metrics.calc_energy_force_rmse(
        frames, ConstantCalculator(energy=2.0, force=0.0)
    )

    # predicted energy fluctuations are zero; reference fluctuations are ±0.5 eV/atom
    assert metrics["energy_rmse"] == pytest.approx(0.5)
    assert metrics["force_rmse"] == pytest.approx(np.sqrt(0.5))


def test_energy_force_rmse_rejects_missing_private_labels(
    np_rng: np.random.Generator, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Private diagnostics fail loudly on unlabeled references or misshapen forces."""
    atoms = Atoms("H2", positions=np_rng.random((2, 3)) * 2, cell=[5] * 3)

    with pytest.raises(ValueError, match="energy/forces"):
        md_metrics.calc_energy_force_rmse([atoms], ConstantCalculator())

    # per-atom forces of the wrong shape must not broadcast into a valid RMSE
    calculator = ConstantCalculator()
    monkeypatch.setattr(calculator, "get_forces", lambda *_: np.zeros((1, 3)))
    with pytest.raises(ValueError, match="forces of shape"):
        md_metrics.calc_energy_force_rmse([h2_frame(1.0, np_rng)] * 2, calculator)


@pytest.mark.parametrize(
    ("shift", "expected"),
    [(0, 0), (1000, 100)],  # identical -> 0% non-overlap; far apart -> ~100%
    ids=["identical", "disjoint"],
)
def test_calc_pressure_histogram_error(
    shift: float, expected: float, np_rng: np.random.Generator
) -> None:
    """E_P (Eq. 9): 0% for identical pressure samples, ~100% for disjoint supports."""
    pressures = np_rng.normal(0, 1, 5000)
    err = md_metrics.calc_pressure_histogram_error(pressures, pressures + shift)
    assert err == pytest.approx(expected, rel=0, abs=1e-12)
    # These disjoint densities sum to 2.0000000000000004 before bounding.
    sample = np.arange(3)
    assert (
        md_metrics.calc_pressure_histogram_error(sample, sample + 9, n_bins=12) == 100
    )


def test_calc_pressure_histogram_error_partial_and_symmetry() -> None:
    """E_P is 50% for half overlap, symmetric, and 0 for identical constant samples."""
    p_ref = np.array([0.25, 0.75, 1.25, 1.75])
    p_pred = np.array([1.25, 1.75, 2.25, 2.75])
    err = md_metrics.calc_pressure_histogram_error(p_ref, p_pred, n_bins=6)
    assert err == pytest.approx(50)
    assert md_metrics.calc_pressure_histogram_error(p_pred, p_ref, n_bins=6) == err
    const = np.full(8, 3.0)
    assert md_metrics.calc_pressure_histogram_error(const, const) == 0


@pytest.mark.parametrize(
    ("func_name", "p_ref", "kwargs", "err_msg"),
    [
        ("calc_pressure_metrics", np.array([]), {}, "empty"),
        ("calc_pressure_histogram_error", np.array([]), {}, "empty"),
        ("calc_pressure_histogram_error", np.arange(4.0), {"n_bins": 1}, "bins"),
        ("calc_pressure_histogram_error", np.array([0.0, np.nan]), {}, "finite"),
    ],
)
def test_pressure_metrics_reject_bad_input(
    func_name: str, p_ref: np.ndarray, kwargs: dict[str, int], err_msg: str
) -> None:
    """Empty arrays, <2 bins and non-finite pressures raise, not return garbage."""
    with pytest.raises(ValueError, match=err_msg):
        getattr(md_metrics, func_name)(p_ref, np.arange(4.0), **kwargs)


# === frame matching and per-system evaluation ===


@pytest.mark.parametrize(
    ("n_ref", "n_pred", "ref_dt", "pred_dt", "expected"),
    [
        # spans are (n_frames - 1) * dt; both outputs cover identical [0, t_match]
        (10, 10, 1, 1, (10, 10)),  # equal everything
        (10, 20, 2, 1, (10, 19)),  # ref spans 18 fs < pred's 19 fs
        (10, 5, 1, 1, (5, 5)),  # pred shorter
        (4, 100, 2.5, 1, (3, 6)),  # ref spans 7.5 fs, snaps to 5 fs common grid
        (3, 100, 2.5, 1, (3, 6)),  # ref spans exactly 5 fs = one common step
        (7, 100, 2.5, 1, (7, 16)),  # ref spans exactly 15 fs = three common steps
        (1, 10, 1, 1, (1, 1)),  # single frame matches only t=0
    ],
)
def test_matched_frame_counts(
    n_ref: int, n_pred: int, ref_dt: float, pred_dt: float, expected: tuple[int, int]
) -> None:
    """Matched frame counts should span the same total simulation time."""
    result = md_metrics.matched_frame_counts(
        n_ref_frames=n_ref,
        n_pred_frames=n_pred,
        ref_time_step_fs=ref_dt,
        pred_time_step_fs=pred_dt,
    )
    assert result == expected


@pytest.mark.parametrize(("ref_dt", "pred_dt"), [(0, 1), (1, 0)])
def test_matched_frame_counts_rejects_zero_time_step(
    ref_dt: float, pred_dt: float
) -> None:
    """A zero time step has no common grid, so it must raise rather than divide by 0."""
    with pytest.raises(ValueError, match="must be positive"):
        md_metrics.matched_frame_counts(
            n_ref_frames=5,
            n_pred_frames=5,
            ref_time_step_fs=ref_dt,
            pred_time_step_fs=pred_dt,
        )


@pytest.mark.parametrize(
    ("n_ref", "n_pred", "ref_dt", "pred_dt", "strides", "n_skip"),
    [
        # the 1 ps cap on long spans, for equal and unequal (ref, pred) strides
        (20_001, 20_001, 1, 1, (1, 1), 1000),
        (10_001, 4001, 2, 5, (5, 2), 100),  # 10 fs common grid
        (10_001, 80_001, 2, 0.25, (1, 8), 500),
        (80_001, 8001, 0.25, 2.5, (10, 1), 400),
        (4002, 80_001, 2.5, 0.25, (1, 10), 400),  # ref 10002.5 fs, t_match 10 ps
        # exact arithmetic: in floats 1000.0 // 0.2 is 4999.0
        (100_001, 100_001, 0.2, 0.2, (1, 1), 5000),
        (25_001, 25_001, 0.2, 0.2, (1, 1), 5000),  # 5 ps span: both caps coincide
        (625, 10_001, 2, 2, (1, 1), 156),  # 25% cap at 2 fs: 1248 fs span
        # the 25% cap on the short DynaMat references against their 20 ps rollouts
        (2181, 20_001, 1, 1, (1, 1), 545),  # bulkLiMgAlZnSn 900 K
        (3015, 20_001, 1, 1, (1, 1), 753),  # bulkLiMgAlZnSn 600 K
        # the crop follows the matched span, so a short rollout is never emptied
        (1418, 300, 1, 1, (1, 1), 74),
        (1418, 31, 1, 10, (10, 1), 7),
        (4, 4, 1, 1, (1, 1), 0),  # the minimum: 4 common-grid frames, no crop
        (5, 5, 1, 1, (1, 1), 1),
    ],
)
def test_scored_frame_windows(
    n_ref: int,
    n_pred: int,
    ref_dt: float,
    pred_dt: float,
    strides: tuple[int, int],
    n_skip: int,
) -> None:
    """Both windows cover the same [t_crop, t_match] with t_crop = min(1 ps, 25%)."""
    counts = {"n_ref_frames": n_ref, "n_pred_frames": n_pred}
    time_steps = {"ref_time_step_fs": ref_dt, "pred_time_step_fs": pred_dt}
    assert md_metrics._time_strides(ref_dt, pred_dt) == strides  # noqa: SLF001
    ref_window, pred_window, equilibration_fs, scored_span_fs = (
        md_metrics.scored_frame_windows(**counts, **time_steps)
    )
    n_ref_use, n_pred_use = md_metrics.matched_frame_counts(**counts, **time_steps)
    assert (ref_window.stop, pred_window.stop) == (n_ref_use, n_pred_use)
    assert (ref_window.start, pred_window.start) == (
        n_skip * strides[0],
        n_skip * strides[1],
    )
    # exact timestamps of the first and last frame and the common-grid frame count
    ref_dt_exact, pred_dt_exact = Fraction(str(ref_dt)), Fraction(str(pred_dt))
    grids = [
        range(n_frames)[window][::stride]
        for n_frames, window, stride in zip(
            (n_ref, n_pred), (ref_window, pred_window), strides, strict=True
        )
    ]
    assert len(grids[0]) == len(grids[1]) >= 4
    for frame_idx in (0, -1):
        assert grids[0][frame_idx] * ref_dt_exact == grids[1][frame_idx] * pred_dt_exact
    t_crop = ref_window.start * ref_dt_exact
    t_match = (n_ref_use - 1) * ref_dt_exact
    assert t_crop == min(1000, t_match / 4) // (strides[0] * ref_dt_exact) * (
        strides[0] * ref_dt_exact
    )
    assert (equilibration_fs, scored_span_fs) == (
        float(t_crop),
        float(t_match - t_crop),
    )


def test_evaluate_md_system_reraises_unexpected_pressure_errors(
    np_rng: np.random.Generator, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Unexpected stress backend failures should not become NaN pressure metrics."""
    broken = Calculator()  # energy/forces not implemented, stress fails at runtime
    error = RuntimeError("simulated stress backend failure")
    monkeypatch.setattr(broken, "get_stress", Mock(side_effect=error))
    ref_traj = make_jiggled_frames(8, np_rng)
    pred_traj = make_jiggled_frames(8, np_rng)
    for atoms in (*ref_traj, *pred_traj):
        atoms.calc = broken

    with pytest.raises(RuntimeError, match="stress backend failure"):
        md_metrics.evaluate_md_system(
            ref_traj,
            pred_traj,
            ref_time_step_fs=1,
            pred_time_step_fs=1,
        )


@pytest.mark.parametrize(
    ("n_ref", "n_pred", "pred_dt"),
    [(1, 10, 1), (10, 3, 1), (10, 4, 5)],
    ids=["one-frame-ref", "short-rollout", "2-common-frames"],
)
def test_evaluate_md_system_rejects_short_trajectories(
    np_rng: np.random.Generator, n_ref: int, n_pred: int, pred_dt: float
) -> None:
    """Fewer than 4 common-grid frames in the scored window should raise."""
    with pytest.raises(ValueError, match="too short after time matching"):
        md_metrics.evaluate_md_system(
            make_jiggled_frames(n_ref, np_rng),
            make_jiggled_frames(n_pred, np_rng),
            ref_time_step_fs=1,
            pred_time_step_fs=pred_dt,
        )


# === aggregation and YAML output ===


def test_calc_md_metrics() -> None:
    """Aggregation averages metrics, sums times, maxes memory peaks."""
    df_md = pd.DataFrame(
        {
            "energy_rmse": [0.001, 0.003],
            "force_rmse": [0.1, 0.3],
            "rdf_error": [10.0, 20.0],
            "adf_error": [50.0, 10.0],
            "vdos_error": [30.0, 10.0],
            "pressure_mae": [1.0, 2.0],
            "pressure_wasserstein": [0, 3 * md_metrics.PRESSURE_SCALE],
            "pressure_error": [40.0, 60.0],
            "run_time_sec": [100.5, 200.25],
            "load_time_sec": [3.0, 0.0],  # one process ran both systems
            "n_processes": [1, 0],
            "max_rss_gb": [4.2, 6.1],
            "max_gpu_mem_gb": [11.5, 9.0],
            "hardware": ["NVIDIA H200", "NVIDIA H200"],
            "cost_source": ["runner"] * 2,
            # md.run_info_row CSV encoding of the acceleration list
            "acceleration": ["cuequivariance"] * 2,
        }
    )
    metrics = md_metrics.calc_md_metrics(df_md)

    labels = {key: metrics.pop(key) for key in ("cost_source", "hardware")}
    assert labels == {"cost_source": "runner", "hardware": "NVIDIA H200"}
    assert metrics.pop("acceleration") == ["cuequivariance"]
    # exact-key equality also proves combined_score is absent (CMDS is site-computed)
    assert metrics == pytest.approx(
        {
            "run_time_sec": 300.75,  # summed, not averaged
            "load_time_sec": 3.0,
            "n_processes": 1,
            "max_rss_gb": 6.1,  # max over systems, not averaged
            "max_gpu_mem_gb": 11.5,
            "energy_rmse": 2,
            "force_rmse": 200,
            "rdf_error": 15,
            "adf_error": 30,
            "vdos_error": 20,
            "pressure_mae": 1.5,
            "pressure_wasserstein": 1.5 * md_metrics.PRESSURE_SCALE,
            "pressure_error": 50,
            # systems score 1 and 1/4, the mean W1 alone would score 0.4
            "pressure_score": 0.625,
            "n_systems": 2,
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

    # partial columns work, unrecognized columns raise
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
            md_metrics.calc_md_metrics(df_md.assign(**{col: [10.0, np.nan]}))
    for col in ("rdf_error", "adf_error", "vdos_error", "pressure_error"):
        for invalid in (-1, 101, np.inf):
            with pytest.raises(ValueError, match=f"invalid {col}"):
                md_metrics.calc_md_metrics(df_md.assign(**{col: [10.0, invalid]}))
    with pytest.raises(ValueError, match="No recognized MD metric columns"):
        md_metrics.calc_md_metrics(pd.DataFrame({"unrelated": [1]}))
    # "none" decodes to no acceleration
    no_accel = df_md.assign(acceleration="none")
    assert md_metrics.calc_md_metrics(no_accel)["acceleration"] == []
    # a partial label (e.g. an untagged cached pre-provenance rollout) drops the
    # whole cost block, never the metrics
    with pytest.warns(UserWarning, match="mixed or partial cost_source"):
        mixed = md_metrics.calc_md_metrics(df_md.assign(cost_source=["runner", None]))
    assert set(mixed).isdisjoint(md_metrics.MD_COST_COLS)
    assert mixed["rdf_error"] == pytest.approx(15)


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
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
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

    # an untagged legacy CSV cost with no YAML cost block is skipped, not published
    legacy_cost = {"hardware": "NVIDIA H100", "run_time_sec": 7.0, "max_rss_gb": 2.4}
    recomputed = md_metrics.write_metrics_to_yaml(
        model, {**legacy_cost, "rdf_error": 3.0, "n_systems": 17}
    )
    assert "cost" not in recomputed
    assert "skipping MD cost" in capsys.readouterr().out

    # a recompute keeps the reproducibility verdict, registering a new CSV drops it
    repro = {"status": "reproduced", "rel_changes": {"rdf_error": 0.0}}
    update_yaml_file(str(yaml_path), "metrics.md", {"reproducibility": repro})
    scores = {"rdf_error": 3.0, "n_systems": 17}
    assert md_metrics.write_metrics_to_yaml(model, scores)["reproducibility"] == repro
    written = md_metrics.write_metrics_to_yaml(
        model, scores, pred_file_path=artifact_path(path)
    )
    assert "reproducibility" not in written
