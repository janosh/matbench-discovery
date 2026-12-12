"""Tests for thermal conductivity calculation module."""

import itertools
import json
from functools import partial

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.calculator import Calculator
from ase.calculators.emt import EMT
from phono3py.api_phono3py import Phono3py
from phono3py.conductivity.calculators import RTACalculator
from phonopy import Phonopy
from phonopy.phonon.mesh import Mesh
from phonopy.structure.atoms import PhonopyAtoms

from matbench_discovery import json_ready
from matbench_discovery.enums import Key
from matbench_discovery.phonons import check_imaginary_freqs, harmonic
from matbench_discovery.phonons import thermal_conductivity as ltc
from tests.utils import make_harmonic_record


@pytest.mark.parametrize(
    "forces",
    [np.zeros((1, 2, 2)), np.full((1, 2, 3), np.nan), np.full((1, 2, 3), 1j)],
)
def test_force_validation_rejects_malformed_predictions(forces: np.ndarray) -> None:
    """Force predictions require exact shape, real dtype, and finite values."""
    supercell = PhonopyAtoms(
        symbols=["Cu"] * 2, cell=np.eye(3), positions=[[0] * 3] * 2
    )
    with pytest.raises(ValueError, match="Invalid displacement forces"):
        ltc.batched_displacement_forces(
            [supercell], lambda _atoms: forces, batch_size=1, n_atoms=2
        )


@pytest.fixture
def cu_atoms() -> Atoms:
    """FCC Cu with 2x2x2 FC2, 1x1x1 FC3 supercells and a 2x2x2 q-mesh."""
    # Cu not Al: mono-isotopic Al hits a phonopy isotope-tuple parsing bug
    atoms = bulk("Cu", "fcc", a=3.615)
    atoms.info["fc2_supercell"] = 2 * np.eye(3)
    atoms.info["fc3_supercell"] = np.eye(3)
    atoms.info["q_point_mesh"] = (2, 2, 2)
    return atoms


def emt_fc2(atoms: Atoms) -> tuple[Phono3py, np.ndarray]:
    """Phono3py with the EMT FC2 of atoms in a 2x2x2 supercell, and mesh frequencies."""
    ph3 = ltc.init_phono3py(
        atoms,
        fc2_supercell=2 * np.eye(3),
        fc3_supercell=np.eye(3),
        q_point_mesh=(2, 2, 2),
    )
    ph3, _fc2_set, mesh_freqs = ltc.calc_fc2_and_freqs(ph3, EMT())
    return ph3, mesh_freqs


def emt_phonopy(atoms: Atoms) -> Phonopy:
    """Phonopy object with the EMT FC2 of atoms in a 2x2x2 supercell."""
    return harmonic.phonopy_from_phono3py(emt_fc2(atoms)[0])


@pytest.mark.parametrize(
    ("q_point_mesh", "displacement_distance"),
    [((2, 2, 2), None), ((4, 4, 4), None), ((4.0, 4, 4), None), ((2, 2, 2), 0.05)],
    ids=["defaults", "custom-mesh", "whole-float-mesh", "custom-displacement"],
)
def test_init_phono3py(
    cu_atoms: Atoms,
    q_point_mesh: tuple[int, int, int],
    displacement_distance: float | None,
) -> None:
    """Initialization preserves supercells, meshes and default/custom displacements."""
    fc2_supercell = cu_atoms.info["fc2_supercell"]
    fc3_supercell = cu_atoms.info["fc3_supercell"]
    init = partial(
        ltc.init_phono3py,
        cu_atoms,
        fc2_supercell=fc2_supercell,
        fc3_supercell=fc3_supercell,
        q_point_mesh=q_point_mesh,
    )
    # None exercises the default displacement distance
    ph3 = (
        init()
        if displacement_distance is None
        else init(displacement_distance=displacement_distance)
    )
    assert ph3.mesh_numbers is not None
    assert tuple(ph3.mesh_numbers) == q_point_mesh
    assert ph3.phonon_supercell_matrix is not None
    assert np.allclose(ph3.phonon_supercell_matrix, fc2_supercell)
    assert np.allclose(ph3.supercell_matrix, fc3_supercell)
    assert len(ph3.phonon_supercell) == len(cu_atoms) * 8  # 2x2x2 supercell
    assert len(ph3.supercell) == len(cu_atoms)  # 1x1x1 supercell
    np.testing.assert_allclose(
        np.linalg.norm(ph3.displacements, axis=-1),
        # default must match the 0.03 Å PhononDB-PBE reference displacements
        0.03 if displacement_distance is None else displacement_distance,
        rtol=1e-7,
        atol=0,
    )


@pytest.mark.parametrize(
    "bad_mesh", [(2, 2), (4.9, 4, 4), (0, 4, 4), (np.nan, 4, 4), (np.inf, 4, 4)]
)
def test_init_phono3py_rejects_invalid_q_point_mesh(
    cu_atoms: Atoms, bad_mesh: tuple[float, ...]
) -> None:
    """Fractional, non-positive, non-finite or wrong-length meshes raise."""
    with pytest.raises(ValueError, match="3 positive integers"):
        ltc.init_phono3py(
            cu_atoms,
            fc2_supercell=cu_atoms.info["fc2_supercell"],
            fc3_supercell=cu_atoms.info["fc3_supercell"],
            q_point_mesh=bad_mesh,  # ty: ignore[invalid-argument-type]
        )


def test_calc_conductivity(cu_atoms: Atoms) -> None:
    """FC2, FC3 (incl. capped) and RTA give a positive isotropic fcc Cu kappa."""
    # in <=2x2x2 FC3 cells +R and -R are one image, so inversion cancels FC3; a 2x2x2
    # q-mesh only samples Gamma, X, L where fcc group velocities vanish (kappa ~ 0)
    cu_ph3 = ltc.init_phono3py(
        atoms=cu_atoms,
        fc2_supercell=cu_atoms.info["fc2_supercell"],
        fc3_supercell=3 * np.eye(3),
        q_point_mesh=(4, 4, 4),
    )
    emt_calc = EMT()
    cu_ph3, fc2_set, freqs = ltc.calc_fc2_and_freqs(cu_ph3, emt_calc)
    assert fc2_set.shape == (
        len(cu_ph3.phonon_supercells_with_displacements),
        len(cu_ph3.phonon_supercell),
        3,
    )
    n_bz_grid, n_bands = 89, 3  # 4x4x4 mesh: 64 regular-grid points + BZ surface
    assert freqs.shape == (n_bz_grid, n_bands)

    n_fc3_displacements = len(cu_ph3.supercells_with_displacements)
    capped_forces = ltc.calc_fc3_set(cu_ph3, emt_calc, max_evaluations=0)
    assert capped_forces.shape == (n_fc3_displacements, len(cu_ph3.supercell), 3)
    assert np.count_nonzero(capped_forces) == 0
    fc3_set = ltc.calc_fc3_set(cu_ph3, calculator=emt_calc)
    assert fc3_set.shape == capped_forces.shape
    assert cu_ph3.forces is not None
    np.testing.assert_array_equal(cu_ph3.forces, fc3_set)  # assigned for produce_fc3

    cu_ph3.produce_fc3(symmetrize_fc3r=True)

    _ph3, kappa_dict, kappa = ltc.calc_conductivity(cu_ph3, [300])

    required_keys = {
        Key.kappa_tot_rta,
        Key.kappa_p_rta,
        Key.kappa_c,
        Key.mode_weights,
        Key.q_points,
        Key.ph_freqs,
        Key.mode_kappa_tot_rta,
    }
    assert set(kappa_dict) >= required_keys
    assert all(isinstance(val, np.ndarray) for val in kappa_dict.values())
    assert isinstance(kappa, RTACalculator)
    n_irreducible_q = 8  # irreducible points of the fcc 4x4x4 mesh
    assert (freqs := kappa.frequencies) is not None
    assert freqs.shape == (n_irreducible_q, 3)
    assert kappa.grid_points.shape == (n_irreducible_q,)
    assert (gamma := kappa.gamma) is not None
    assert gamma.shape == (1, 1, n_irreducible_q, 3)
    assert gamma.max() > 0  # nonzero FC3 gives anharmonic scattering

    kappa_voigt = kappa_dict[Key.kappa_tot_rta][0]  # xx, yy, zz, yz, xz, xy
    assert 1 < kappa_voigt[0] < 1000  # EMT Cu ~24 W/mK: catches unit/scale bugs
    # cubic symmetry: observed 0 diagonal spread and ~1e-16 off-diagonals; 1e-10
    # leaves ample margin above f64 eps (2.2e-16) times ~100 summed mesh terms
    np.testing.assert_allclose(kappa_voigt[:3], kappa_voigt[0], rtol=1e-10, atol=0)
    np.testing.assert_allclose(kappa_voigt[3:], 0, rtol=0, atol=1e-10 * kappa_voigt[0])


def test_calc_mode_kappa_tot() -> None:
    """Coherence term reduces to a plain band sum for constant heat capacity."""
    rng = np.random.default_rng(seed=0)
    # array axes are T, q-points, bands, xyz (coherence has an extra bands axis)
    mode_kappa_p_rta = rng.random((2, 3, 3, 3))
    mode_kappa_coherence = rng.random((2, 3, 3, 3, 3))
    heat_capacity = np.full((2, 3, 3), 0.7)

    # with C_i == C_j the weight 2 * C_i / (C_i + C_j) is exactly 1
    result = ltc.calc_mode_kappa_tot(
        mode_kappa_p_rta, mode_kappa_coherence, heat_capacity
    )
    np.testing.assert_allclose(
        result, mode_kappa_p_rta + mode_kappa_coherence.sum(axis=2), rtol=1e-12, atol=0
    )

    # zero heat capacity yields 0/0 = NaN which is zeroed, leaving only the RTA term
    result_zero_cap = ltc.calc_mode_kappa_tot(
        mode_kappa_p_rta, mode_kappa_coherence, np.zeros_like(heat_capacity)
    )
    np.testing.assert_array_equal(result_zero_cap, mode_kappa_p_rta)


class MockCalculator(Calculator):
    """Mock calculator that returns predefined forces."""

    def __init__(self, forces: np.ndarray) -> None:
        """Store the forces returned by get_forces()."""
        super().__init__()
        self.forces = forces

    def get_forces(self, atoms: Atoms | None = None) -> np.ndarray:  # noqa: ARG002
        """Return predefined forces."""
        return self.forces


def test_calc_fc2_set_with_non_diagonal_supercell() -> None:
    """FC2 keeps forces and displacement shape for a non-diagonal supercell."""
    atoms = PhonopyAtoms(  # minimal Si2 diamond-like cell
        symbols=["Si", "Si"],
        scaled_positions=[[0, 0, 0], [0.25, 0.25, 0.25]],
        cell=[[1, 0, 0], [0, 1, 0], [0, 1, 1]],
    )
    expected_det, force_scale = 2, 0.1
    ph3 = Phono3py(  # det 2 sheared FC2 supercell
        atoms,
        supercell_matrix=np.eye(3, dtype=int),
        phonon_supercell_matrix=[[2, 1, 0], [0, 1, 0], [0, 0, 1]],
    )
    ph3.generate_displacements(distance=0.03)
    ph3.generate_fc2_displacements()
    expected_forces = np.tile(
        [[force_scale, 0, 0], [-force_scale, 0, 0]], (expected_det, 1)
    )
    force_set = ltc.calc_fc2_set(ph3, MockCalculator(expected_forces))
    assert len(ph3.phonon_supercell) == len(atoms) * expected_det
    assert force_set.shape == (
        len(ph3.phonon_supercells_with_displacements),
        len(ph3.phonon_supercell),
        3,
    )
    np.testing.assert_array_equal(
        force_set, np.broadcast_to(expected_forces, force_set.shape)
    )


def test_harmonic_data_from_phono3py(cu_atoms: Atoms) -> None:
    """FC2 yields a seekpath band structure with normalized eigenvectors, DOS and Cv."""
    ph3, mesh_freqs = emt_fc2(cu_atoms)
    data = harmonic.harmonic_data_from_phono3py(ph3)
    assert data["errors"] == {}
    mesh = data["mesh"]
    assert np.asarray(mesh["weights"]).sum() == np.prod(mesh["numbers"])
    assert mesh["frequencies"].shape[0] == len(mesh["q_points"]) == len(mesh["weights"])
    # stable Cu: gamma acoustic noise (measured -3e-8..+4e-8 THz on a 3x3x3 mesh) is
    # dropped from the curves but must not be reported as imaginary
    thermal = data["thermal_properties"]
    assert thermal["n_modes"] == 3 * np.prod(mesh["numbers"])  # weighted: full grid
    assert thermal["n_modes_excluded"] == 0
    # nor may Gamma acoustic noise enter the curves when it lands above zero: an
    # on-site FC2 shift lifts every eigenvalue by shift^2, putting them at ~+shift
    # where phonopy's default cutoff=0 adds ~k_B [1 + ln(kT/hf)] entropy per mode.
    # Odd mesh: phonopy shifts even meshes off Gamma

    def modified_phonon(shift_thz: float, fc_scale: float = 1) -> Phonopy:
        """Cu FC2 scaled by fc_scale, plus an on-site shift, on a 3x3x3 mesh."""
        phonon = harmonic.phonopy_from_harmonic_data(data)
        assert phonon.force_constants is not None
        fc2 = phonon.force_constants * fc_scale
        mass = phonon.primitive.masses[0]
        on_site = (
            np.sign(shift_thz) * mass * (shift_thz / phonon.unit_conversion_factor) ** 2
        )
        fc2[0, phonon.primitive.p2s_map[0]] += on_site * np.eye(3)
        phonon.force_constants = fc2
        phonon.run_mesh([3, 3, 3])
        return phonon

    thermal_by_case = {}
    # soft: lowest off-Gamma mode 2.95 THz -> 5e-3 THz, a real branch any cutoff
    # above it (like the 0.01 THz imaginary threshold) would wrongly drop. Negative
    # shifts can't leak (phonopy drops them): above check_imaginary_freqs' -0.01 THz
    # they are noise, below it an instability the counts must report
    for case, shift_thz, fc_scale, n_excluded in (
        ("noise", 0, 1, 0),
        ("positive noise", 1e-6, 1, 0),
        ("soft", 0, (5e-3 / 2.95) ** 2, 0),
        ("negative noise", -5e-4, 1, 0),
        ("imaginary", -0.05, 1, 3),
    ):
        phonon = modified_phonon(shift_thz, fc_scale)
        thermal_by_case[case] = harmonic.harmonic_thermal_data(phonon)
        assert isinstance(phonon.mesh, Mesh)
        assert not np.asarray(phonon.mesh.qpoints)[0].any(), case  # Gamma comes first
        freqs = phonon.mesh.frequencies
        assert freqs[0] == pytest.approx([shift_thz] * 3, rel=1e-3, abs=1e-7), case
        assert freqs[1:].min() > (4e-3 if case == "soft" else 2.9), case
        assert check_imaginary_freqs(freqs) == (n_excluded > 0), case
        # exactly the 3 Gamma acoustic modes (weight 1 of 27 q-points) are dropped
        tp = phonon.thermal_properties
        assert tp is not None
        assert tp.number_of_integrated_modes == tp.number_of_modes - 3, case
        assert thermal_by_case[case]["n_modes_excluded"] == n_excluded, case
    # all-imaginary FC2: every mode but the 3 Gamma acoustic ones is excluded
    unstable = harmonic.harmonic_thermal_data(modified_phonon(0, fc_scale=-1))
    assert unstable["n_modes"] == 3 * 27
    assert unstable["n_modes_excluded"] == 3 * 27 - 3
    # phonopy's zero-point energy sums every f > 0 regardless of cutoff, so F keeps
    # 3 * h * 1e-6 THz / 2 / 27 q-points = 2.2e-8 kJ/mol from the shifted Gamma modes
    for key, atol in (
        ("free_energy", 1e-7),
        ("entropy", 1e-9),
        ("heat_capacity", 1e-9),
    ):
        np.testing.assert_allclose(
            thermal_by_case["positive noise"][key],
            thermal_by_case["noise"][key],
            rtol=1e-9,
            atol=atol,
        )
    assert thermal_by_case["noise"]["cutoff_frequency"] == 1e-4
    # FC2 breaking the acoustic sum rule beyond the cutoff fails loudly, as does a real
    # branch soft enough (lowest off-Gamma mode 5e-5 THz) for the cutoff to drop it
    for phonon, err_match in (
        (modified_phonon(1e-3), r"Gamma acoustic mode at 0\.001 THz exceeds"),
        (
            modified_phonon(0, (5e-5 / 2.95) ** 2),
            r"5 non-acoustic modes in \(0, 0\.0001\] THz \(lowest 5e-05 THz\)",
        ),
    ):
        with pytest.raises(ValueError, match=err_match):
            harmonic.harmonic_thermal_data(phonon)
    n_atoms = len(ph3.primitive)  # Cu FCC primitive has 1 atom
    band_path = data["band_path"]
    n_q = len(band_path["q_points"])
    segments = band_path["segments"]
    # seekpath's FCC path is GAMMA-X-U|K-GAMMA-L-W-X: connected segments share their
    # endpoint q-point while the U|K break advances by one
    labels = [(seg["start_label"], seg["end_label"]) for seg in segments]
    assert labels == [
        ("GAMMA", "X"),
        ("X", "U"),
        ("K", "GAMMA"),
        ("GAMMA", "L"),
        ("L", "W"),
        ("W", "X"),
    ]
    assert segments[0]["start_index"] == 0
    assert segments[-1]["end_index"] == n_q - 1
    for previous, current in itertools.pairwise(segments):
        shared = previous["end_label"] == current["start_label"]
        assert current["start_index"] == previous["end_index"] + (not shared)
    # q-points are spaced by (just over) the reference distance along each segment
    distances = band_path["distances"]
    start, end = segments[0]["start_index"], segments[0]["end_index"]
    spacing = (distances[end] - distances[start]) / (end - start)
    assert 1 <= spacing / harmonic.BAND_PATH_REFERENCE_DISTANCE <= 1.05
    assert band_path["q_points"].shape == (n_q, 3)
    assert band_path["distances"].shape == (n_q,)
    assert band_path["frequencies"].shape == (n_q, 3 * n_atoms)
    assert "group_velocities" not in band_path
    endpoints = band_path["endpoint_indices"]
    assert endpoints == sorted(
        {seg[key] for seg in segments for key in ("start_index", "end_index")}
    )
    assert 0 < len(endpoints) < n_q  # interior path points carry no eigenvectors
    eigenvectors = band_path["endpoint_eigenvectors"]
    n_endpoints = len(endpoints)
    assert eigenvectors.shape == (n_endpoints, 3 * n_atoms, n_atoms, 3, 2)
    # stored to EIGENVECTOR_DECIMALS: rounding each of the n = 6 * n_atoms components
    # by at most 0.5 * 10^-d shifts |e|^2 by at most 2 * 0.5 * 10^-d * sum|e_i|
    # <= sqrt(n) * 10^-d (Cauchy-Schwarz with |e| = 1)
    np.testing.assert_array_equal(
        eigenvectors, np.round(eigenvectors, harmonic.EIGENVECTOR_DECIMALS)
    )
    np.testing.assert_allclose(
        (eigenvectors.reshape(n_endpoints, 3 * n_atoms, -1) ** 2).sum(axis=-1),
        1,
        rtol=0,
        atol=np.sqrt(6 * n_atoms) * 10**-harmonic.EIGENVECTOR_DECIMALS,
    )
    # Gamma point: acoustic modes at zero frequency, zero distance
    np.testing.assert_allclose(band_path["q_points"][0], 0, atol=0)
    assert band_path["distances"][0] == 0
    np.testing.assert_allclose(band_path["frequencies"][0], 0, rtol=0, atol=1e-6)
    # band frequencies live in the same window as the phono3py mesh frequencies
    assert band_path["frequencies"].max() == pytest.approx(mesh_freqs.max(), rel=0.05)
    assert data["units"] == harmonic.HARMONIC_UNITS
    # every numeric field has a unit; only the null-unless-set ones are absent here
    assert set(harmonic.HARMONIC_UNITS) - numeric_leaves(data) == OPTIONAL_UNIT_FIELDS
    assert numeric_leaves(data) <= set(harmonic.HARMONIC_UNITS)
    # the hand-written fixture other tests use has the writer's layout
    fixture = make_harmonic_record()
    for section in ("primitive", "band_path", "dos", "thermal_properties"):
        assert set(fixture[section]) == set(data[section]), section
    dos = data["dos"]
    assert "mesh" not in dos
    assert len(dos["frequencies"]) == len(dos["densities"])
    # the coarse fixture mesh under-resolves the tetrahedron DOS (2.25 states); on a
    # converged mesh the DOS integrates to 3N states per primitive cell
    dense_dos = harmonic.harmonic_phonon_data(
        harmonic.phonopy_from_phono3py(ph3), mesh=(12, 12, 12)
    )["dos"]
    n_states = np.trapezoid(dense_dos["densities"], dense_dos["frequencies"])
    assert n_states == pytest.approx(3 * n_atoms, rel=1e-3)
    assert thermal["temperatures"][0] == 0
    assert thermal["temperatures"][-1] == harmonic.THERMAL_T_MAX
    assert thermal["heat_capacity"][0] == 0
    # high-T heat capacity approaches the classical 3N k_B = 24.94 J/K/mol per atom,
    # less the 3 Gamma acoustic modes the curves drop (1/8 of this 2x2x2 mesh)
    n_curve_modes = thermal["n_modes"] - 3
    assert thermal["heat_capacity"][-1] == pytest.approx(
        8.314 * n_atoms * 3 * n_curve_modes / thermal["n_modes"], rel=0.01
    )
    primitive = data["primitive"]
    assert primitive["symbols"] == ["Cu"]
    assert primitive["lattice"].shape == (3, 3)
    assert primitive["frac_coords"].shape == (n_atoms, 3)


# fields HARMONIC_UNITS covers that are null unless set (no NAC or spins in kappa-103)
NAC_UNIT_FIELDS = {f"fc2.nac_params.{key}" for key in ("born", "dielectric", "factor")}
OPTIONAL_UNIT_FIELDS = {"fc2.unitcell.magnetic_moments", *NAC_UNIT_FIELDS}


def numeric_leaves(node: object, path: str = "") -> set[str]:
    """Dotted paths of a harmonic record's numeric fields, except schema/units."""
    if isinstance(node, dict):
        return set().union(
            *(
                numeric_leaves(val, f"{path}{key}.")
                for key, val in node.items()
                if f"{path}{key}" not in {"schema_version", "units"}
            )
        )
    if isinstance(node, list) and node and all(isinstance(x, dict) for x in node):
        return set().union(*(numeric_leaves(item, path) for item in node))
    is_numeric = isinstance(node, (int, float, np.ndarray)) or (
        isinstance(node, list) and all(isinstance(x, (int, float)) for x in node)
    )
    return {path.rstrip(".")} if is_numeric and not isinstance(node, bool) else set()


@pytest.mark.parametrize(("compact_fc2", "with_nac"), [(False, False), (True, True)])
def test_harmonic_fc2_round_trip(compact_fc2: bool, with_nac: bool) -> None:
    """FC2 round-trips arbitrary-q frequencies, including compact FC2 and NAC."""
    cell = PhonopyAtoms(
        symbols=["Na", "Cl"],
        cell=np.eye(3) * 5.6,
        scaled_positions=[[0, 0, 0], [0.5, 0.5, 0.5]],
        masses=[23.5, 36.0],
    )
    phonon = Phonopy(cell, supercell_matrix=[2, 2, 2], symprec=2e-4)
    rng = np.random.default_rng(seed=0)
    n_supercell = len(phonon.supercell)
    force_constants = rng.normal(size=(n_supercell, n_supercell, 3, 3))
    force_constants += force_constants.transpose(1, 0, 3, 2)
    if compact_fc2:
        force_constants = force_constants[phonon.primitive.p2s_map]
    phonon.force_constants = force_constants
    phonon.unit_conversion_factor = 12.3
    if with_nac:
        phonon.nac_params = {
            "born": np.array([np.eye(3), -np.eye(3)]),
            "dielectric": np.eye(3) * 2,
            "factor": 14.4,
        }
    data = harmonic.harmonic_phonon_data(phonon, mesh=(2, 2, 2))
    nac_fields = NAC_UNIT_FIELDS if with_nac else set()
    assert numeric_leaves(data) & NAC_UNIT_FIELDS == nac_fields
    assert numeric_leaves(data) <= set(harmonic.HARMONIC_UNITS)
    restored = harmonic.phonopy_from_harmonic_data(
        json.loads(json.dumps(json_ready(data)))
    )
    # the sidecar stores compact FC2 (primitive-atom rows) whatever form was computed
    assert np.asarray(data["fc2"]["force_constants"]).shape == (2, n_supercell, 3, 3)
    np.testing.assert_array_equal(restored.primitive.cell, phonon.primitive.cell)
    np.testing.assert_array_equal(restored.primitive.masses, phonon.primitive.masses)
    assert restored.symmetry.tolerance == 2e-4
    assert restored.unit_conversion_factor == 12.3
    q_points = np.vstack(([0, 0, 0], [0.5, 0, 0], rng.uniform(-0.5, 0.5, (7, 3))))
    phonon.run_qpoints(q_points)
    restored.run_qpoints(q_points)
    original_freqs = phonon.get_qpoints_dict()["frequencies"]
    restored_freqs = restored.get_qpoints_dict()["frequencies"]
    np.testing.assert_array_equal(restored_freqs, original_freqs)


@pytest.mark.parametrize(
    ("method", "section"),
    [
        ("run_qpoints", "band_path"),
        ("run_mesh", "mesh"),
        ("run_total_dos", "dos"),
        ("run_thermal_properties", "thermal_properties"),
    ],
)
def test_harmonic_analysis_failures_are_independent(
    cu_atoms: Atoms, monkeypatch: pytest.MonkeyPatch, method: str, section: str
) -> None:
    """An analysis failure retains FC2 and every independent successful analysis."""
    phonon = emt_phonopy(cu_atoms)

    def fail(*_args: object, **_kwargs: object) -> None:
        """Inject a failure in one analysis only."""
        raise RuntimeError(f"failed {section}")

    monkeypatch.setattr(phonon, method, fail)
    data = harmonic.harmonic_phonon_data(phonon, mesh=(2, 2, 2))
    assert set(data["errors"]) == {section}
    assert data["errors"][section]["message"] == f"RuntimeError: failed {section}"
    assert "Traceback" in data["errors"][section]["traceback"]
    assert "fc2" in data
    sections = {"band_path", "mesh", "dos", "thermal_properties"}
    absent = {section, "dos", "thermal_properties"} if section == "mesh" else {section}
    assert sections & data.keys() == sections - absent


def test_seekpath_band_path_transfers_q_points_to_phonopy_basis(
    cu_atoms: Atoms, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Path q-points land on the intended Cartesian k even when seekpath re-bases."""
    import seekpath

    pristine = emt_phonopy(cu_atoms)
    assert len(harmonic.seekpath_band_path(pristine)["explicit_segments"]) == 6

    # a 0.3 % xy shear breaks FCC down to C2/m: seekpath's standardized primitive is
    # then a different basis from phonopy's, so the naive fractional transfer would
    # sample the wrong k-points (several THz off), while the Cartesian round trip
    # stays within the strain-induced shift of the pristine cell's frequencies
    sheared_atoms = cu_atoms.copy()
    shear = np.eye(3)
    shear[0, 1] = 0.003
    sheared_atoms.set_cell(np.asarray(cu_atoms.cell) @ shear, scale_atoms=True)
    sheared = emt_phonopy(sheared_atoms)
    path = harmonic.seekpath_band_path(sheared)
    assert path["spacegroup_international"] == "C2/m"
    sheared.run_qpoints(path["explicit_kpoints_rel"])
    sheared_freqs = sheared.get_qpoints_dict()["frequencies"]
    k_cart = path["explicit_kpoints_rel"] @ np.linalg.inv(sheared.primitive.cell).T
    pristine.run_qpoints(k_cart @ np.asarray(pristine.primitive.cell).T)
    pristine_freqs = pristine.get_qpoints_dict()["frequencies"]
    np.testing.assert_allclose(sheared_freqs, pristine_freqs, rtol=0, atol=0.1)
    naive_q = seekpath.get_explicit_k_path(
        sheared.primitive.totuple(),
        reference_distance=harmonic.BAND_PATH_REFERENCE_DISTANCE,
    )["explicit_kpoints_rel"]
    sheared.run_qpoints(naive_q)
    assert np.abs(sheared.get_qpoints_dict()["frequencies"] - pristine_freqs).max() > 1

    # a seekpath primitive that is not the same lattice at all still aborts
    real_get_path = seekpath.get_explicit_k_path

    def stretched_get_path(*args: object, **kwargs: object) -> dict[str, object]:
        path = dict(real_get_path(*args, **kwargs))
        path["primitive_lattice"] = np.asarray(path["primitive_lattice"]) * 1.01
        return path

    monkeypatch.setattr(seekpath, "get_explicit_k_path", stretched_get_path)
    with pytest.raises(ValueError, match="not a re-based phonopy primitive"):
        harmonic.seekpath_band_path(pristine)


def test_harmonic_eigenvectors_are_dynamical_matrix_eigenvectors() -> None:
    """Stored [band][atom][xyz] eigenvectors solve D e = w^2 e for a 2-atom cell."""
    phonon = emt_phonopy(bulk("CuAu", "cesiumchloride", a=3.0))
    band_path = harmonic.harmonic_phonon_data(phonon, mesh=(2, 2, 2))["band_path"]
    n_atoms = len(phonon.primitive)
    assert n_atoms == 2
    # a transposed (wrong) layout would still pass the normalization check because
    # the eigenvector matrix is unitary, so verify the eigen-equation directly
    # (passes at only 2 of the 8 endpoints, the R points, for a transposed layout)
    dynamical_matrix = phonon.dynamical_matrix
    assert dynamical_matrix is not None
    for q_idx, stored in zip(
        band_path["endpoint_indices"], band_path["endpoint_eigenvectors"], strict=True
    ):
        dynamical_matrix.run(band_path["q_points"][q_idx])
        dyn_mat = dynamical_matrix.dynamical_matrix
        assert dyn_mat is not None
        eig_vecs = (stored[..., 0] + 1j * stored[..., 1]).reshape(3 * n_atoms, -1)
        freqs = band_path["frequencies"][q_idx]
        eig_vals = np.sign(freqs) * (freqs / phonon.unit_conversion_factor) ** 2
        for band_idx, eig_vec in enumerate(eig_vecs):
            np.testing.assert_allclose(
                dyn_mat @ eig_vec, eig_vals[band_idx] * eig_vec, rtol=0, atol=1e-4
            )
    # at Gamma the acoustic displacement is uniform: |e_atom| scales with sqrt(mass)
    assert band_path["endpoint_indices"][0] == 0  # the path starts at Gamma
    gamma_acoustic = band_path["endpoint_eigenvectors"][0, :3]
    per_atom_norm = np.sqrt((gamma_acoustic**2).sum(axis=(2, 3)))  # (3 bands, 2 atoms)
    displacement = per_atom_norm / np.sqrt(np.asarray(phonon.primitive.masses))
    np.testing.assert_allclose(displacement[:, 1], displacement[:, 0], rtol=1e-3)


@pytest.mark.parametrize(
    ("gamma_q", "gamma_freqs", "off_gamma_min", "err_match"),
    [
        # phonopy drops f <= cutoff, so a real mode exactly at it is flagged
        ([0, 0, 0], [1e-6, -1e-6, 2e-6, 3, 3, 3], 1e-4, r"lowest 0\.0001 THz"),
        # any integer q-point is Gamma
        (
            [1, 0, 0],
            [0.5, 0.5, 0.5, 3, 3, 3],
            0.5,
            r"acoustic mode at 0\.5 THz exceeds",
        ),
        # a Gamma optical mode in (0, cutoff] is not one of the 3 acoustic ones
        (
            [0, 0, 0],
            [1e-6, -1e-6, 2e-6, 5e-5, 3, 3],
            0.5,
            r"1 non-acoustic .*5e-05 THz",
        ),
        # acoustic modes are the 3 smallest |f|, not the 3 most negative
        ([0, 0, 0], [-1e-6, 2e-6, 1e-6, -3, 3, 3], 0.5, "reached thermal curves"),
    ],
)
def test_harmonic_thermal_cutoff_guards(
    monkeypatch: pytest.MonkeyPatch,
    gamma_q: list[int],
    gamma_freqs: list[float],
    off_gamma_min: float,
    err_match: str,
) -> None:
    """Guards flag exactly the modes the cutoff drops besides the 3 Gamma acoustic."""
    atoms = PhonopyAtoms(symbols=["Cu"], cell=np.eye(3) * 3, scaled_positions=[[0] * 3])
    phonon = Phonopy(atoms, supercell_matrix=np.eye(3, dtype=int))
    mesh = {
        "qpoints": np.array([gamma_q, [0.5, 0, 0]]),
        "weights": np.array([1, 3]),
        "frequencies": np.array([gamma_freqs, [off_gamma_min, 1, 1, 3, 3, 3]]),
    }

    def reached(**_kwargs: object) -> None:
        raise RuntimeError("reached thermal curves")

    monkeypatch.setattr(phonon, "get_mesh_dict", lambda: mesh)
    monkeypatch.setattr(phonon, "run_thermal_properties", reached)
    with pytest.raises((ValueError, RuntimeError), match=err_match):
        harmonic.harmonic_thermal_data(phonon)
    del mesh["frequencies"]
    with pytest.raises(ValueError, match="iterative phonon mesh"):
        harmonic.harmonic_thermal_data(phonon)


def test_harmonic_thermal_properties_report_excluded_imaginary_modes() -> None:
    """Thermal curves report the q-point weighted imaginary modes they leave out."""
    cell = PhonopyAtoms(
        symbols=["Na", "Cl"],
        cell=np.eye(3) * 4.0,
        scaled_positions=[[0, 0, 0], [0.5, 0.5, 0.5]],
    )
    phonon = Phonopy(cell, supercell_matrix=[1, 1, 1], primitive_matrix="auto")
    rng = np.random.default_rng(seed=0)
    n_supercell = len(phonon.supercell)
    force_constants = rng.normal(scale=0.5, size=(n_supercell, n_supercell, 3, 3))
    # symmetric FC2 -> real eigenvalues, a mix of stable and imaginary branches
    phonon.force_constants = force_constants + force_constants.transpose(1, 0, 3, 2)
    # acoustic sum rule: the Gamma-centered mesh includes Gamma, whose guard needs it
    phonon.symmetrize_force_constants()
    data = harmonic.harmonic_phonon_data(phonon, mesh=(4, 4, 4))
    assert data["errors"] == {}
    thermal, mesh = data["thermal_properties"], data["mesh"]
    freqs, weights = np.asarray(mesh["frequencies"]), np.asarray(mesh["weights"])
    is_gamma = ~np.asarray(mesh["q_points"]).any(axis=1)
    assert is_gamma.sum() == 1  # Gamma-centered even mesh
    assert thermal["n_modes"] == 6 * 64
    # brute force: weighted modes at or below the cutoff, minus the Gamma acoustic ones
    n_excluded = int((weights[:, None] * (freqs <= 1e-4)).sum()) - 3
    assert 0 < thermal["n_modes_excluded"] == n_excluded < 6 * 64
    # an unweighted count over irreducible q-points gives a different number here
    assert int((freqs <= 1e-4).sum()) - 3 != n_excluded
    # without the count nothing marks this: Cv falls short of the classical limit
    # 3*N*k_B purely because the dropped modes never contribute
    classical_limit = 3 * len(phonon.primitive) * 8.314
    assert np.asarray(thermal["heat_capacity"])[-1] < classical_limit
