"""Harmonic phonon data derived from second-order force constants.

The kappa pipeline only needs mesh frequencies, but the same FC2 also gives the full
harmonic picture: high-symmetry band path with eigenvectors, tetrahedron DOS on the
benchmark mesh, and thermal properties. The sidecar retains unrounded FC2 and its
defining cell data so new metrics can be evaluated offline.

Eigenvector layout follows phonopy's ``band.yaml``: mass-weighted dynamical-matrix
eigenvectors normalized to ``sum |e|^2 = 1``, as ``[re, im]`` pairs per atom and
Cartesian direction (the site animates them with matterviz ``PhononModeExplorer``).
They are stored only at segment endpoints, the labeled q-points the site animates
(``endpoint_indices`` into the path). For eigenvectors elsewhere, band tracking by
overlap or group velocities, rerun the path from FC2 with ``run_qpoints``, endpoints
included: eigenvector phases and bases of degenerate modes depend on the LAPACK
build, so only gauge-invariant quantities agree with the stored ones.
Every numeric field's unit is in the record's ``units`` (keyed by dotted path).

For a new metric, load a record from ``*-phonons.json.gz`` and reconstruct it with
``phonopy_from_harmonic_data(record)``. Evaluate the required q-points or mesh on that
object, then keep scoring functions in ``metrics/phonons.py``. Existing mesh spectra
already carry q-point multiplicities; band samples are not a Brillouin-zone measure.
Compare mesh q-points modulo reciprocal lattice vectors: phonopy may pick a different
representative for zone-boundary points between versions.
Use the FC2 input for precision-sensitive work, since displayed eigenvectors are
rounded. New derived properties belong in separate analysis functions, with their
own entry in ``errors``; they must never enter the conductivity ``errors`` list.
The run-info sidecar supplies the source, checkpoint, and package provenance.
"""

from __future__ import annotations

import traceback
from collections.abc import Callable, Mapping
from typing import TYPE_CHECKING, Any

import numpy as np

from matbench_discovery.phonons import IMAGINARY_FREQ_THRESHOLD

if TYPE_CHECKING:
    from collections.abc import Sequence

    from phono3py.api_phono3py import Phono3py
    from phonopy import Phonopy

HARMONIC_SCHEMA_VERSION = 4
# seekpath's default q-point spacing along the path in 1/A (2 pi convention): the FCC Cu
# GAMMA-X segment gets 69 points, in the range of phonopy's 51-point band.conf default
BAND_PATH_REFERENCE_DISTANCE = 0.025
# unit of every numeric field, keyed by dotted path; stored in each record
HARMONIC_UNITS = {
    "fc2.unitcell.cell": "Angstrom",
    "fc2.unitcell.masses": "amu",
    "fc2.unitcell.scaled_positions": "fractional",
    "fc2.unitcell.magnetic_moments": "Bohr magneton",  # null unless set
    "fc2.supercell_matrix": "dimensionless",
    "fc2.primitive_matrix": "dimensionless",
    "fc2.symprec": "Angstrom",
    "fc2.frequency_factor": "THz per sqrt(eV/Angstrom^2/amu)",
    "fc2.force_constants": "eV/Angstrom^2",
    # nac_params is null unless set (kappa-103 has no NAC)
    "fc2.nac_params.born": "e (Born effective charge)",
    "fc2.nac_params.dielectric": "dimensionless",
    "fc2.nac_params.factor": "eV*Angstrom/e^2",
    "primitive.lattice": "Angstrom",
    "primitive.masses": "amu",
    "primitive.frac_coords": "fractional",
    "band_path.segments.start_index": "band_path q-point index",
    "band_path.segments.end_index": "band_path q-point index (inclusive)",
    "band_path.q_points": "fractional (reciprocal primitive basis)",
    "band_path.distances": "1/Angstrom (including 2 pi)",
    "band_path.frequencies": "THz (negative: imaginary)",
    "band_path.endpoint_indices": "band_path q-point index",
    "band_path.endpoint_eigenvectors": "dimensionless (mass-weighted, sum |e|^2 = 1)",
    "mesh.numbers": "count",
    "mesh.q_points": "fractional (reciprocal primitive basis)",
    "mesh.weights": "count (q-point multiplicity)",
    "mesh.frequencies": "THz (negative: imaginary)",
    "dos.frequencies": "THz",
    "dos.densities": "states/THz per primitive cell (integrates to 3 n_atoms)",
    "thermal_properties.temperatures": "K",
    "thermal_properties.free_energy": "kJ/mol of primitive cells, incl. zero-point",
    "thermal_properties.entropy": "J/K/mol of primitive cells",
    "thermal_properties.heat_capacity": "J/K/mol of primitive cells",
    "thermal_properties.n_modes": "count (q-point weighted)",
    "thermal_properties.n_modes_excluded": "count (q-point weighted)",
    "thermal_properties.cutoff_frequency": "THz",
}
# changing the thermal grid or cutoff changes what sidecars mean: bump the schema
THERMAL_T_MIN, THERMAL_T_MAX, THERMAL_T_STEP = 0.0, 1000.0, 10.0
# THz, phono3py's default (which the kappa calculation uses too): modes at or below it
# are left out of the thermal curves. Over all 65 kappa-103 sidecars, Gamma acoustic
# noise reaches 2.2e-6 THz (46x below) and the lowest real off-Gamma mode 1.5e-3 THz
# (15x above). 0.01 THz would drop real soft branches (S(300 K) -1.2% for m3gnet RbI)
THERMAL_CUTOFF_FREQUENCY = 1e-4
# eigenvector components are rounded to this many decimals: matterviz re-normalizes
# within 1e-3 of |e|^2 = 1, and they compress better
EIGENVECTOR_DECIMALS = 5
# seekpath's standardized primitive must be the same lattice as phonopy's primitive
# (possibly re-oriented and re-based) for the path's q-points to transfer
LATTICE_ATOL = 1e-4


def seekpath_band_path(phonon: Phonopy) -> dict[str, Any]:
    """Sample the seekpath high-symmetry path of a phonopy primitive cell.

    seekpath standardizes the cell (its own orientation and primitive basis, which
    can differ from phonopy's even for undistorted PhononDB cells, e.g. by a 4-fold
    rotation for zincblende), so the path's fractional coordinates are mapped back
    through Cartesian space into phonopy's reciprocal primitive basis exactly like
    seekpath's own ``get_path_orig_cell``.

    Returns:
        seekpath's explicit-path result with ``explicit_kpoints_rel`` rewritten to
        fractional q-points in phonopy's reciprocal primitive basis, plus
        ``explicit_kpoints_linearcoord``, ``explicit_kpoints_labels`` and
        ``explicit_segments`` (half-open index pairs; connected segments share their
        endpoint).
    """
    import seekpath

    # reuse phonopy's own tolerance: at seekpath's stricter 1e-5 default a run
    # configured with a looser symprec can standardize to a different primitive cell,
    # which trips the unimodular basis-change guard below
    path = seekpath.get_explicit_k_path(
        phonon.primitive.totuple(),
        reference_distance=BAND_PATH_REFERENCE_DISTANCE,
        symprec=phonon.primitive_symmetry.tolerance,
    )
    own_lattice = np.asarray(phonon.primitive.cell)
    # Cartesian row vectors map standardized -> input orientation via `@ rotation`
    rotation = np.asarray(path["rotation_matrix"])
    # both cells describe the same lattice iff phonopy's basis vectors, rotated into the
    # standardized orientation, are unimodular integer combinations of seekpath's
    basis_change = own_lattice @ rotation.T @ np.linalg.inv(path["primitive_lattice"])
    integer_diff = np.abs(basis_change - np.round(basis_change)).max()
    if integer_diff > LATTICE_ATOL or round(abs(np.linalg.det(basis_change))) != 1:
        raise ValueError(
            "seekpath standardized primitive is not a re-based phonopy primitive "
            f"(basis change {basis_change.round(4).tolist()}); the band path "
            "q-coordinates would be mislabeled"
        )
    k_cartesian = (  # 1/A with 2 pi, in the input cell's orientation
        np.asarray(path["explicit_kpoints_rel"])
        @ path["reciprocal_primitive_lattice"]
        @ rotation
    )
    path["explicit_kpoints_rel"] = k_cartesian @ own_lattice.T / (2 * np.pi)
    return path


def phonopy_from_phono3py(ph3: Phono3py) -> Phonopy:
    """Build a Phonopy object sharing phono3py's cells, symmetry, and FC2."""
    from phonopy import Phonopy

    if ph3.fc2 is None:
        raise ValueError("phono3py has no fc2; run produce_fc2 before harmonic data")
    supercell_matrix = (
        ph3.phonon_supercell_matrix
        if ph3.phonon_supercell_matrix is not None
        else ph3.supercell_matrix
    )
    phonon = Phonopy(
        ph3.unitcell,
        supercell_matrix=supercell_matrix,
        primitive_matrix=ph3.primitive_matrix,
        symprec=ph3.symmetry.tolerance,
    )
    phonon.force_constants = ph3.fc2
    return phonon


def harmonic_band_data(phonon: Phonopy) -> dict[str, Any]:
    """Compute seekpath bands with mass-weighted eigenvectors at segment endpoints."""
    path = seekpath_band_path(phonon)
    labels = path["explicit_kpoints_labels"]
    # eigenvectors on the whole path, not just endpoints: phonopy's frequencies differ
    # by up to 5e-7 THz at Gamma between runs with and without them
    phonon.run_qpoints(path["explicit_kpoints_rel"], with_eigenvectors=True)
    q_dict = phonon.get_qpoints_dict()
    eigenvectors = q_dict["eigenvectors"]
    if eigenvectors is None:
        raise RuntimeError("phonopy q-point run lacks eigenvectors")

    # phonopy stores eigenvectors as (n_q, 3N, n_bands) with the column index = band and
    # the row index = 3 * atom + direction; reorder to (n_q, n_bands, N, 3) and split
    # complex values into [re, im] so the JSON matches band.yaml
    primitive = phonon.primitive
    n_atoms = len(primitive)
    n_q = len(labels)
    if eigenvectors.shape != (n_q, 3 * n_atoms, 3 * n_atoms):
        raise ValueError(
            f"eigenvector shape {eigenvectors.shape} does not match {n_q} q-points and "
            f"{n_atoms} primitive atoms"
        )
    by_band = eigenvectors.transpose(0, 2, 1).reshape(n_q, 3 * n_atoms, n_atoms, 3)
    eigenvector_array = np.stack((by_band.real, by_band.imag), axis=-1)
    norm_sq = np.sum(eigenvector_array**2, axis=(2, 3, 4))
    # rtol=0: allclose's default rtol=1e-5 against a desired value of 1 would loosen
    # this to 1e-5. Measured |norm^2 - 1| is 1.8e-15 (8x f64 eps) on fcc Cu/Al/Au, so
    # the 1e-8 absolute bound still clears real eigenvectors by ~6 orders of magnitude
    if not np.allclose(norm_sq, 1, atol=1e-8, rtol=0):
        raise RuntimeError(
            f"eigenvectors are not normalized: |e|^2 in "
            f"[{norm_sq.min():.6g}, {norm_sq.max():.6g}]"
        )

    # inclusive q-point index ranges with seekpath labels (GAMMA, X, SIGMA_0...)
    segments = [
        {
            "start_index": start,
            "end_index": end - 1,
            "start_label": labels[start],
            "end_label": labels[end - 1],
        }
        for start, end in path["explicit_segments"]
    ]
    endpoint_indices = sorted(
        {seg[key] for seg in segments for key in ("start_index", "end_index")}
    )
    return {
        "segments": segments,
        "q_points": np.asarray(path["explicit_kpoints_rel"]),
        # 1/A with 2 pi (seekpath convention; phonopy's band.yaml omits the 2 pi)
        "distances": np.asarray(path["explicit_kpoints_linearcoord"]),
        "frequencies": q_dict["frequencies"],
        "endpoint_indices": endpoint_indices,
        "endpoint_eigenvectors": np.round(
            eigenvector_array[endpoint_indices], EIGENVECTOR_DECIMALS
        ),
    }


def _mesh_arrays(phonon: Phonopy) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return q-points, multiplicities and frequencies of an evaluated mesh."""
    mesh = phonon.get_mesh_dict()
    if "frequencies" not in mesh:
        raise ValueError("An iterative phonon mesh does not store frequencies")
    return mesh["qpoints"], mesh["weights"], np.asarray(mesh["frequencies"])


def harmonic_thermal_data(phonon: Phonopy) -> dict[str, Any]:
    """Compute thermal curves on an already evaluated mesh, with the modes they omit.

    The cutoff stands in for dropping exactly the 3 Gamma acoustic modes, which phonopy
    has no option for. Both guards below make the two rules agree on every mesh.

    Raises:
        ValueError: If a Gamma acoustic mode lies above THERMAL_CUTOFF_FREQUENCY (the
            FC2 breaks the acoustic sum rule enough that the cutoff can't remove it),
            or a real non-acoustic mode lies in (0, cutoff] and would be dropped too.
    """
    q_points, weights, mesh_frequencies = _mesh_arrays(phonon)
    # any integer q-point is Gamma (stored meshes may use another representative)
    is_gamma = np.all(np.abs(q_points - np.round(q_points)) < 1e-8, axis=1)
    # positive modes the cutoff drops but phonopy's default 0 keeps; negative ones are
    # dropped either way
    dropped_by_cutoff = (mesh_frequencies > 0) & (
        mesh_frequencies <= THERMAL_CUTOFF_FREQUENCY
    )
    # Gamma acoustic modes the curves drop by design; ones below check_imaginary_freqs'
    # -0.01 THz threshold signal an instability and count as excluded instead
    n_gamma_acoustic = 0
    for row in np.flatnonzero(is_gamma):
        acoustic = np.argsort(np.abs(mesh_frequencies[row]))[:3]
        acoustic_freqs = mesh_frequencies[row, acoustic]
        # only positive ones leak: phonopy drops every mode at or below the cutoff
        if (max_acoustic := acoustic_freqs.max()) > THERMAL_CUTOFF_FREQUENCY:
            raise ValueError(
                f"Gamma acoustic mode at {max_acoustic:.3g} THz exceeds the "
                f"{THERMAL_CUTOFF_FREQUENCY} THz thermal cutoff (acoustic sum rule)"
            )
        dropped_by_cutoff[row, acoustic] = False
        n_gamma_acoustic += (
            weights[row] * (acoustic_freqs >= IMAGINARY_FREQ_THRESHOLD).sum()
        )
    if dropped_by_cutoff.any():
        raise ValueError(
            f"{dropped_by_cutoff.sum()} non-acoustic modes in "
            f"(0, {THERMAL_CUTOFF_FREQUENCY}] THz (lowest "
            f"{mesh_frequencies[dropped_by_cutoff].min():.3g} THz) would be dropped "
            "from the thermal curves with the Gamma acoustic modes"
        )
    # phonopy's default cutoff_frequency=0 keeps Gamma acoustic modes whenever their
    # numerical noise is positive (80% of stable kappa-103 materials), each adding
    # k_B [1 + ln(kT/hf)] of entropy: S(300 K) up to +0.89%, S(10 K) +16% median
    phonon.run_thermal_properties(
        t_min=THERMAL_T_MIN,
        t_max=THERMAL_T_MAX,
        t_step=THERMAL_T_STEP,
        cutoff_frequency=THERMAL_CUTOFF_FREQUENCY,
    )
    thermal = phonon.get_thermal_properties_dict()
    if (thermal_props := phonon.thermal_properties) is None:  # narrows the type
        raise RuntimeError("phonopy computed no thermal properties")
    # dropping imaginary modes leaves the curves of a dynamically unstable structure
    # covering only some of its modes (measured Cv(1000 K) = 17.7 vs the 49.9 J/K/mol
    # classical limit on a 2-atom cell with imaginary branches). phonopy's counts are
    # weighted by q-point multiplicity, so the ratio is the BZ share the curves miss.
    # n_modes_excluded > 0 matches check_imaginary_freqs on the sidecar's own mesh for
    # all 6693 kappa-103 records
    n_modes_excluded = (
        thermal_props.number_of_modes
        - thermal_props.number_of_integrated_modes
        - n_gamma_acoustic
    )

    return {
        # modes over the full q-point grid; excluded ones are every mode at or below
        # the cutoff (imaginary, near-zero) except the 3 Gamma acoustic per Gamma point
        # (unless those are below -0.01 THz).
        # Curves are per mole of primitive cells (phonopy's convention); below ~50 K
        # they are limited by the mesh density
        "n_modes": int(thermal_props.number_of_modes),
        "n_modes_excluded": int(n_modes_excluded),
        "cutoff_frequency": THERMAL_CUTOFF_FREQUENCY,  # THz
        "temperatures": thermal["temperatures"],  # K
        "free_energy": thermal["free_energy"],  # kJ/mol
        "entropy": thermal["entropy"],  # J/K/mol
        "heat_capacity": thermal["heat_capacity"],  # J/K/mol
    }


def phonopy_from_harmonic_data(data: Mapping[str, Any]) -> Phonopy:
    """Restore benchmark FC2 for new metrics without a calculator or force calls.

    The artifact stores unrounded compact force constants in eV/Å² (primitive-atom
    rows, from which phonopy builds dynamical matrices) and explicit cell bases,
    masses, symmetry tolerance, frequency conversion, and optional NAC parameters.
    No force-constant fitting or symmetrization is performed during reconstruction.
    """
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms

    if data["schema_version"] != HARMONIC_SCHEMA_VERSION:
        raise ValueError(f"Unsupported harmonic schema {data['schema_version']!r}")
    state = data["fc2"]
    phonon = Phonopy(
        PhonopyAtoms(**state["unitcell"]),
        supercell_matrix=state["supercell_matrix"],
        primitive_matrix=state["primitive_matrix"],
        symprec=state["symprec"],
    )
    phonon.unit_conversion_factor = state["frequency_factor"]
    phonon.force_constants = np.asarray(state["force_constants"], dtype=float)
    phonon.nac_params = state["nac_params"]
    return phonon


def harmonic_phonon_data(phonon: Phonopy, *, mesh: Sequence[int]) -> dict[str, Any]:
    """Save reusable benchmark FC2 and independently evaluate harmonic properties.

    Add new properties as ordinary analysis functions using the restored Phonopy
    object. Each analysis owns its errors; failed band paths cannot discard FC2,
    mesh spectra, DOS, or thermodynamics. Only mesh-dependent analyses stop when
    the mesh fails. The pipeline records these failures separately from kappa.
    """
    if phonon.force_constants is None or not np.isfinite(phonon.force_constants).all():
        raise ValueError("Harmonic data requires finite force constants")
    primitive, unitcell = phonon.primitive, phonon.unitcell
    force_constants = phonon.force_constants
    # full FC2 repeats the primitive rows under lattice translations (~1.4 GB/model)
    if force_constants.shape[0] == force_constants.shape[1]:
        force_constants = force_constants[primitive.p2s_map]
    data: dict[str, Any] = {
        "schema_version": HARMONIC_SCHEMA_VERSION,
        "units": HARMONIC_UNITS,
        "fc2": {
            "unitcell": {
                "cell": np.asarray(unitcell.cell),
                "symbols": list(unitcell.symbols),
                "masses": np.asarray(unitcell.masses),
                "scaled_positions": np.asarray(unitcell.scaled_positions),
                "magnetic_moments": unitcell.magnetic_moments,
            },
            "supercell_matrix": phonon.supercell_matrix,
            "primitive_matrix": phonon.primitive_matrix,
            "symprec": phonon.symmetry.tolerance,
            "frequency_factor": phonon.unit_conversion_factor,
            "force_constants": force_constants,
            "nac_params": phonon.nac_params,
        },
        "primitive": {
            "lattice": np.asarray(primitive.cell),
            "symbols": list(primitive.symbols),
            "masses": np.asarray(primitive.masses),
            "frac_coords": np.asarray(primitive.scaled_positions),
        },
        "errors": {},
    }

    def collect(name: str, calculate: Callable[[], dict[str, Any]]) -> None:
        """Retain independent analysis failures with their traceback for diagnosis."""
        try:
            data[name] = calculate()
        except Exception as exc:  # noqa: BLE001 - preserve other analyses and FC2
            data["errors"][name] = {
                "message": f"{type(exc).__name__}: {exc}",
                "traceback": traceback.format_exc(),
            }

    collect("band_path", lambda: harmonic_band_data(phonon))

    def mesh_data() -> dict[str, Any]:
        """Store q-points and their multiplicities together with mesh frequencies."""
        # Gamma-centered like phono3py's kappa grid (phonopy shifts even meshes)
        phonon.run_mesh(list(mesh), is_gamma_center=True)
        q_points, weights, frequencies = _mesh_arrays(phonon)
        return {
            "numbers": list(mesh),
            "q_points": q_points,
            "weights": weights,
            "frequencies": frequencies,
        }

    collect("mesh", mesh_data)
    if "mesh" not in data:
        return data

    def dos_data() -> dict[str, Any]:
        """Compute tetrahedron DOS in states per THz per primitive cell."""
        phonon.run_total_dos()
        dos = phonon.get_total_dos_dict()
        return {
            "frequencies": dos["frequency_points"],
            "densities": dos["total_dos"],
        }

    collect("dos", dos_data)
    collect("thermal_properties", lambda: harmonic_thermal_data(phonon))
    return data


def harmonic_data_from_phono3py(ph3: Phono3py) -> dict[str, Any]:
    """Harmonic phonon data for a phono3py object with FC2 on the benchmark mesh."""
    if ph3.mesh_numbers is None:
        raise ValueError("phono3py has no mesh_numbers for the DOS calculation")
    return harmonic_phonon_data(
        phonopy_from_phono3py(ph3),
        mesh=[int(count) for count in np.asarray(ph3.mesh_numbers).ravel()],
    )
