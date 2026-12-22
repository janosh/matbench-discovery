"""Metrics for evaluating ML thermal conductivity against DFT references.

Included metrics:
- SRD (Symmetric Relative Difference): Relative difference between ML and DFT
  conductivities
- SRE (Symmetric Relative Error): Absolute value of SRD
- SRME (Symmetric Relative Mean Error): Microscopic, mode-resolved error that avoids
  cancellation between over- and underpredicted mode contributions.
- Failure rate across the PhononDB test set, and imaginary-mode rate over the
  materials with computed harmonic phonons.
- Spectrum W1: Wasserstein-1 distance between predicted and reference phonon spectra.
  Materials whose conductivity run gave no spectrum use the model's registered phonon
  rerun. Without one either, they count as if all frequencies were zero.

Adapted from https://github.com/MPA2suite/k_SRME/blob/6ff4c867/k_srme/benchmark.py,
published in https://arxiv.org/abs/2408.00755.
"""

import gzip
import json
from collections.abc import Mapping
from typing import Any

import numpy as np
import pandas as pd
from scipy.constants import hbar
from scipy.constants import k as k_boltzmann
from scipy.stats import wasserstein_distance

from matbench_discovery import artifact_name
from matbench_discovery.cost import with_cost_block
from matbench_discovery.enums import DataFiles, Key, Model
from matbench_discovery.model_yaml import (
    file_ref_name,
    make_file_ref,
    merge_file_ref,
    update_yaml_file,
)

KAPPA_ERROR_MAX = 2.0
SRME_CENSORED = "srme_censored"
BROKEN_SYMMETRY = "broken_symmetry"
# A predicted kappa below DIFFUSON_FLOOR_FRACTION x the material's diffuson minimum
# (diffuson_kappa_min) is flagged as physically implausible. Such values most likely
# come from broken force-constant fits (e.g. overestimated third-order constants or
# near-unstable soft modes), not physics. The flag is diagnostic only and does not
# change any score.
# Why a per-material diffuson floor:
# 1. Validity of the phonon Boltzmann transport equation (BTE). Kinetic theory gives
#    kappa = C v L / 3. Once the mean free path L drops to about one interatomic
#    spacing (the Ioffe-Regel limit), phonons are no longer well-defined
#    quasiparticles and the perturbative three-phonon BTE that produced the number
#    no longer applies. The Wigner coherence term relaxes this only partly.
# 2. The amorphous limit. A crystal should not conduct heat worse than its glass,
#    where vibrations carry heat by diffusive hopping between neighboring atoms
#    (diffusons). Agne et al. (Energy Environ. Sci. 11, 609, 2018) model each mode
#    as a random walk with diffusivity D_i = a^2 omega_i / (3 pi), a = n^(-1/3) the
#    mean interatomic spacing, so kappa_min = (1/V) sum_i C_i D_i. This matches
#    measured glass and disordered-crystal conductivities better than the older
#    Cahill-Watson-Pohl estimate, which it undercuts by ~37%.
# 3. Per material, not fixed. The minimum spans 0.11-1.22 W/mK across kappa-103
#    (soft heavy-atom RbI to stiff light BeO), so a single fixed floor misses gross
#    underpredictions for stiff compounds. Every PhononDB-PBE reference in
#    kappa-103 sits at least 2x above its own DFT diffuson minimum.
# 4. The 0.5 tolerance. The floor is evaluated on the model's own phonon spectrum,
#    so a model that softens the spectrum also lowers its floor. Real low-kappa
#    crystals can approach but not drop far below the diffuson limit; the factor 2
#    margin keeps the flag to clear failures.
DIFFUSON_FLOOR_FRACTION = 0.5
KAPPA_TEMPERATURE = 300.0  # K, temperature of the kappa-103 conductivities


def diffuson_kappa_min(
    ph_freqs: np.ndarray,
    q_weights: np.ndarray | None,
    atom_density: float,
    temperature: float = KAPPA_TEMPERATURE,
) -> float:
    """Agne et al. (2018) diffuson minimum lattice thermal conductivity in W/mK.

    kappa_min = (1/V) sum_i C_i a^2 omega_i / (3 pi), with quantum mode heat
    capacities C_i, a = n^(-1/3) the mean interatomic spacing and the sum over the
    modes of one primitive cell, averaged over the q-point mesh. Imaginary and zero
    modes carry no heat.

    Args:
        ph_freqs: (n_qpoints, 3 * n_atoms) phonon frequencies (THz) of the primitive
            cell.
        q_weights: q-point weights (irreducible mesh), or None for a uniform mesh.
        atom_density: atoms per cubic angstrom (Å⁻³) of the crystal.
        temperature: temperature (K) for the mode heat capacities.

    Returns:
        float: diffuson minimum kappa (W/mK).

    Raises:
        ValueError: If frequencies are not a 2D array with a multiple of 3 modes, or
            atom_density is not positive.
    """
    freqs = np.asarray(ph_freqs, dtype=float)
    if freqs.ndim != 2 or freqs.shape[1] == 0 or freqs.shape[1] % 3:
        raise ValueError(f"expected (n_qpoints, 3 * n_atoms) freqs, got {freqs.shape}")
    if not atom_density > 0:
        raise ValueError(f"atom_density must be positive, got {atom_density}")
    mode_weights = mode_weights_for_freqs(freqs, q_weights)
    if mode_weights is None:
        mode_weights = np.ones(freqs.size)
    mode_weights = mode_weights.reshape(freqs.shape)
    mode_weights /= mode_weights[:, 0].sum()  # normalize over q-points
    omega = 2 * np.pi * 1e12 * np.clip(freqs, 0, None)  # rad/s
    x_val = hbar * omega / (k_boltzmann * temperature)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        heat_cap = k_boltzmann * x_val**2 * np.exp(x_val) / np.expm1(x_val) ** 2
    heat_cap = np.where(x_val > 1e-8, np.nan_to_num(heat_cap), k_boltzmann)
    heat_cap[omega == 0] = 0  # acoustic modes at Gamma and imaginary modes
    density_m3 = atom_density * 1e30
    spacing = density_m3 ** (-1 / 3)
    cell_volume = (freqs.shape[1] // 3) / density_m3
    per_cell = np.sum(mode_weights * heat_cap * omega) * spacing**2 / (3 * np.pi)
    return float(per_cell / cell_volume)


def _finite_array(value: object, *, nonnegative: bool = False) -> np.ndarray | None:
    """Return finite numeric data, or None for malformed values."""
    try:
        values = np.asarray(value, dtype=float)
    except TypeError, ValueError:
        return None
    if values.size == 0 or np.any(~np.isfinite(values)):
        return None
    if nonnegative and np.any(values < 0):
        return None
    return values


def _single_kappa(value: object) -> float | None:
    """Return one non-negative conductivity, or None for malformed values."""
    values = _finite_array(value, nonnegative=True)
    if values is None or values.size != 1:
        return None
    return float(values.ravel()[0])


def _symmetric_relative_difference(predicted: object, reference: object) -> float:
    """Return bounded SRD, assigning maximum error to invalid predictions."""
    if (true_value := _single_kappa(reference)) is None:
        raise ValueError(
            f"Reference kappa must be one finite non-negative value, got {reference!r}"
        )
    pred_value = _single_kappa(predicted)
    if pred_value is None:
        return -KAPPA_ERROR_MAX
    denominator = pred_value + true_value
    return (
        0.0
        if denominator == 0
        else KAPPA_ERROR_MAX * (pred_value - true_value) / denominator
    )


def calc_kappa_metrics_per_material(
    df_pred: pd.DataFrame,
    df_true: pd.DataFrame,
) -> pd.DataFrame:
    """Compute per-material thermal-conductivity metrics from two dataframes.

    Adds averaged conductivities and SRD/SRE/SRME metrics to raw ML predictions,
    handling array-valued columns such as tensors and mode-resolved properties.

    Args:
        df_pred: ML predictions with conductivity tensors, mode-resolved properties,
            and structural information.
        df_true: DFT references with the same structure as df_pred.

    Returns:
        df_pred with added benchmark columns:
        - SRD: Symmetric Relative Difference between ML and DFT conductivities, -2 for
          the materials whose SRME is censored
        - SRE: Absolute value of SRD
        - SRME, srme_censored, broken_symmetry: See calc_kappa_srme_per_material
        - DFT_kappa_tot_avg: Reference DFT conductivity values
    """
    df_pred = df_pred.copy()
    df_pred[Key.kappa_tot_avg] = df_pred[Key.kappa_tot_rta].map(calc_kappa_avg)
    if Key.ph_freqs in df_pred:
        df_pred[Key.ph_freqs] = [
            drop_repeated_q_points(row, df_true.loc[mat_id])
            for mat_id, row in df_pred.iterrows()
        ]

    true_kappa = df_true.loc[df_pred.index, Key.kappa_tot_avg]
    df_pred[Key.srd] = list(
        map(
            _symmetric_relative_difference,
            df_pred[Key.kappa_tot_avg],
            true_kappa,
            strict=True,
        )
    )
    df_srme = calc_kappa_srme_per_material(df_pred, df_true)
    df_pred[df_srme.columns] = df_srme
    # Some files store a conductivity for materials whose predicted phonons are
    # unphysical. All three metrics treat these like a failed calculation.
    df_pred.loc[df_srme[SRME_CENSORED], Key.srd] = -KAPPA_ERROR_MAX
    df_pred[Key.sre] = df_pred[Key.srd].abs()
    df_pred[Key.true_kappa_tot_avg] = true_kappa

    return df_pred


def calc_kappa_metrics(
    df_predictions: pd.DataFrame, rerun_spectra: Mapping[str, pd.Series] | None = None
) -> dict[str, float]:
    """Evaluate complete PhononDB predictions and return aggregate metrics.

    rerun_spectra (see load_rerun_spectra) only affects the spectrum W1. Conductivity
    metrics count these materials as failed.
    """
    from matbench_discovery.phonons import read_kappa_json

    df_reference = read_kappa_json(DataFiles.phonondb_pbe_103_kappa_no_nac.path)
    if not df_predictions.index.is_unique:
        raise ValueError("Cannot evaluate kappa predictions: duplicate material IDs")
    if set(df_predictions.index) != set(df_reference.index):
        raise ValueError("Cannot evaluate kappa predictions: reference IDs differ")
    df_metrics = calc_kappa_metrics_per_material(
        df_predictions.loc[df_reference.index], df_reference
    )
    # a missing column raises; materials without a flag (failed before the harmonic
    # step) are left out of the rate and counted in failure_rate instead
    imag_mode_flags = df_metrics[Key.has_imag_ph_modes].dropna()
    if imag_mode_flags.empty:
        raise ValueError(
            "Cannot evaluate kappa predictions: "
            "no material has a has_imag_ph_modes flag"
        )
    for material_id, row in df_metrics.iterrows():
        if not pd.isna(row[Key.has_imag_ph_modes]):
            # the harmonic step ran, so its frequencies may be NaN but not absent
            if np.ndim(row.get(Key.ph_freqs)) != 2:
                raise ValueError(f"{material_id}: missing ph_freqs of computed phonons")
        # a conductivity proves the harmonic step ran
        elif (
            _single_kappa(row[Key.kappa_tot_avg]) is not None
            or _finite_array(row.get(Key.ph_freqs)) is not None
        ):
            raise ValueError(
                f"{material_id}: missing has_imag_ph_modes for computed phonons"
            )
    # 0/1 floats and ints pass
    if not (is_bool := imag_mode_flags.isin([True, False])).all():
        raise ValueError(
            "Cannot evaluate kappa predictions: non-boolean has_imag_ph_modes "
            f"{sorted(map(repr, set(imag_mode_flags[~is_bool])))}"
        )
    imaginary_mode_rate = float(imag_mode_flags.eq(other=True).mean())
    spectra = rerun_spectra or {}
    spectrum_w1_values = [
        round(phonon_spectrum_w1(spectra.get(mat_id, row), df_reference.loc[mat_id]), 4)
        for mat_id, row in df_metrics.iterrows()
    ]
    metrics = {
        "srme": float(df_metrics[Key.srme].mean()),
        "sre": float(df_metrics[Key.sre].mean()),
        "srd": float(df_metrics[Key.srd].mean()),
        "failure_rate": float(df_metrics[SRME_CENSORED].mean()),
        "imaginary_mode_rate": imaginary_mode_rate,
        "spectrum_w1": float(np.mean(spectrum_w1_values)),
    }
    bounds = {
        "srme": (0, KAPPA_ERROR_MAX),
        "sre": (0, KAPPA_ERROR_MAX),
        "srd": (-KAPPA_ERROR_MAX, KAPPA_ERROR_MAX),
        "failure_rate": (0, 1),
        "imaginary_mode_rate": (0, 1),
        "spectrum_w1": (0, np.inf),
    }
    for key, (lower, upper) in bounds.items():
        value = metrics[key]
        if not np.isfinite(value) or not lower <= value <= upper:
            raise ValueError(f"Invalid aggregate kappa metrics: {metrics}")
    return metrics


def weighted_quantiles(
    values: np.ndarray, weights: np.ndarray | None, quantile_levels: np.ndarray
) -> np.ndarray:
    """Weighted quantiles of a 1D sample via the empirical inverse CDF.

    Uses numpy's ``method="inverted_cdf"`` definition: Q(u) is the smallest x with
    F(x) >= u. Integer weights are exactly equivalent to repeated samples, so spectra
    on weighted irreducible q-meshes (DFT) and expanded full meshes (ML) compare
    identically.

    Args:
        values: 1D sample values; NaNs are dropped with their weights.
        weights: Non-negative 1D weights matching values, or None for uniform weights.
        quantile_levels: Levels in [0, 1] at which to evaluate the inverse CDF.

    Returns:
        Quantile values, same length as quantile_levels.

    Raises:
        ValueError: If values is empty (or all-NaN), lengths mismatch, weights are
            non-finite/negative/zero-sum, or quantile levels are outside [0, 1].
    """
    values = np.ravel(np.asarray(values, dtype=float))
    if weights is not None:
        weights = np.ravel(np.asarray(weights, dtype=float))
        if len(values) != len(weights):
            raise ValueError(f"{len(values)=} != {len(weights)=}")
    finite_mask = np.isfinite(values)  # drops +-inf too, unlike np.nanquantile
    if not finite_mask.any():
        raise ValueError("no finite values to compute quantiles from")
    return np.quantile(
        values[finite_mask],
        np.ravel(np.asarray(quantile_levels, dtype=float)),
        weights=None if weights is None else weights[finite_mask],
        method="inverted_cdf",
    )


def drop_repeated_q_points(row: pd.Series, reference: pd.Series) -> object:
    """Phonon frequencies of a kappa row with every mesh point counted once.

    Older files store frequencies on phono3py's Brillouin-zone grid, which repeats each
    zone-boundary point for all its periodic images, up to 5% extra points. Which ones
    depends only on the mesh and the lattice type: face-centered cubic or hexagonal
    for every PhononDB material.
    """
    frequencies = row.get(Key.ph_freqs)
    if (spectrum := phonon_spectrum_data(row)) is None:
        return frequencies
    ph_freqs, q_weights = spectrum
    if q_weights is not None and len(ph_freqs) == len(q_weights):
        return frequencies  # irreducible mesh
    # from the reference since rows that failed after the harmonic step lack weights
    mesh = np.asarray(reference["q_mesh"], dtype=int)
    if len(ph_freqs) == (n_mesh := int(np.prod(mesh))):
        return frequencies
    from phono3py.phonon.grid import BZGrid

    is_hexagonal = 168 <= reference[Key.init_spg_num] <= 194
    lattice = (
        [[1, 0, 0], [-0.5, 3**0.5 / 2, 0], [0, 0, 1.6]]
        if is_hexagonal
        else [[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]
    )
    grid_map = BZGrid(mesh, lattice=lattice).gp_map  # start of each point's images
    if len(ph_freqs) != grid_map[-1]:
        raise ValueError(
            f"{row.name}: {len(ph_freqs)} q-points fit neither the {n_mesh}-point "
            f"mesh nor its zone-boundary grid of {grid_map[-1]}"
        )
    return ph_freqs[grid_map[:-1]]


def mode_weights_for_freqs(
    ph_freqs: np.ndarray, q_weights: np.ndarray | None
) -> np.ndarray | None:
    """Per-frequency weights for a (n_qpoints, n_modes) phonon frequency array.

    q-point weights apply when their length matches the q-point axis (irreducible mesh).
    Older files pair them with frequencies on the full mesh, whose points count equally:
    None is returned. The weights count the mesh points each stands for, so any other
    length mismatch is an error.
    """
    if q_weights is None:
        return None
    q_weights = np.ravel(np.asarray(q_weights, dtype=float))
    if len(q_weights) != len(ph_freqs):
        if len(ph_freqs) < q_weights.sum():
            raise ValueError(f"{len(q_weights)} weights for {len(ph_freqs)} q-points")
        return None
    return np.repeat(q_weights, ph_freqs.shape[1])


def phonon_spectrum_data(
    row: pd.Series,
) -> tuple[np.ndarray, np.ndarray | None] | None:
    """Return finite 2D phonon frequencies and optional q-point weights."""
    frequencies = _finite_array(row.get(Key.ph_freqs))
    if frequencies is None or frequencies.ndim != 2:
        return None
    q_weights = row.get("weights")
    if q_weights is None:
        q_weights = row.get(Key.mode_weights)
    q_weights = _finite_array(q_weights, nonnegative=True)
    if q_weights is not None and q_weights.sum() <= 0:
        q_weights = None
    return frequencies, q_weights


def load_rerun_spectra(
    model: Model, df_predictions: pd.DataFrame
) -> dict[str, pd.Series]:
    """Load spectra for materials without a usable one in the conductivity predictions
    from the model's harmonic sidecar, which leaves out materials that failed there too.
    """
    missing = {
        mat_id
        for mat_id, row in df_predictions.iterrows()
        if phonon_spectrum_data(row) is None
    }
    if not missing or (sidecar_path := model.kappa_103_phonon_path) is None:
        return {}
    with gzip.open(sidecar_path, mode="rt", encoding="utf-8") as file:
        meshes = {record[Key.mat_id]: record.get("mesh") for record in json.load(file)}
    return {
        mat_id: pd.Series(
            {Key.ph_freqs: mesh["frequencies"], "weights": mesh["weights"]}
        )
        for mat_id, mesh in meshes.items()
        if mat_id in missing and mesh
    }


def phonon_spectrum_w1(prediction: pd.Series, reference: pd.Series) -> float:
    """Return weighted Wasserstein-1 distance between two phonon spectra in THz.

    A prediction without a usable spectrum is a failure and scores like one with only
    zero frequencies, i.e. the reference's mean |frequency|. Leaving it out would reward
    models for failing on hard materials.
    """
    if (reference_data := phonon_spectrum_data(reference)) is None:
        raise ValueError(f"{reference.name}: reference has no usable phonon spectrum")
    prediction_data = phonon_spectrum_data(prediction) or (np.zeros((1, 1)), None)
    return float(
        wasserstein_distance(
            prediction_data[0].ravel(),
            reference_data[0].ravel(),
            mode_weights_for_freqs(*prediction_data),
            mode_weights_for_freqs(*reference_data),
        )
    )


def calc_kappa_avg(kappa: np.ndarray) -> np.ndarray | float:
    """Directionally average thermal conductivity from WTE-RTA outputs.

    Returns the trace average for tensors, i.e. the mean of diagonal components across
    the 3 spatial directions, as a scalar metric for comparing materials.

    Args:
        kappa: Thermal conductivity tensor of shape (..., 3, 3), a Voigt 6-vector
            [xx, yy, zz, yz, xz, xy] of shape (..., 6) as output by phono3py RTA, or
            pre-averaged directional conductivities of shape (..., 3).
            Earlier dimensions may encode temperatures or other parameters.

    Returns:
        Average conductivity: scalar for a single 3x3 tensor, array for multiple
        temperatures, or np.array([np.nan]) if kappa is missing.
    """
    kappa_arr = np.asarray(kappa, dtype=float)
    if kappa_arr.ndim == 0 and np.isnan(kappa_arr):
        return np.array([np.nan])  # missing after a failed calculation
    if kappa_arr.shape[-2:] == (3, 3):
        return np.trace(kappa_arr, axis1=-2, axis2=-1) / 3
    if kappa_arr.shape[-1:] == (6,):  # Voigt: diagonal components come first
        return kappa_arr[..., :3].mean(axis=-1)
    if kappa_arr.shape[-1:] == (3,):
        return kappa_arr.mean(axis=-1)
    raise ValueError(
        f"Expected kappa of shape (..., 3, 3), (..., 6) or (..., 3), got {kappa_arr!r}"
    )


def _mode_kappa_values(kappas: pd.Series) -> np.ndarray | None:
    """Return finite mode conductivities from the best available representation."""
    for mode_key in (Key.mode_kappa_tot_avg, Key.mode_kappa_tot_rta):
        if mode_key not in kappas.index:
            continue
        mode_kappa = kappas[mode_key]
        if mode_key == Key.mode_kappa_tot_rta:
            mode_kappa = calc_kappa_avg(mode_kappa)
        if (mode_values := _finite_array(mode_kappa)) is not None:
            return mode_values
    return None


def _reference_modes(kappas_true: pd.Series) -> np.ndarray:
    """Return the reference's mode conductivities, failing hard if malformed."""
    if (mode_kappa := _mode_kappa_values(kappas_true)) is None:
        raise ValueError("Reference mode conductivities are missing or invalid")
    return mode_kappa


def broke_symmetry(row_pred: pd.Series, row_true: pd.Series) -> bool | None:
    """Whether relaxation changed a material's space group, by the prediction's own
    broken_symmetry flag or its space-group numbers (the reference's initial one if it
    has none). None if the prediction has neither.
    """
    flag, final_spg, initial_spg = map(
        row_pred.get, (BROKEN_SYMMETRY, Key.final_spg_num, Key.init_spg_num)
    )
    if pd.isna(initial_spg):
        initial_spg = row_true.get(Key.init_spg_num)
    if not pd.isna(flag) and flag not in (True, False):  # noqa: PLR6201 (unhashable flags)
        raise ValueError(f"{row_pred.name}: non-boolean {BROKEN_SYMMETRY} {flag!r}")
    for spg in (initial_spg, final_spg):
        if not pd.isna(spg) and spg not in range(1, 231):
            raise ValueError(f"{row_pred.name}: invalid space group {spg!r}")
    known = [] if pd.isna(flag) else [bool(flag)]
    if not (pd.isna(final_spg) or pd.isna(initial_spg)):
        known.append(bool(final_spg != initial_spg))
    return any(known) if known else None


def calc_kappa_srme_per_material(
    df_pred: pd.DataFrame, df_true: pd.DataFrame
) -> pd.DataFrame:
    """Calculate Symmetric Relative Mean Error (SRME) for each material.

    SRME measures total thermal-conductivity accuracy and individual phonon-mode
    contributions. Like SRD, it is symmetric between over- and underprediction, and it
    averages errors over all modes weighted by their contributions.

    Edge cases (censored to 2.0):
    - materials with imaginary frequencies (unphysical predictions)
    - materials where symmetry is broken during relaxation
    - failed calculations, i.e. no finite non-negative conductivity

    Args:
        df_pred: ML predictions with mode-resolved properties.
        df_true: DFT references with mode-resolved properties.

    Returns:
        Per-material columns:
        - SRME: Between 0 (perfect agreement in total and mode-resolved kappa) and 2
          (complete disagreement or censored)
        - srme_censored: Whether the SRME was censored
        - broken_symmetry: Whether relaxation changed the space group, None if unknown

    Raises:
        ValueError: If the reference modes or a symmetry flag are invalid, or a material
            has a conductivity but no mode-resolved data to score it.
    """
    rows: list[tuple[float, bool, bool | None]] = []
    for row_idx, row_pred in df_pred.iterrows():
        row_true = df_true.loc[row_idx]

        # validate the reference modes even for predictions not scored against them
        _reference_modes(row_true)
        broken_symmetry = broke_symmetry(row_pred, row_true)
        # bool(...) not `is True`: a column with missing values deserializes as
        # float (1.0/NaN), which an identity check would silently score leniently
        has_imag_modes = row_pred.get(Key.has_imag_ph_modes)
        censored = (
            (not pd.isna(has_imag_modes) and bool(has_imag_modes))
            or bool(broken_symmetry)
            or _finite_array(row_pred.get(Key.kappa_tot_avg), nonnegative=True) is None
        )
        srme = (
            KAPPA_ERROR_MAX if censored else calc_kappa_srme(row_pred, row_true).item()
        )
        rows.append((srme, censored, broken_symmetry))

    columns = [Key.srme, SRME_CENSORED, BROKEN_SYMMETRY]
    return pd.DataFrame(rows, index=df_pred.index, columns=columns)


def calc_kappa_srme(
    kappas_pred: pd.Series,
    kappas_true: pd.Series,
) -> np.ndarray:
    """Calculate Symmetric Relative Mean Error (SRME) for one material.

        SRME = 2 * (sum|κ_pred,i - κ_true,i| * w_i) / (κ_pred,tot + κ_true,tot)

    where:
    - κ_pred,i and κ_true,i are mode-resolved conductivities for mode i
    - w_i are the mode weights
    - κ_pred,tot and κ_true,tot are total conductivities

    Steps:
    1. Compute mode-resolved average conductivities if not precomputed
    2. Compute weighted mean absolute error over all modes
    3. Normalize by total-conductivity sum, making the metric symmetric and relative

    Args:
        kappas_pred: ML predictions including:
            - kappa_tot_avg: Average total conductivity
            - mode_kappa_tot: Mode-resolved conductivities
            - mode_weights: Mode weights for averaging
        kappas_true: DFT references with the same structure

    Returns:
        SRME values per temperature, each between 0 and 2:
        - 0 indicates perfect agreement in both total κ and mode-resolved properties
        - 2 indicates complete disagreement
        NaN if the calculation failed, i.e. gave no finite non-negative total.

    Raises:
        ValueError: If the reference is invalid or the prediction has a total but no
            mode-resolved data that add up to it.
    """
    true_totals = _finite_array(kappas_true[Key.kappa_tot_avg], nonnegative=True)
    if true_totals is None:
        raise ValueError("Reference kappa totals must be finite and non-negative")
    true_totals = np.atleast_1d(true_totals)
    true_modes = _reference_modes(kappas_true)
    pred_totals = _finite_array(kappas_pred.get(Key.kappa_tot_avg), nonnegative=True)
    if pred_totals is None:
        return np.full(true_totals.shape, np.nan)
    pred_totals = np.atleast_1d(pred_totals)

    material_id = kappas_pred.name
    pred_modes = _mode_kappa_values(kappas_pred)
    if pred_modes is None:
        raise ValueError(
            f"{material_id}: has a conductivity but no finite {Key.mode_kappa_tot_avg} "
            f"or {Key.mode_kappa_tot_rta}"
        )
    for name, pred_shape, true_shape in (
        ("temperatures", pred_totals.shape, true_totals.shape),
        ("(temperatures, q-points, bands)", pred_modes.shape, true_modes.shape),
    ):
        if pred_shape != true_shape:
            raise ValueError(
                f"{material_id}: {name} {pred_shape} differ from the reference's "
                f"{true_shape}"
            )
    mode_weights = _finite_array(kappas_pred.get(Key.mode_weights), nonnegative=True)
    if mode_weights is None or (weight_sum := mode_weights.sum()) == 0:
        raise ValueError(f"{material_id}: {Key.mode_weights} are missing or invalid")
    mode_axes = tuple(range(1, pred_modes.ndim))
    # wrong weights would shrink the error. Largest mismatch in published files: 2e-8
    for modes, totals in ((pred_modes, pred_totals), (true_modes, true_totals)):
        mode_sum = modes.sum(axis=mode_axes) / weight_sum
        if not np.allclose(mode_sum, totals, rtol=1e-3):
            raise ValueError(
                f"{material_id}: mode conductivities divided by the sum of "
                f"{Key.mode_weights} give {mode_sum}, not the total {totals}"
            )

    # calculating microscopic error for all temperatures
    microscopic_error = np.abs(pred_modes - true_modes).sum(axis=mode_axes) / weight_sum
    denominator = pred_totals + true_totals
    with np.errstate(divide="ignore", invalid="ignore"):
        scores = np.where(
            denominator == 0, 0, KAPPA_ERROR_MAX * microscopic_error / denominator
        )
    # round-off puts a zero prediction up to 1e-10 above the maximum
    return np.minimum(scores, KAPPA_ERROR_MAX)


def write_metrics_to_yaml(
    model: Model,
    metrics: dict[str, float],
    pred_file_path: str,
    *,
    run_metadata: Mapping[str, object] | None = None,
    force_file_path: str | None = None,
    phonon_file_path: str | None = None,
    run_info_path: str | None = None,
    replace_pred_file: bool = False,
    replace_author_reported: bool = False,
) -> dict[str, Any]:
    """Write kappa metrics to a model YAML file's phonons section and return the
    written metrics.phonons.kappa_103 section. The conductivity run's cost block
    (cost.with_cost_block on run_metadata) is left untouched by a metric recompute
    without run_metadata.

    Args:
        model: Model to write metrics for.
        metrics: Kappa metrics for this model.
        pred_file_path: Path to prediction file.
        run_metadata: Optional complete-run provenance, incl. cost and pred_file_url.
        force_file_path: Optional separate force-set artifact path.
        phonon_file_path: Optional harmonic phonon sidecar (band path, eigenvectors,
            DOS, thermal properties) artifact path. With replace_pred_file, it
            supersedes a ``harmonic`` subsection.
        run_info_path: Optional small manifest/provenance sidecar path.
        replace_pred_file: If True, replace pred_file and clear stale force/run_info
            URLs plus the old cost block. A pred_file_url supplied in run_metadata is
            retained. Default preserves existing metadata.
        replace_author_reported: Allow replacing an author_reported cost block.
    """
    pred_file_path = artifact_name(pred_file_path)

    def update_kappa_103(kappa_103: dict[str, Any]) -> dict[str, Any]:
        """Update metrics and provenance from the latest locked YAML section."""
        for yaml_key, metric_key in (
            ("κ_SRME", "srme"),
            ("κ_SRE", "sre"),
            ("κ_SRD", "srd"),
            ("κ_failure_rate", "failure_rate"),
            ("imaginary_mode_rate", "imaginary_mode_rate"),
            ("spectrum_w1", "spectrum_w1"),
        ):
            kappa_103[yaml_key] = round(metrics[metric_key], 4)

        existing_pred_file = kappa_103.get("pred_file")
        existing_pred_name = file_ref_name(existing_pred_file)
        run_pred_url = run_metadata.get("pred_file_url") if run_metadata else None
        pred_file_url = run_pred_url if isinstance(run_pred_url, str) else None
        if replace_pred_file or existing_pred_name is None or pred_file_url is not None:
            kappa_103["pred_file"] = merge_file_ref(
                existing_pred_file,
                pred_file_path,
                url=pred_file_url,
                replace=replace_pred_file,
            )
        for artifact_key, artifact_path in (
            ("force_file", force_file_path),
            ("phonon_file", phonon_file_path),
            ("run_info_file", run_info_path),
        ):
            if artifact_path is not None:
                relative_path = artifact_name(artifact_path)
                if (
                    replace_pred_file
                    or file_ref_name(kappa_103.get(artifact_key)) != relative_path
                ):
                    kappa_103[artifact_key] = make_file_ref(relative_path)
            elif replace_pred_file:
                kappa_103.pop(artifact_key, None)
        if replace_pred_file and phonon_file_path is not None:
            kappa_103.pop("harmonic", None)
        if run_metadata is None and not replace_pred_file:
            return kappa_103  # metric recompute: the cost block stays as it is
        return with_cost_block(
            kappa_103,
            run_metadata,
            after="run_info_file" if "run_info_file" in kappa_103 else "pred_file",
            same_artifact=not replace_pred_file,
            context=f"{model.name} metrics.phonons.kappa_103",
            replace_author_reported=replace_author_reported,
        )

    written = update_yaml_file(
        model.yaml_path, "metrics.phonons.kappa_103", update_kappa_103
    )
    return dict(written["metrics"]["phonons"]["kappa_103"])


def write_harmonic_to_yaml(
    model: Model,
    *,
    run_metadata: Mapping[str, object],
    phonon_file_path: str,
    run_info_path: str,
    force_file_path: str | None = None,
) -> dict[str, Any]:
    """Register a ``run_phonons.py --harmonic-only`` rerun's artifacts and cost under
    ``metrics.phonons.kappa_103.harmonic`` and return that subsection. The
    conductivity run is untouched except for its top-level phonon_file/force_file,
    which the schema forbids next to a harmonic subsection.
    """
    # every rerun is new content even at the same filenames: no old url/md5/cost
    harmonic = {
        key: make_file_ref(artifact_name(path))
        for key, path in (
            ("phonon_file", phonon_file_path),
            ("force_file", force_file_path),
            ("run_info_file", run_info_path),
        )
        if path is not None
    }

    def update_kappa_103(kappa_103: dict[str, Any]) -> dict[str, Any]:
        """Replace the harmonic subsection under update_yaml_file's lock."""
        if file_ref_name(kappa_103.get("pred_file")) is None:
            raise ValueError(f"{model.name} has no kappa_103.pred_file to supplement")
        kappa_103["harmonic"] = with_cost_block(
            harmonic,
            run_metadata,
            after="run_info_file",
            existing=kappa_103.get("harmonic") or {},
            same_artifact=False,
            context=f"{model.name} metrics.phonons.kappa_103.harmonic",
        )
        if "cost" not in kappa_103["harmonic"]:
            raise ValueError(
                f"{model.name} harmonic run records no cost: {run_metadata}"
            )
        kappa_103.pop("phonon_file", None)
        kappa_103.pop("force_file", None)
        return kappa_103

    written = update_yaml_file(
        model.yaml_path, "metrics.phonons.kappa_103", update_kappa_103
    )
    return dict(written["metrics"]["phonons"]["kappa_103"]["harmonic"])
