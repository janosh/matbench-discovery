"""Export per-material kappa-103 diagnostics for the /benchmarks/phonons page.

Writes site/src/figs/kappa-103-analysis.jsonl with, for every model with kappa_103
predictions:
- per-material SRME and scalar conductivity (vs the DFT reference values), driving a
  "kappa error vs kappa magnitude" scatter (colored by crystal system client-side)
- per-material failure flags (imaginary phonon modes, broken symmetry during
  relaxation, relaxation hit max steps, kappa below half the diffuson minimum), shown in
  the inspector scatter tooltips
- per-material diffuson minimum kappa (Agne et al. 2018) from each model's own
  phonon spectrum, shown as the kappa_ML / kappa_min ratio in tooltips
- phonon frequency spectrum comparison vs DFT: per-material Wasserstein-1 distances
  plus quantile-quantile parity pairs (ML and DFT q-meshes differ - full vs
  irreducible - so frequencies are compared as weighted distributions, not pointwise)
"""

# %%
from __future__ import annotations

from typing import TYPE_CHECKING, Any, Final

import numpy as np
import pandas as pd

from matbench_discovery import ROOT, payload_numerics, site_payloads
from matbench_discovery.cli import parse_cli_args, payload_target_models
from matbench_discovery.enums import DataFiles, Key, Model

if TYPE_CHECKING:
    from ase import Atoms

KAPPA_DECIMALS: Final = 4
FREQ_DECIMALS: Final = 2  # THz
# quantile levels for the plotted spectrum parity pairs (per material)
QQ_LEVELS: Final = np.linspace(0, 1, 17)
FAILURE_FLAG_COLS: Final = {
    "imag_modes": Key.has_imag_ph_modes,
    "broken_sym": "broken_symmetry",
    "max_steps": "reached_max_steps",
}


def first_scalar(value: object) -> float | None:
    """Return the first finite scalar rounded to the payload precision.

    Kappa arrays are per-temperature with 300K first; scalars pass through.
    """
    if value is None:
        return None
    arr = np.ravel(np.asarray(value, dtype=float))
    if arr.size == 0 or not np.isfinite(arr[0]):
        return None
    return round(float(arr[0]), KAPPA_DECIMALS)


def canonical_spacegroup_numbers(
    df_reference: pd.DataFrame, material_ids: list[str]
) -> list[int]:
    """Return validated canonical space groups aligned with material IDs."""
    spacegroup_numbers: list[int] = []
    for material_id in material_ids:
        value = df_reference.loc[material_id].get(Key.init_spg_num)
        try:
            numeric_value = float(value)
        except TypeError, ValueError:
            numeric_value = float("nan")
        if (
            isinstance(value, bool | np.bool_)
            or not np.isfinite(numeric_value)
            or not numeric_value.is_integer()
            or not 1 <= numeric_value <= 230
        ):
            raise ValueError(
                f"Invalid canonical space-group number for {material_id}: {value!r}"
            )
        spacegroup_numbers.append(int(numeric_value))
    return spacegroup_numbers


def row_flag(row: pd.Series, col: str) -> bool | None:
    """A boolean failure flag from a kappa prediction row, None if absent."""
    value = row.get(col)
    if value is None or pd.isna(value):
        return None
    return bool(value)


def q_point_weights(atoms: Atoms) -> np.ndarray:
    """Weights of a PhononDB cell's irreducible q-points. Their number grows when the
    cell loses symmetry.
    """
    from phono3py import Phono3py
    from phono3py.phonon.grid import get_ir_grid_points
    from phonopy.structure.atoms import PhonopyAtoms

    ph3 = Phono3py(
        PhonopyAtoms(atoms.symbols, cell=atoms.cell, positions=atoms.positions),
        supercell_matrix=np.eye(3, dtype=int),
        primitive_matrix="auto",
    )
    ph3.mesh_numbers = atoms.info["q_point_mesh"]
    if ph3.grid is None:
        raise ValueError("phono3py has no q-point grid")
    return get_ir_grid_points(ph3.grid)[1]


def model_payload(
    model: Model,
    input_path: str,
    df_ml: pd.DataFrame,
    df_dft: pd.DataFrame,
    material_ids: list[str],
    structures: dict[str, Atoms],
) -> dict[str, Any]:
    """Per-material diagnostics for one model, aligned to the DFT material order.

    structures maps material IDs to the unrelaxed PhononDB cells.
    """
    from matbench_discovery.metrics import phonons as phonon_metrics

    df_metrics = phonon_metrics.calc_kappa_metrics_per_material(df_ml.copy(), df_dft)
    rerun_spectra = phonon_metrics.load_rerun_spectra(model, df_ml)
    # Allegro and NequIP predictions record no symmetry, but their q-point weights show
    # whether the relaxed cell kept it
    broken_symmetry = df_metrics[phonon_metrics.BROKEN_SYMMETRY]
    unknown = broken_symmetry.isna() & df_metrics[Key.mode_weights].notna()
    for mat_id in df_metrics.index[unknown]:
        weights = df_metrics.loc[mat_id, Key.mode_weights]
        kept = np.array_equal(weights, q_point_weights(structures[mat_id]))
        # the score missed a break unless the material already got the worst one
        if not (kept or df_metrics.loc[mat_id, phonon_metrics.SRME_CENSORED]):
            raise ValueError(f"{model.label} {mat_id}: relaxation changed the symmetry")
        df_metrics.loc[mat_id, phonon_metrics.BROKEN_SYMMETRY] = not kept

    # per-material columns, all aligned to material_ids (None = missing/unusable).
    # dict order defines the payload key order
    payload_cols = (
        "kappa_ml",
        "kappa_min",
        "srme",
        "srme_censored",
        *FAILURE_FLAG_COLS,
        "below_floor",
        "freq_w1",
    )
    cols: dict[str, list[Any]] = {col: [] for col in payload_cols}
    qq_dft: list[float] = []
    qq_ml: list[float] = []
    w1_dists: list[float] = []

    for mat_id in material_ids:
        row_ml = df_metrics.loc[mat_id]
        row_dft = df_dft.loc[mat_id]
        kappa_ml = first_scalar(row_ml.get(Key.kappa_tot_avg))
        cols["kappa_ml"].append(kappa_ml)
        cols["srme"].append(first_scalar(row_ml.get(Key.srme)))
        cols["srme_censored"].append(row_flag(row_ml, phonon_metrics.SRME_CENSORED))
        for key, flag_col in FAILURE_FLAG_COLS.items():
            cols[key].append(row_flag(row_ml, flag_col))

        ml_freqs = phonon_metrics.phonon_spectrum_data(row_ml)
        dft_freqs = phonon_metrics.phonon_spectrum_data(row_dft)
        # diffuson floor from the model's own spectrum: a model that softens its
        # phonons also lowers its floor, so the flag isolates kappa errors beyond that
        atom_density = len(structures[mat_id]) / structures[mat_id].get_volume()
        kappa_min = (
            None
            if ml_freqs is None
            else first_scalar(
                phonon_metrics.diffuson_kappa_min(*ml_freqs, atom_density)
            )
        )
        cols["kappa_min"].append(kappa_min)
        cols["below_floor"].append(
            None
            if kappa_ml is None or kappa_min is None
            else kappa_ml < phonon_metrics.DIFFUSON_FLOOR_FRACTION * kappa_min
        )
        # exact Wasserstein-1 distance (THz) between the ML and DFT frequency
        # spectra as weighted distributions (meshes differ: full vs irreducible, so
        # frequencies can't be paired pointwise). Older ML files store phono3py's BZ
        # grid, whose duplicate zone-boundary points are slightly over-weighted under
        # the uniform-weight fallback -> ~0.02 THz noise floor that isn't model error;
        # current runs store each regular grid point once
        spectrum_row = rerun_spectra.get(mat_id, row_ml)
        ml_freqs = phonon_metrics.phonon_spectrum_data(spectrum_row)
        w1_dist = round(
            phonon_metrics.phonon_spectrum_w1(spectrum_row, row_dft), KAPPA_DECIMALS
        )
        w1_dists.append(w1_dist)
        # the mean counts materials that failed in both runs, but they have no spectrum
        cols["freq_w1"].append(None if ml_freqs is None else w1_dist)
        if ml_freqs is None or dft_freqs is None:
            continue
        ml_weights = phonon_metrics.mode_weights_for_freqs(*ml_freqs)
        dft_weights = phonon_metrics.mode_weights_for_freqs(*dft_freqs)
        for freqs, weights, qq_target in (
            (dft_freqs[0], dft_weights, qq_dft),
            (ml_freqs[0], ml_weights, qq_ml),
        ):
            quants = phonon_metrics.weighted_quantiles(
                freqs.ravel(), weights, QQ_LEVELS
            )
            qq_target.extend(round(float(val), FREQ_DECIMALS) for val in quants)

    identity = site_payloads.model_payload_identity(
        model, "kappa_predictions", input_path
    )
    if rerun_spectra:
        rerun = site_payloads.artifact_manifest(
            "harmonic_phonons", str(model.kappa_103_phonon_path)
        )
        identity["input_artifacts"].insert(0, rerun)  # manifests are sorted by role
    return {
        **identity,
        **cols,
        "freq_w1_mean": round(float(np.mean(w1_dists)), KAPPA_DECIMALS),
        "freq_pairs": {"dft": qq_dft, "ml": qq_ml},
    }


def main() -> int:
    """Build the kappa-103-analysis payload across all requested models."""
    cli_args = parse_cli_args()
    # validate --models/--full-roster before loading predictions, not at the write
    target_models = payload_target_models(cli_args)
    import ase.io

    from matbench_discovery.phonons import read_kappa_json

    df_dft = read_kappa_json(DataFiles.phonondb_pbe_103_kappa_no_nac.path)
    material_ids = [str(mat_id) for mat_id in df_dft.index]
    spg_nums = canonical_spacegroup_numbers(df_dft, material_ids)
    structures = {
        atoms.info["material_id"]: atoms
        for atoms in ase.io.iread(DataFiles.phonondb_pbe_103_structures.path)
    }

    models: list[dict[str, Any]] = []
    for model in cli_args.models:
        kappa_path = model.kappa_103_path
        if kappa_path is None:
            print(f"Skipping {model.label}: no kappa_103 predictions")
            continue
        df_ml = read_kappa_json(kappa_path)
        models.append(
            model_payload(model, kappa_path, df_ml, df_dft, material_ids, structures)
        )
        print(f"Processed {model.label}")

    if not models:
        print("No models with kappa_103 predictions found")
        if target_models is None:
            return 1

    from matbench_discovery.metrics.phonons import (
        DIFFUSON_FLOOR_FRACTION,
        KAPPA_ERROR_MAX,
        KAPPA_TEMPERATURE,
    )

    provenance = site_payloads.build_payload_provenance(
        generator=__file__,
        benchmark_inputs={
            "phonondb_pbe_103_kappa_no_nac": (
                DataFiles.phonondb_pbe_103_kappa_no_nac.path
            ),
            "phonondb_pbe_103_structures": DataFiles.phonondb_pbe_103_structures.path,
        },
        source_files={
            "kappa_metrics": f"{ROOT}/matbench_discovery/metrics/phonons.py",
            "payload_numerics": payload_numerics.__file__,
            "phonon_reader": f"{ROOT}/matbench_discovery/phonons/__init__.py",
            "phonon_schema": f"{ROOT}/matbench_discovery/phonons/schema.py",
            "thermal_conductivity": (
                f"{ROOT}/matbench_discovery/phonons/thermal_conductivity.py"
            ),
        },
        parameters={
            "failure_flags": dict(FAILURE_FLAG_COLS),
            "frequency_decimals": FREQ_DECIMALS,
            "kappa_error_max": KAPPA_ERROR_MAX,
            "diffuson_floor_fraction": DIFFUSON_FLOOR_FRACTION,
            "kappa_temperature": KAPPA_TEMPERATURE,
            "kappa_decimals": KAPPA_DECIMALS,
            "qq_levels": payload_numerics.round_list(QQ_LEVELS),
        },
        packages=("ase", "numpy", "pandas", "phono3py", "pymatviz", "scipy"),
    )
    payload = {
        **provenance,
        "material_ids": material_ids,
        "formulas": [str(df_dft.loc[mid].get("name", "")) for mid in material_ids],
        "spg_nums": spg_nums,
        "kappa_dft": [
            first_scalar(df_dft.loc[mid].get(Key.kappa_tot_avg)) for mid in material_ids
        ],
        "models": models,
    }
    site_payloads.write_site_payload(
        "kappa-103-analysis",
        payload,
        target_models=target_models,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
