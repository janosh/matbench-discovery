"""WBM test set: summary and prediction loaders, plus conversions from WBM source
entries into benchmark reference data.
"""

import functools
from collections.abc import Sequence
from typing import Any

import pandas as pd
from tqdm import tqdm

from matbench_discovery.enums import DataFiles, Key, Model, TestSubset


@functools.cache
def wbm_elemental_ref_energies() -> dict[str, float]:
    """MP elemental reference energies (eV/atom) rounded to 4 decimals.

    The published WBM formation-energy calculation used 4 decimals:
    https://github.com/janosh/matbench-discovery/blob/a7f693d1/matbench_discovery/energy.py#L74-L77
    """
    # deferred: formation_energy downloads and parses the MP reference entries
    from matbench_discovery.formation_energy import mp_elemental_ref_energies

    return {
        element: round(energy, 4)
        for element, energy in mp_elemental_ref_energies.items()
    }


@functools.cache
def load_df_wbm() -> pd.DataFrame:
    """Load the WBM summary dataframe indexed by material ID (column kept too).

    Cached: every call returns the same object, so callers that add or modify
    columns should ``.copy()`` first or their changes leak into later callers.
    """
    # str() around Key.mat_id added for https://github.com/janosh/matbench-discovery/issues/81
    return pd.read_csv(DataFiles.wbm_summary.path).set_index(
        str(Key.mat_id), drop=False
    )


# formation-energy predictions further than this from DFT (eV/atom) are treated as
# unrealistic outliers and masked out of all downstream metrics
MAX_E_FORM_ERROR = 5.0


def mask_e_form_outliers(
    e_form_pred: pd.Series,
    e_form_dft: pd.Series,
    max_e_form_error: float = MAX_E_FORM_ERROR,
) -> pd.Series:
    """Mask (set NaN) formation-energy predictions more than max_e_form_error
    eV/atom from DFT. Pass unrounded energies: rounding first moves predictions
    across the threshold. Inputs pair by index label.

    Raises:
        ValueError: If max_e_form_error is negative or NaN (NaN would mask nothing).
    """
    if not max_e_form_error >= 0:  # also rejects NaN
        raise ValueError(f"{max_e_form_error=} must be nonnegative")
    return e_form_pred.mask(abs(e_form_pred - e_form_dft) > max_e_form_error)


def align_to_index(
    values: pd.Series,
    index: pd.Index,
    *,
    label: str,
    allow_missing: bool = False,
) -> pd.Series:
    """Reorder values to index by label. With allow_missing, index labels without a
    value become NaN (missing predictions).

    Raises:
        ValueError: If index or values have duplicate labels, values have labels
            outside index, or lack some of index's labels (unless
            allow_missing): pandas would silently drop or NaN-fill them.
    """
    for name, labels in (("reference", index), (label, values.index)):
        if not labels.is_unique:
            dupes = labels[labels.duplicated()].unique().tolist()
            raise ValueError(f"{name} has {len(dupes):,} duplicate labels: {dupes[:5]}")
    if values.index.equals(index):
        return values
    if len(unknown := values.index.difference(index)):
        raise ValueError(
            f"{label} has {len(unknown):,} labels not in the reference: "
            f"{unknown[:5].tolist()}"
        )
    if not allow_missing and len(missing := index.difference(values.index)):
        raise ValueError(
            f"{label} lacks {len(missing):,} reference labels: {missing[:5].tolist()}"
        )
    return values.reindex(index)


def load_wbm_preds(
    *,
    models: Sequence[str | Model] | None = None,
    pbar: bool = True,
    subset: pd.Index | Sequence[str] | TestSubset | None = None,
    max_e_form_error: float | None = MAX_E_FORM_ERROR,
) -> pd.DataFrame:
    """Load WBM summary dataframe with model predictions from disk.

    Args:
        models (Sequence[str | Model] | None, optional): Models to load, given as
            Model members, enum names, or canonical keys. Defaults to active models
            when None. Pass an empty sequence to load no model predictions.
        pbar (bool, optional): Whether to show progress bar. Defaults to True.
        subset (pd.Index | Sequence[str] | TestSubset | None, optional):
            Subset of material IDs to keep. Defaults to None (same as
            TestSubset.full_test_set), which loads all materials.
            TestSubset.uniq_protos drops WBM structures with matching prototype in MP
            training set and duplicate prototypes in WBM test set (keeping only the most
            stable structure per prototype). This increases the 'OOD-ness' of WBM.
        max_e_form_error (float, optional): Maximum absolute error between predicted
            and DFT formation energies before a prediction is filtered out as
            unrealistic. Doing this filtering is acceptable as it could also be done by
            a practitioner doing a prospective discovery effort. Predictions exceeding
            this threshold will be ignored in all downstream calculations of metrics.
            Defaults to 5 eV/atom.

    Raises:
        ValueError: On unknown model names, or a prediction file without ID or
            e_form_per_atom column, with duplicate IDs, or with IDs outside the WBM
            test set. WBM materials without a prediction are allowed and stay NaN.

    Returns:
        pd.DataFrame: WBM summary with prediction columns keyed by ``model_key``.
    """
    models_to_load = (
        Model.active() if models is None else tuple(map(Model.from_ref, models))
    )

    # fail before reading any file, not only once mask_e_form_outliers runs
    if max_e_form_error is not None and not max_e_form_error >= 0:
        raise ValueError(f"{max_e_form_error=} must be nonnegative")

    model_name = ""
    df_out = load_df_wbm().copy()

    try:
        prog_bar = tqdm(models_to_load, disable=not pbar, desc="Loading preds")
        for model in prog_bar:
            model_key, model_name = model.key, model.name
            prog_bar.set_postfix_str(model_name)

            pred_path = model.discovery_path
            df_preds = pd.read_csv(pred_path)
            if missing_cols := {str(Key.mat_id), str(Key.e_form_pred)} - set(df_preds):
                raise ValueError(
                    f"{pred_path} has no {sorted(missing_cols)} column(s), "
                    f"found {list(df_preds)}"
                )
            preds = align_to_index(
                df_preds.set_index(Key.mat_id)[Key.e_form_pred],
                df_out.index,
                label=pred_path,
                allow_missing=True,
            )
            if max_e_form_error is not None:
                n_preds = preds.notna().sum()
                preds = mask_e_form_outliers(
                    preds, df_out[Key.e_form_dft], max_e_form_error
                )
                if n_bad := n_preds - preds.notna().sum():
                    print(
                        f"{n_bad:,} of {n_preds:,} unrealistic preds for {model_name}"
                    )
            df_out[model_key] = preds
    except Exception as exc:
        exc.add_note(f"Failed to load {model_name=}")
        raise

    # isinstance guard: a pd.Index subset would make the == comparison elementwise.
    # TestSubset(str) also rejects unknown subset names instead of indexing by them.
    if isinstance(subset, str):
        if TestSubset(subset) == TestSubset.uniq_protos:
            df_out = df_out.query(Key.uniq_proto)
    elif subset is not None:
        df_out = df_out.loc[subset]

    return df_out


def mp2020_corrected(
    entries: Sequence[dict[str, Any]], *, verbose: bool = False
) -> pd.DataFrame:
    """Apply the current MP2020 corrections to ComputedStructureEntry dicts.

    Uses pymatgen's MaterialsProject2020Compatibility() defaults (strict_anions=
    "require_bound" since pymatgen#3803) with clean=True: corrections already stored
    on the entries are discarded.

    Args:
        entries (Sequence[dict[str, Any]]): ComputedStructureEntry dicts with
            entry_id, structure, parameters and uncorrected energy.
        verbose (bool): Whether to show a progress bar. Defaults to False.

    Returns:
        pd.DataFrame: Indexed by entry_id with columns composition (element amounts),
            uncorrected_energy (eV), correction_per_atom and energy_per_atom (eV/atom,
            corrected).

    Raises:
        ValueError: If any entry is incompatible with the MP2020 scheme.
    """
    # deferred: pymatgen is slow to import and only needed to build the test set
    from pymatgen.entries.compatibility import MaterialsProject2020Compatibility
    from pymatgen.entries.computed_entries import ComputedStructureEntry

    compatibility = MaterialsProject2020Compatibility()
    entry_ids: list[str | None] = []
    rows: list[dict[str, Any]] = []
    incompatible: list[str | None] = []
    for entry_dict in tqdm(entries, desc="MP2020 corrections", disable=not verbose):
        cse = ComputedStructureEntry.from_dict(entry_dict)
        if (processed := compatibility.process_entry(cse, clean=True)) is None:
            incompatible.append(cse.entry_id)
            continue
        entry_ids.append(cse.entry_id)
        rows.append(
            {
                "composition": processed.composition.as_dict(),
                "uncorrected_energy": processed.uncorrected_energy,
                "correction_per_atom": processed.correction_per_atom,
                "energy_per_atom": processed.energy_per_atom,
            }
        )
    if incompatible:
        raise ValueError(
            f"{len(incompatible):,} entries incompatible with MP2020, first 10: "
            f"{incompatible[:10]}"
        )
    return pd.DataFrame(rows, index=pd.Index(entry_ids, name=Key.mat_id))


def is_unique_wbm_prototype(
    summary: pd.DataFrame, mp_prototypes: pd.Series
) -> pd.Series:
    """Select the lowest original WBM hull distance per novel relaxed prototype.

    Raises:
        ValueError: If summary has duplicate IDs or rows without a prototype label.
    """
    prototype = Key.protostructure_spglib
    # identical duplicate labels skip reindex's check and re-pair rows by position
    if not summary.index.is_unique:
        duplicate_ids = summary.index[summary.index.duplicated()].unique().tolist()
        raise ValueError(f"summary index has duplicate IDs: {duplicate_ids[:10]}")
    # duplicated() and isin() treat NaN labels as equal: all but one unlabeled row
    # would count as duplicates of each other, and as known if MP has a NaN too
    if (unlabeled := summary[prototype].isna()).any():
        raise ValueError(
            f"{unlabeled.sum():,} summary rows have no {prototype} label: "
            f"{summary.index[unlabeled][:10].tolist()}"
        )
    ranked = summary.sort_values([prototype, Key.each_wbm])
    duplicate = ranked.duplicated(prototype).reindex(summary.index)
    return (~(summary[prototype].isin(mp_prototypes) | duplicate)).rename(
        Key.uniq_proto
    )
