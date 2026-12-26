"""Build model-independent data-page payloads without rendering figures."""

from __future__ import annotations

import functools
from collections import Counter
from typing import TYPE_CHECKING, Any

import matterviz as mv
import moyopy
import numpy as np
import pandas as pd
from pymatgen.core import Composition

from matbench_discovery import payload_numerics
from matbench_discovery.enums import Key

if TYPE_CHECKING:
    from collections.abc import Mapping

    from pymatgen.analysis.phase_diagram import Entry

SERIES_COLORS = ("#636EFA", "#EF553B", "#00CC96")


def build_wbm_hull_dist_hist(each_true: pd.Series) -> dict[str, Any]:
    """Build the stable/unstable WBM hull-distance histogram payload."""
    mean, std = each_true.mean(), each_true.std()
    value_range = (mean - 2 * std, mean + 2 * std)
    counts, bins = np.histogram(each_true, bins=150, range=value_range)
    bins = bins[1:]  # remove left-most bin edge
    return {
        "bar_width": round(float(bins[1] - bins[0]), 6),
        "stable": {
            "x": payload_numerics.round_list(bins[bins < 0]),
            "y": counts[bins < 0].tolist(),
        },
        "unstable": {
            "x": payload_numerics.round_list(bins[bins >= 0]),
            "y": counts[bins >= 0].tolist(),
        },
        "mean": round(float(mean), 5),
        "std": round(float(std), 6),
    }


def build_wbm_e_form_hist(e_form_wbm: pd.Series) -> dict[str, Any]:
    """Build the WBM uncorrected formation-energy histogram payload."""
    counts, bins = np.histogram(e_form_wbm, bins=300, range=(-5.5, 5.5))
    return {
        "x": payload_numerics.round_list(bins[:-1]),
        "y": counts.tolist(),
        "bar_width": round(float(bins[1] - bins[0]), 6),
    }


def build_mp_elemental_ref_energies(
    elemental_ref_entries: Mapping[str, Entry],
) -> dict[str, Any]:
    """Build elemental reference energies ordered by atomic number."""
    entries = sorted(
        elemental_ref_entries.values(),
        key=lambda entry: entry.composition.elements[0].number,
    )
    return {
        "x": [float(entry.composition.elements[0].number) for entry in entries],
        "y": [round(float(entry.energy_per_atom), 2) for entry in entries],
    }


def build_spacegroup_sunburst(protostructures: pd.Series) -> dict[str, list[Any]]:
    """Build Plotly-compatible flat sunburst arrays of the space groups in
    protostructure labels, grouped by crystal system.
    """
    spacegroups = protostructures.str.split("_").str[2].astype(int)
    grouped_counts: dict[str, dict[int, int]] = {}
    for spg_num, count in sorted(Counter(spacegroups.tolist()).items()):
        crystal_system = moyopy.SpaceGroupType(spg_num).crystal_system.lower()
        grouped_counts.setdefault(crystal_system, {})[spg_num] = count

    # one (label, parent, value, id) node per crystal system, then per space group in it
    nodes: list[tuple[str, str, int, str]] = []
    for crystal_system, counts in sorted(grouped_counts.items()):
        nodes.append((crystal_system, "", sum(counts.values()), crystal_system))
        nodes += [
            (str(spg_num), crystal_system, count, f"{crystal_system}/{spg_num}")
            for spg_num, count in counts.items()
        ]
    columns = map(list, zip(*nodes, strict=True))
    return dict(zip(("labels", "parents", "values", "ids"), columns, strict=True))


def build_arity_hist(
    mp_formulas: pd.Series,
    mp_trj_formulas: pd.Series,
    wbm_formulas: pd.Series,
) -> dict[str, Any]:
    """Build normalized MP, MPtrj, and WBM compositional-arity histograms."""
    arity_fractions = {
        label: formulas.map(_element_amounts).map(len).value_counts().sort_index()
        / len(formulas)
        for label, formulas in (
            ("MP", mp_formulas),
            ("MPtrj", mp_trj_formulas),
            ("WBM", wbm_formulas),
        )
    }
    # an arity absent from a dataset has a zero share, not a missing one
    df_arity = pd.DataFrame(arity_fractions).query("0 < index < 7").fillna(0)
    return {
        "datasets": [
            {
                "label": label,
                "color": color,
                "x": payload_numerics.round_list(df_arity.index),
                "y": payload_numerics.round_list(df_arity[label]),
            }
            for label, color in zip(df_arity.columns, SERIES_COLORS, strict=True)
        ]
    }


def build_mp_trj_hist(df_mp_trj: pd.DataFrame) -> dict[str, Any]:
    """Build the combined MPtrj energy, force, stress, magmom, and size histograms."""
    n_sites = df_mp_trj[Key.atom_nums].map(len)
    n_sites_hist, n_sites_bins = np.histogram(
        n_sites, bins=range(1, int(n_sites.max()) + 1)
    )
    cumulative = n_sites_hist.cumsum() / n_sites_hist.sum()
    return {
        "e-form": payload_numerics.histogram(df_mp_trj[Key.e_form_dft], bins=300),
        "forces": payload_numerics.histogram(
            df_mp_trj[Key.forces].explode().explode().abs(), bins=300
        ),
        "stresses": payload_numerics.histogram(df_mp_trj[Key.stress_trace], bins=300),
        "magmoms": payload_numerics.histogram(
            df_mp_trj[Key.magmoms].dropna().explode(), bins=300
        ),
        "n-sites": {
            "x": payload_numerics.round_list(n_sites_bins[:-1]),
            "y": n_sites_hist.tolist(),
            "bar_width": int(n_sites_bins[1] - n_sites_bins[0]),
            "cumulative": payload_numerics.round_list(cumulative),
        },
    }


@functools.cache
def _element_amounts(formula: str) -> dict[str, float]:
    """Amount of each element in a formula, parsed once for all builders."""
    return Composition(formula).as_dict()


def _count_elements(formulas: pd.Series, name: str) -> pd.DataFrame:
    """Occurrences and summed amounts of each element in formulas, NaN if absent."""
    rows = [
        (element, n_rows, n_rows * amount)
        for formula, n_rows in formulas.value_counts(dropna=False).items()
        for element, amount in _element_amounts(str(formula)).items()
    ]
    counts = pd.DataFrame(rows, columns=["element", "occurrence", "composition"])
    counts = counts.groupby("element").sum().astype(float)
    if unknown := {*counts.index} - {*mv.formula.ELEMENTS}:
        raise ValueError(f"{name} formulas contain {unknown=} elements")
    return counts.reindex(mv.formula.ELEMENTS)


def build_dataset_element_counts(
    df_mp: pd.DataFrame,
    df_wbm: pd.DataFrame,
    df_mp_trj: pd.DataFrame,
) -> dict[str, pd.Series]:
    """Build every route-local periodic-table element-count series."""
    counts: dict[str, pd.Series] = {}
    for dataset, df in (("wbm", df_wbm), ("mp", df_mp), ("mp-trj", df_mp_trj)):
        for count_mode, series in _count_elements(df[Key.formula], dataset).items():
            if dataset != "mp-trj":
                series = series.astype("Int64")  # noqa: PLW2901
            counts[f"{dataset}-element-counts-by-{count_mode}"] = series

    batches = df_wbm.index.to_series().str.split("-").str[1].astype(int)
    if not batches.between(1, 5).all():
        raise ValueError("WBM material IDs must encode steps 1 through 5")
    arities = df_wbm[Key.formula].map(_element_amounts).map(len)
    for group_name, groups in (("batch", batches), ("arity", arities)):
        for group, formulas in df_wbm[Key.formula].groupby(groups):
            counts[f"wbm-element-counts-{group_name}={group}"] = _count_elements(
                formulas, "wbm"
            )["composition"]
    return counts


def build_mp_vs_wbm_element_counts(
    mp_occurrence_counts: pd.Series,
    wbm_unique_formulas: pd.Series,
    *,
    n_mp_structures: int,
) -> dict[str, Any]:
    """Build raw and normalized MP/WBM element-count comparison series. Normalized
    series are the percentage of each dataset's own structures (n_mp_structures, WBM
    unique-prototype formulas) containing an element; absent elements are omitted.
    """
    df_counts = pd.DataFrame(index=mp_occurrence_counts.index)
    df_counts["MP"] = pd.to_numeric(mp_occurrence_counts, errors="coerce").astype(float)
    df_counts["WBM"] = _count_elements(wbm_unique_formulas, "wbm")["occurrence"]
    min_count = 10  # only show elements with at least 10 structures
    df_counts = df_counts[df_counts.sum(axis=1) > min_count]
    dataset_sizes = {"WBM": len(wbm_unique_formulas), "MP": n_mp_structures}

    def series(dataset: str, scale: float) -> dict[str, Any]:
        """One dataset's sorted counts divided by scale."""
        counts = (df_counts[dataset].dropna() / scale).sort_values()
        x_vals = [str(symbol) for symbol in counts.index]
        return {"label": dataset, "x": x_vals, "y": payload_numerics.round_list(counts)}

    return {
        "raw": [series(dataset, 1) for dataset in dataset_sizes],
        "normalized": [
            series(name, size / 100) for name, size in dataset_sizes.items()
        ],
    }
