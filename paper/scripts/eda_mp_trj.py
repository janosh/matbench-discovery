# /// script
# requires-python = "==3.14.*" # phonopy 3.5 has no wheels for 3.15
# dependencies = [
#   "matbench-discovery",
#   "matterviz[export]",
# ]
#
# [tool.uv.sources]
# matbench-discovery = { path = "../..", editable = true }
#
# [tool.uv.sources.matterviz]
# git = "https://github.com/janosh/matterviz"
# subdirectory = "extensions/python"
# ///

"""MPtrj exploratory data analysis (EDA) for the frozen paper figures in paper/figs.

The website builds its MPtrj histograms and element-count periodic tables from the
payloads written by scripts/site_payloads/data_page.py.
"""

# %%
import os

import matterviz as mv
import numpy as np
import pandas as pd
from pymatgen.core import Composition

from matbench_discovery import MP_DIR, MP_TRJ_SUMMARY_PATH, PDF_FIGS
from matbench_discovery.data_page_payloads import (
    SERIES_COLORS,
    build_dataset_element_counts,
)
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.wbm import load_df_wbm

for directory in (MP_DIR, PDF_FIGS):
    os.makedirs(directory, exist_ok=True)


def si_count(count: int) -> str:
    """Integer count with SI suffix, e.g. 12k or 3M (tile labels)."""
    for divisor, suffix in ((1e6, "M"), (1e3, "k")):
        if count >= divisor:
            return f"{count / divisor:.0f}{suffix}"
    return str(count)


# %% load MP element counts by occurrence to compute ratio with MPtrj
df_mp = pd.read_csv(DataFiles.mp_energies.path, na_filter=False)
df_mp = df_mp.set_index(Key.mat_id)
df_wbm = load_df_wbm().query(Key.uniq_proto)
assert sum(df_mp[Key.formula].isna() | df_mp[Key.formula].eq("")) == 0


# %% --- load preprocessed MPtrj summary data if available ---
if os.path.isfile(MP_TRJ_SUMMARY_PATH):
    df_mp_trj = pd.read_json(MP_TRJ_SUMMARY_PATH)
    df_mp_trj.index.name = "frame_id"
else:
    raise FileNotFoundError(
        f"{MP_TRJ_SUMMARY_PATH} not found, build it with "
        "uv run --with-editable . scripts/data/build_mp_trj_summary.py"
    )


# %% plot per-element magmom histograms
ptable_magmom_hist_path = f"{MP_DIR}/2022-09-16-mp-trj-elem-magmoms.json.bz2"
srs_mp_trj_elem_magmoms = locals().get("srs_mp_trj_elem_magmoms")

if os.path.isfile(ptable_magmom_hist_path):
    srs_mp_trj_elem_magmoms = pd.read_json(ptable_magmom_hist_path, typ="series")
if srs_mp_trj_elem_magmoms is None:
    # project magmoms onto symbols in dict
    df_mp_trj_elem_magmom = pd.DataFrame(
        [
            dict(zip(elems, magmoms, strict=False))
            for elems, magmoms in df_mp_trj[[Key.atom_nums, Key.magmoms]]
            .dropna()
            .itertuples(index=False)
        ]
    )

    srs_mp_trj_elem_magmoms = {
        col: list(df_mp_trj_elem_magmom[col].dropna()) for col in df_mp_trj_elem_magmom
    }
    pd.Series(srs_mp_trj_elem_magmoms).to_json(ptable_magmom_hist_path)


n_bins, magmom_range = 100, (-2, 2)
fig_ptable_magmoms = mv.periodic_table(
    tile_plots={
        elem: {"counts": np.histogram(magmoms, bins=n_bins, range=magmom_range)[0]}
        for elem, magmoms in srs_mp_trj_elem_magmoms.items()
    },
    tile_plot_config={
        "bins": n_bins,
        "x_range": magmom_range,
        "log_y": True,
        "color_scale": "interpolateViridis",
    },
    labels={
        elem: si_count(len(magmoms))
        for elem, magmoms in srs_mp_trj_elem_magmoms.items()
    },
    color_bar={
        "title": "Magmoms (μ<sub>B</sub>)",
        "wrapper_style": "--cbar-font-size: 12pt",
    },
)
fig_ptable_magmoms.show()

fig_ptable_magmoms.to_img(
    f"{PDF_FIGS}/mp-trj-magmoms-ptable-hists.pdf", width=900, height=500
)


# %% plot per-element force histograms
ptable_force_hist_path = f"{MP_DIR}/2022-09-16-mp-trj-elem-forces.json.bz2"
srs_mp_trj_elem_forces = locals().get("srs_mp_trj_elem_forces")

if os.path.isfile(ptable_force_hist_path):
    srs_mp_trj_elem_forces = pd.read_json(ptable_force_hist_path, typ="series")
if srs_mp_trj_elem_forces is None:
    df_mp_trj_elem_forces = pd.DataFrame(
        [
            dict(zip(elems, np.abs(forces).mean(axis=1), strict=False))
            for elems, forces in df_mp_trj[[Key.atom_nums, Key.forces]].itertuples(
                index=False
            )
        ]
    )
    mp_trj_elem_forces = {
        col: list(df_mp_trj_elem_forces[col].dropna()) for col in df_mp_trj_elem_forces
    }
    srs_mp_trj_elem_forces = pd.Series(mp_trj_elem_forces)
    srs_mp_trj_elem_forces.to_json(ptable_force_hist_path)


n_bins, force_range = 20, (0, 10)  # eV/Å
force_hists = {
    elem: np.histogram(forces, bins=n_bins, range=force_range)[0]
    for elem, forces in srs_mp_trj_elem_forces.items()
}
fig_ptable_forces = mv.periodic_table(
    tile_plots={elem: {"counts": counts} for elem, counts in force_hists.items()},
    tile_plot_config={
        "bins": n_bins,
        "x_range": force_range,
        "log_y": True,
        "color_scale": "interpolateViridis",
    },
    labels={elem: si_count(int(counts.sum())) for elem, counts in force_hists.items()},
    color_bar={
        "title": "1/3 Σ|Forces| (eV/Å)",
        "wrapper_style": "--cbar-font-size: 12pt",
    },
)
fig_ptable_forces.show()

fig_ptable_forces.to_img(
    f"{PDF_FIGS}/mp-trj-forces-ptable-hists.pdf", width=900, height=500
)


# %%
# Preserve the route payload convention: three literal "NaN" MP formulas are
# parsed as missing rather than sodium nitride inside build_dataset_element_counts.
route_elem_counts = build_dataset_element_counts(df_mp, df_wbm, df_mp_trj)
mp_occu_counts = route_elem_counts["mp-element-counts-by-occurrence"]
trj_occu_counts = route_elem_counts["mp-trj-element-counts-by-occurrence"]


# %%
fig = mv.periodic_table(
    {  # skip elements missing from MP (<NA> in its Int64 counts)
        str(elem): (trj_count / len(df_mp_trj)) / (mp_occu_counts[elem] / len(df_mp))
        for elem, trj_count in trj_occu_counts.items()
        if pd.notna(mp_occu_counts.get(elem))
    },
    color_bar={
        "title": "MPtrj/MP Element Count Ratio",
        "wrapper_style": "--cbar-font-size: 12pt",
    },
)

img_name = "mp-trj-mp-ratio-element-counts-by-occurrence-normalized"
fig.to_img(f"{PDF_FIGS}/{img_name}.pdf", width=900, height=500)
fig.show()


# %%
for df in (df_mp_trj, df_mp, df_wbm):
    if Key.arity not in df:
        df[Key.arity] = df[Key.formula].map(Composition).map(len)


# %%
df_arity = pd.DataFrame(
    {
        key: df[Key.arity].value_counts().sort_index() / len(df)
        for key, df in (("MP", df_mp), ("MPtrj", df_mp_trj), ("WBM", df_wbm))
    }
)
df_arity = df_arity.query("0 < index < 7")

fig = mv.bar_plot(
    [  # dropna: not every dataset has every arity, str x: categorical axis
        {"x": srs.dropna().index.astype(str).tolist(), "y": srs.dropna().tolist()}
        | {"label": label, "color": color}
        for (label, srs), color in zip(df_arity.items(), SERIES_COLORS, strict=True)
    ],
    mode="grouped",
    x_axis={"label": "Number of Elements in Formula"},
    y_axis={"label": "Fraction of Structures in Dataset"},
)

fig.show()
img_name = "mp-vs-mp-trj-vs-wbm-arity-hist"
fig.to_img(f"{PDF_FIGS}/{img_name}.pdf", width=500, height=400)
