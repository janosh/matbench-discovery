"""MPtrj exploratory data analysis (EDA) for the frozen paper figures in paper/figs.

The website builds its MPtrj histograms and element-count periodic tables from the
payloads written by scripts/export_data_fig_payloads.py.
"""

# %%
import os

import numpy as np
import pandas as pd
import pymatviz as pmv
from pymatgen.core import Composition

from matbench_discovery import MP_DIR, PDF_FIGS
from matbench_discovery.data import df_wbm
from matbench_discovery.data_figs import build_route_element_counts
from matbench_discovery.enums import DataFiles, Key

__author__ = "Janosh Riebesell"
__date__ = "2023-11-22"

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
assert sum(df_mp[Key.formula].isna() | (df_mp[Key.formula] == "")) == 0


# %% --- load preprocessed MPtrj summary data if available ---
mp_trj_summary_path = f"{MP_DIR}/2022-09-16-mp-trj-summary.json.bz2"
if os.path.isfile(mp_trj_summary_path):
    df_mp_trj = pd.read_json(mp_trj_summary_path)
    df_mp_trj.index.name = "frame_id"
else:
    raise FileNotFoundError(
        f"{mp_trj_summary_path} not found, build it with "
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


fig_ptable_magmoms = pmv.ptable_hists(
    srs_mp_trj_elem_magmoms,
    log_y=True,
    bins=100,
    x_range=(-2, 2),
    color_bar=dict(title="Magmoms (μ<sub>B</sub>)"),
    labels=lambda hist_vals: si_count(len(hist_vals)),
    color_scale="interpolateViridis",
)
fig_ptable_magmoms.show()

fig_ptable_magmoms.to_img(f"{PDF_FIGS}/mp-trj-magmoms-ptable-hists.pdf")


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


max_force = 10  # eV/Å
fig_ptable_forces = pmv.ptable_hists(
    srs_mp_trj_elem_forces.copy().map(lambda x: [val for val in x if val < max_force]),
    log_y=True,
    color_bar=dict(title="1/3 Σ|Forces| (eV/Å)"),
    labels=lambda hist_vals: si_count(len(hist_vals)),
    color_scale="interpolateViridis",
    x_range=(0, max_force),
)
fig_ptable_forces.show()

fig_ptable_forces.to_img(f"{PDF_FIGS}/mp-trj-forces-ptable-hists.pdf")


# %% plot histogram of number of sites per element
ptable_n_sites_hist_path = f"{MP_DIR}/2022-09-16-mp-trj-elem-n-sites.json.bz2"
srs_mp_trj_elem_n_sites = locals().get("srs_mp_trj_elem_n_sites")

if os.path.isfile(ptable_n_sites_hist_path):
    srs_mp_trj_elem_n_sites = pd.read_json(ptable_n_sites_hist_path, typ="series")
elif srs_mp_trj_elem_n_sites is None:
    # construct a series of lists of site numbers per element (i.e. how often each
    # element appears in a structure with n sites)
    # create all df cols as int dtype
    df_mp_trj_elem_n_sites = pd.DataFrame(
        [
            dict.fromkeys(set(site_nums), len(site_nums))
            for site_nums in df_mp_trj[Key.atom_nums]
        ]
    )
    mp_trj_elem_n_sites = {
        col: list(df_mp_trj_elem_n_sites[col].dropna().astype(int))
        for col in df_mp_trj_elem_n_sites
    }
    srs_mp_trj_elem_n_sites = pd.Series(mp_trj_elem_n_sites).sort_index()
    srs_mp_trj_elem_n_sites.to_json(ptable_n_sites_hist_path)


fig_ptable_sites = pmv.ptable_hists(
    srs_mp_trj_elem_n_sites,
    log_y=True,
    color_bar=dict(title="Number of Sites"),
    labels=lambda hist_vals: si_count(len(hist_vals)),
    x_range=(1, 300),
    color_scale="interpolateViridis",
)
fig_ptable_sites.show()
fig_ptable_sites.to_img(f"{PDF_FIGS}/mp-trj-n-sites-ptable-hists.pdf")


# %%
# Preserve the route payload convention: three literal "NaN" MP formulas are
# parsed as missing rather than sodium nitride inside build_route_element_counts.
route_elem_counts = build_route_element_counts(df_mp, df_wbm, df_mp_trj)
mp_occu_counts = route_elem_counts["mp-element-counts-by-occurrence"]
trj_occu_counts = route_elem_counts["mp-trj-element-counts-by-occurrence"]


# %%
fig = pmv.ptable_heatmap(
    {  # skip elements missing from MP (<NA> in its Int64 counts)
        str(elem): (trj_count / len(df_mp_trj)) / (mp_occu_counts[elem] / len(df_mp))
        for elem, trj_count in trj_occu_counts.items()
        if pd.notna(mp_occu_counts.get(elem))
    },
    color_bar=dict(title="MPtrj/MP Element Count Ratio"),
)

img_name = "mp-trj-mp-ratio-element-counts-by-occurrence-normalized"
fig.to_img(f"{PDF_FIGS}/{img_name}.pdf")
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

fig = pmv.bar_plot(
    [  # dropna: not every dataset has every arity, str x: categorical axis
        {"x": srs.dropna().index.astype(str).tolist(), "y": srs.dropna().tolist()}
        | {"label": label}
        for label, srs in df_arity.items()
    ],
    mode="grouped",
    x_axis={"label": "Number of Elements in Formula"},
    y_axis={"label": "Fraction of Structures in Dataset"},
)

fig.show()
img_name = "mp-vs-mp-trj-vs-wbm-arity-hist"
# heights below ~300 px clip the x-axis label
fig.to_img(f"{PDF_FIGS}/{img_name}.pdf", width=450, height=320)
