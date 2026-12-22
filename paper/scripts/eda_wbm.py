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

"""WBM exploratory data analysis (EDA).
Start with comparing MP and WBM elemental prevalence.

The website builds its WBM histograms, element counts, elemental reference energies,
space group sunbursts and arity histograms from the payloads written by
scripts/site_payloads/data_page.py.
"""

# %%
import os

import matterviz as mv
import numpy as np
import pandas as pd
from IPython.display import display
from pymatgen.core import Structure

from matbench_discovery import PDF_FIGS, STABILITY_THRESHOLD, WBM_DIR
from matbench_discovery.data_page_payloads import SERIES_COLORS
from matbench_discovery.datasets import load_datasets
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.wbm import load_df_wbm

for directory in (PDF_FIGS, WBM_DIR):
    os.makedirs(directory, exist_ok=True)


# %% load MP training set and WBM test set
df_mp = pd.read_csv(DataFiles.mp_energies.path, na_filter=False)
df_mp = df_mp.set_index(Key.mat_id)
df_wbm = load_df_wbm()
df_uniq = df_wbm.query(Key.uniq_proto)  # the subset all paper figures show


# %% dataset -> element occurrence counts
occu_counts = {
    dataset: mv.count_elements(df[Key.formula], "occurrence").astype(int)
    for dataset, df in (("wbm", df_uniq), ("mp", df_mp))
}
wbm_occu_counts, mp_occu_counts = occu_counts["wbm"], occu_counts["mp"]


# %% print prevalence of stable structures in full WBM and uniq-prototypes only
print(f"{STABILITY_THRESHOLD=}")
for df, label, n_expected in (
    (df_wbm, "full WBM", load_datasets()["WBM"]["n_stable_materials"]),
    (
        df_uniq,
        "WBM unique prototypes",
        load_datasets()["WBM"]["n_uniq_stable_materials"],
    ),
):
    n_stable = sum(df[Key.each_true] <= STABILITY_THRESHOLD)
    assert n_stable == n_expected, f"{label}: {n_stable=} != {n_expected=}"
    stable_rate = n_stable / len(df)
    print(f"{label}: {stable_rate=:.1%} ({n_stable:,} out of {len(df):,})")

# on 2026-11-19 (current pymatgen MP2020 corrections): STABILITY_THRESHOLD=0
# full WBM: stable_rate=16.6% (42,688 out of 256,963)
# WBM unique prototypes: stable_rate=15.2% (32,805 out of 215,488)


# %% ratio of WBM to MP counts
normalized = True
elem_ratios = (wbm_occu_counts / (len(df_uniq) if normalized else 1)) / (
    mp_occu_counts / (len(df_mp) if normalized else 1)
)
fig_ptable = mv.periodic_table(
    elem_ratios,
    # Np (7.5) and Pu (9.0) would wash out the other elements
    color_scale={"value_range": [None, 4]},
    color_bar={
        "title": "WBM/MP Element Count Ratio",
        "wrapper_style": "--cbar-font-size: 12pt",
    },
)
img_name = "wbm-mp-ratio-element-counts-by-occurrence"
if normalized:
    img_name += "-normalized"
fig_ptable.to_img(f"{PDF_FIGS}/{img_name}.pdf", width=900, height=500)


# %%
for dataset, elem_counts in occu_counts.items():
    fig = mv.periodic_table(
        elem_counts[elem_counts > 1],
        color_scale={"type": "log"},
        color_bar={
            "title": f"{dataset.upper()} occurrence counts",
            "wrapper_style": "--cbar-font-size: 12pt",
        },
    )
    fig.show()
    img_path = f"{PDF_FIGS}/{dataset}-element-counts-by-occurrence-log.pdf"
    fig.to_img(img_path, width=900, height=500)


# %% histogram of energy distance to MP convex hull for WBM
e_col = Key.each_true  # or Key.e_form_raw, Key.e_form_dft
mean, std = df_uniq[e_col].mean(), df_uniq[e_col].std()

bar_width = 4 * std / 150  # 150 bars spanning mean ± 2 std
first_edge, last_edge = np.round((mean + np.array([-2, 2]) * std) / bar_width)
# whole multiples of bar_width: 0 is a bin edge, so no bar mixes stable and unstable
bin_edges = np.arange(first_edge, last_edge + 1) * bar_width
counts, _ = np.histogram(df_uniq[e_col], bins=bin_edges)
bins = bin_edges[:-1] + bar_width / 2  # bar centers
left_counts = counts[bins < 0]
right_counts = counts[bins >= 0]

assert e_col.startswith(("e_form_per_atom", "e_above_hull"))
x_label = "energy above MP convex hull" if "above" in e_col else "formation energy"
y_label = "Number of Structures"
left_label, right_label = "< 0", ">= 0"

if e_col.startswith("e_above_hull"):
    n_stable = sum(df_uniq[e_col] <= STABILITY_THRESHOLD)
    n_unstable = sum(df_uniq[e_col] > STABILITY_THRESHOLD)
    assert n_stable + n_unstable == len(df_uniq)

    print(
        f"{len(df_uniq):,} structures with {n_stable:,} stable + "
        f"{n_unstable:,} unstable (stable rate={n_stable / len(df_uniq):.1%})"
    )
    left_label, right_label = "stable", "unstable"

# left-of-0 (stable) bars in blue, right-of-0 (unstable) bars in red
fig = mv.bar_plot(
    [
        {
            "x": x_vals,
            "y": y_vals,
            "label": label,
            "color": color,
            "bar_width": bar_width,
        }
        for x_vals, y_vals, label, color in (
            (bins[bins < 0], left_counts, left_label, SERIES_COLORS[0]),
            (bins[bins >= 0], right_counts, right_label, SERIES_COLORS[1]),
        )
    ],
    x_axis={"label": f"WBM {x_label} (eV/atom)"},
    y_axis={"label": y_label, "format": "~s"},  # SI y ticks (10k not 10000)
    legend={"style": "top: 50px; right: 10px"},  # clear of the mean + std line
    ref_lines=[
        {
            "type": "vertical",
            "x": x_pos,
            "style": {"width": 3 if x_pos == mean else 2, "dash": "6 4"},
            "annotation": {"text": label, "position": "end", "side": side},
        }
        for x_pos, label, side in (
            (mean, f"{mean = :.2f}", "right"),
            (mean - std, f"{mean - std = :.2f}", "left"),
            (mean + std, f"{mean + std = :.2f}", "right"),
        )
    ],
)

fig.show()
suffix = {
    Key.each_true: "hull-dist",
    Key.e_form_dft: "e-form",
    Key.e_form_raw: "e-form-uncorrected",
}[e_col]
img_name = f"hist-WBM-{suffix}"
fig.to_img(f"{PDF_FIGS}/{img_name}.pdf", width=500, height=400)


# %% find large structures that changed symmetry during relaxation
df_sym_change = (
    df_wbm.query(f"{Key.init_protostructure_spglib} != {Key.protostructure_spglib}")
    .filter(regex="protostructure|sites")
    .nlargest(10, Key.n_sites)
)


# %%
df_wbm_init_structs = pd.read_json(DataFiles.wbm_initial_structures.path, lines=True)
df_wbm_init_structs = df_wbm_init_structs.set_index(Key.mat_id)
init_struct_col = "initial_structure"  # column name in that file (not Key.init_struct)

df_wbm_final_structs = pd.read_json(
    DataFiles.wbm_computed_structure_entries.path, lines=True
)
df_wbm_final_structs = df_wbm_final_structs.set_index(Key.mat_id)


# %%
for wbm_id in df_sym_change.index:
    init_struct = Structure.from_dict(df_wbm_init_structs.loc[wbm_id][init_struct_col])
    final_struct = Structure.from_dict(
        df_wbm_final_structs.loc[wbm_id][Key.computed_structure_entry]["structure"]
    )
    grid = mv.widget_grid(
        {
            f"{wbm_id}-init": mv.structure(init_struct),
            f"{wbm_id}-final": mv.structure(final_struct),
        },
        n_cols=2,
    )
    display(grid)


# %% export initial and final structures with symmetry change to CIF
wbm_id = df_sym_change.index[0]

struct = Structure.from_dict(
    df_wbm_final_structs.loc[wbm_id][Key.computed_structure_entry]["structure"]
)
struct.to(f"{WBM_DIR}/{wbm_id}.cif")
struct.to(f"{WBM_DIR}/{wbm_id}.json")

struct = Structure.from_dict(df_wbm_init_structs.loc[wbm_id][init_struct_col])
struct.to(f"{WBM_DIR}/{wbm_id}-init.cif")
struct.to(f"{WBM_DIR}/{wbm_id}-init.json")
