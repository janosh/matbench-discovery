"""WBM exploratory data analysis (EDA).
Start with comparing MP and WBM elemental prevalence.

The website builds its WBM histograms, element counts, elemental reference energies,
space group sunbursts and arity histograms from the payloads written by
scripts/export_data_fig_payloads.py.
"""

# %%
import os

import numpy as np
import pandas as pd
import pymatviz as pmv
from IPython.display import display
from pymatgen.core import Structure
from pymatviz.enums import ElemCountMode

from matbench_discovery import PDF_FIGS, STABILITY_THRESHOLD, WBM_DIR
from matbench_discovery.data import df_wbm, load_datasets
from matbench_discovery.data_figs import SERIES_COLORS
from matbench_discovery.enums import DataFiles, Key

for directory in (PDF_FIGS, WBM_DIR):
    os.makedirs(directory, exist_ok=True)


# %% load MP training set
df_mp = pd.read_csv(DataFiles.mp_energies.path, na_filter=False)
df_mp = df_mp.set_index(Key.mat_id)


# %%
wbm_occu_counts = pmv.count_elements(
    df_wbm[Key.formula], count_mode=ElemCountMode.occurrence
)
wbm_occu_counts = wbm_occu_counts.dropna().astype(int)
wbm_comp_counts = pmv.count_elements(
    df_wbm[Key.formula], count_mode=ElemCountMode.composition
)
wbm_comp_counts = wbm_comp_counts.dropna().astype(int)

mp_occu_counts = pmv.count_elements(
    df_mp[Key.formula], count_mode=ElemCountMode.occurrence
)
mp_occu_counts = mp_occu_counts.dropna().astype(int)

mp_comp_counts = pmv.count_elements(
    df_mp[Key.formula], count_mode=ElemCountMode.composition
)
mp_comp_counts = mp_comp_counts.dropna().astype(int)

all_counts = (
    ("wbm", "occurrence", wbm_occu_counts),
    ("wbm", "composition", wbm_comp_counts),
    ("mp", "occurrence", mp_occu_counts),
    ("mp", "composition", mp_comp_counts),
)


# %% print prevalence of stable structures in full WBM and uniq-prototypes only
print(f"{STABILITY_THRESHOLD=}")
for df, label, n_expected in (
    (df_wbm, "full WBM", load_datasets()["WBM"]["n_stable_materials"]),
    (
        df_wbm.query(Key.uniq_proto),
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
fig_ptable = pmv.ptable_heatmap(
    values=(wbm_occu_counts / (len(df_wbm) if normalized else 1))
    / (mp_occu_counts / (len(df_mp) if normalized else 1)),
    exclude_elements=("Xe", "Th", "Pa", "U", "Np", "Pu"),
    color_bar=dict(title="WBM/MP Element Count Ratio"),
)
img_name = "wbm-mp-ratio-element-counts-by-occurrence"
if normalized:
    img_name += "-normalized"
fig_ptable.to_img(f"{PDF_FIGS}/{img_name}.pdf")


# %% derive WBM step for exploratory plots
df_wbm["step"] = df_wbm.index.str.split("-").str[1].astype(int)
assert df_wbm.step.between(1, 5).all()


# %%
for dataset, count_mode, elem_counts in all_counts:
    fig = pmv.ptable_heatmap(
        elem_counts.drop("Xe")[elem_counts > 1],
        color_bar=dict(title=f"{dataset.upper()} {count_mode} counts"),
        log=True,
    )
    fig.show()
    fig.to_img(f"{PDF_FIGS}/{dataset}-element-{count_mode}-counts.pdf")


# %% histogram of energy distance to MP convex hull for WBM
e_col = Key.each_true
# e_col = Key.e_form_raw
# e_col = Key.e_form
mean, std = df_wbm[e_col].mean(), df_wbm[e_col].std()

range_x = (mean - 2 * std, mean + 2 * std)
counts, bins = np.histogram(df_wbm[e_col], bins=150, range=range_x)
bins = bins[1:]  # remove left-most bin edge
left_counts = counts[bins < 0]
right_counts = counts[bins >= 0]

assert e_col.startswith(("e_form_per_atom", "e_above_hull"))
x_label = "energy above MP convex hull" if "above" in e_col else "formation energy"
y_label = "Number of Structures"
left_label, right_label = "< 0", ">= 0"

if e_col.startswith("e_above_hull"):
    n_stable = sum(df_wbm[e_col] <= STABILITY_THRESHOLD)
    n_unstable = sum(df_wbm[e_col] > STABILITY_THRESHOLD)
    assert n_stable + n_unstable == len(df_wbm.dropna())

    dummy_mae = (df_wbm[e_col] - df_wbm[e_col].mean()).abs().mean()

    print(
        f"{len(df_wbm.dropna()):,} structures with {n_stable:,} stable + "
        f"{n_unstable:,} unstable (stable rate={n_stable / len(df_wbm):.1%})"
    )
    left_label = f"{n_stable:,} stable ({n_stable / len(df_wbm):.1%})"
    right_label = f"{n_unstable:,} unstable"

bar_width = bins[1] - bins[0]  # make bars touch
# left-of-0 (stable) bars in blue, right-of-0 (unstable) bars in red
fig = pmv.bar_plot(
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
    ref_lines=[
        {
            "type": "vertical",
            "x": x_pos,
            "style": {"width": 3 if x_pos == mean else 2, "dash": "6 4"},
            "annotation": {"text": label, "position": "end", "side": "left"},
        }
        for x_pos, label in (
            (mean, f"{mean = :.2f}"),
            (mean - std, f"{mean - std = :.2f}"),
            (mean + std, f"{mean + std = :.2f}"),
        )
    ],
)

fig.show()
suffix = {
    Key.each_true: "hull-dist",
    Key.e_form_dft: "e-form",
    Key.e_form_raw: "e-form-uncorrected",
}[e_col]
img_name = f"hist-wbm-{suffix}"
fig.to_img(f"{PDF_FIGS}/{img_name}.pdf", width=600, height=300)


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
    grid = pmv.widget_grid(
        {
            f"{wbm_id}-init": pmv.structure(structure=init_struct),
            f"{wbm_id}-final": pmv.structure(structure=final_struct),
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
