"""Download all MP formation and above hull energies on 2023-01-10.

The main purpose of this script is to produce the file at DataFiles.mp_energies.path.
It writes a new dated file next to this script instead of overwriting that md5-pinned
registry file; register the new file in data-files.yml to replace it.
"""

# /// script
# requires-python = "==3.14.*" # phonopy 3.5 has no wheels for 3.15
# dependencies = [
#   "matbench-discovery",
#   "matterviz",
# ]
#
# [tool.uv.sources]
# matbench-discovery = { path = "../..", editable = true }
#
# [tool.uv.sources.matterviz]
# git = "https://github.com/janosh/matterviz"
# subdirectory = "extensions/python"
# ///

import os

import matterviz as mv
import pandas as pd
from pymatgen.analysis.prototypes import get_protostructure_label_from_moyopy
from pymatgen.core import Element, Structure
from tqdm import tqdm

from matbench_discovery import MP_DIR, STABILITY_THRESHOLD, today
from matbench_discovery.enums import DataFiles, Key
from matbench_discovery.remote.mp_api import query_mp_api

os.makedirs(MP_DIR, exist_ok=True)
potcar_spec_key = "potcar_spec"
fields = {
    Key.mat_id,
    "formula_pretty",
    e_form_key := Key.formation_energy_per_atom,
    e_per_atom_key := "energy_per_atom",
    "symmetry",
    "energy_above_hull",
    e_decomp_enth_key := "decomposition_enthalpy",
    "energy_type",
    "nsites",
    thermo_type_key := "thermo_type",
}


# %%
docs = query_mp_api("materials/thermo", sorted(fields), thermo_types="GGA_GGA+U")

assert fields == set(docs[0]), f"missing fields: {fields - set(docs[0])}"
print(f"{today}: {len(docs)=:,}")
# 2022-08-13: len(docs) = 146,323
# 2023-01-10: len(docs) = 154,718


# %%
df_mp = pd.DataFrame(docs).set_index(Key.mat_id)
df_mp = df_mp.rename(columns={"formula_pretty": Key.formula, "nsites": Key.n_sites})

df_spg = pd.json_normalize(df_mp.pop("symmetry").tolist())[["number", "symbol"]]
df_spg.index = df_mp.index  # json_normalize returns a RangeIndex
df_mp["spacegroup_symbol"] = df_spg.symbol

print(df_mp.energy_type.value_counts(normalize=True))
# GGA: 72.2%, GGA+U: 27.8%


# %%
df_mp_cse = pd.read_json(DataFiles.mp_computed_structure_entries.path).set_index(
    Key.mat_id
)

df_mp_cse[Key.structure] = [
    Structure.from_dict(cse[Key.structure])
    for cse in tqdm(df_mp_cse.entry, desc="Hydrating structures")
]
# raises if symmetry detection fails for any structure
df_mp_cse[f"{Key.protostructure}_moyo"] = [
    get_protostructure_label_from_moyopy(struct, raise_errors=True)
    for struct in tqdm(df_mp_cse.structure, desc="Calculating proto-structure labels")
]
df_mp[f"{Key.protostructure}_moyo"] = df_mp_cse[f"{Key.protostructure}_moyo"]

spg_nums = df_mp[f"{Key.protostructure}_moyo"].str.split("_").str[2].astype(int)
# make sure all our spacegroup numbers match MP's (both indexed by material ID)
if n_mismatch := (spg_nums != df_spg["number"]).sum():
    raise ValueError(f"{n_mismatch:,} moyo space groups differ from MP's")

out_path = f"{MP_DIR}/{today}-mp-energies.csv.gz"
df_mp.to_csv(out_path)
print(f"Wrote {out_path}; register it in data-files.yml to replace mp_energies")


# %% reproduce fig. 1b from https://arxiv.org/abs/2001.10591 (as data consistency check)
is_unstable = df_mp[e_decomp_enth_key] > STABILITY_THRESHOLD
fig = mv.scatter_plot(
    [
        {
            "x": df_mp[e_form_key][mask],
            "y": df_mp[e_decomp_enth_key][mask],
            "label": f"{e_decomp_enth_key} {'>' if unstable else '<='} "
            f"{STABILITY_THRESHOLD}",
            "markers": "points",
            "point_style": {"fill_opacity": 0.1, "stroke_width": 0},
        }
        for unstable, mask in ((False, ~is_unstable), (True, is_unstable))
    ],
    x_range=[-5, 1],
    y_range=[-1, 1],
    x_axis={"label": e_form_key},
    y_axis={"label": e_decomp_enth_key},
    parity={"identity_line": False, "fit_line": False},
    annotation=f"{today} - {len(df_mp):,} MP entries",
)
fig.show()
# result on 2023-01-10: plots match. no correlation between formation energy and
# decomposition enthalpy. R^2 = -1.571, MAE = 1.604


# %% scatter plot energy above convex hull vs decomposition enthalpy
# https://berkeleytheory.slack.com/archives/C16RE1TUN/p1673887564955539
mask_above_line = df_mp.energy_above_hull - df_mp[e_decomp_enth_key].clip(0) > 0.1
n_above_line = sum(mask_above_line)
# most points lie on line y=x for x > 0 and y = 0 for x < 0.
fig = mv.scatter_plot(
    [
        {
            "x": df_mp[e_decomp_enth_key][mask],
            "y": df_mp.energy_above_hull[mask],
            "label": label,
            "markers": "points",
            "point_ids": df_mp.index[mask].tolist(),
            "metadata": df_mp.loc[mask, [Key.formula, e_form_key]],  # on hover
        }
        for label, mask in (("on line", ~mask_above_line), ("above", mask_above_line))
    ],
    x_axis={"label": e_decomp_enth_key},
    y_axis={"label": "energy_above_hull"},
    annotation=f"{n_above_line:,} / {len(df_mp):,} = {n_above_line / len(df_mp):.1%} "
    f"MP materials with energy_above_hull - {e_decomp_enth_key}.clip(0) > 0.1",
)
fig.show()


# %% pull all single-element entries and filter for lowest energy per atom system for
# each thermo type to use as elemental reference energies
elem_ref_fields = [Key.mat_id, "chemsys", "formula_pretty", e_per_atom_key]
elem_ref_fields += ["energy_above_hull", thermo_type_key, "entries"]
docs = query_mp_api("materials/thermo", elem_ref_fields, nelements=1)


# %%
df_elem_refs = pd.DataFrame(docs).set_index(Key.mat_id, drop=False)
df_elem_refs[Key.atomic_number] = [Element(el).Z for el in df_elem_refs["chemsys"]]
df_elem_refs[potcar_spec_key] = [
    ", ".join(
        potcar["titel"]  # VASP's own (misspelled) POTCAR field name
        for potcar in next(iter(entry.values()))["parameters"]["potcar_spec"]
    )
    for entry in df_elem_refs["entries"]
]


# groupby element and take min energy per atom
df_elem_refs = df_elem_refs.sort_values(by=e_per_atom_key)
df_elem_refs = (
    df_elem_refs.groupby(["formula_pretty", thermo_type_key]).first().reset_index()
)


# %%
# one series per thermo type, points labeled by formula
fig = mv.scatter_plot(
    [
        {
            "x": df_thermo[Key.atomic_number],
            "y": df_thermo[e_per_atom_key],
            "label": thermo_type,
            "markers": "points",
            "point_ids": df_thermo[Key.mat_id].tolist(),
            "point_label": [{"text": text} for text in df_thermo["formula_pretty"]],
        }
        for thermo_type, df_thermo in df_elem_refs.groupby(thermo_type_key)
    ],
    x_axis={"label": Key.atomic_number},
    y_axis={"label": e_per_atom_key},
)
fig.show()
