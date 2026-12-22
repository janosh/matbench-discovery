"""Formation and elemental reference energies of pymatgen entries."""

from collections.abc import Mapping, Sequence
from typing import Any

import pandas as pd
from pymatgen.core import Composition
from pymatgen.entries import Entry
from pymatgen.entries.computed_entries import ComputedEntry
from tqdm import tqdm

from matbench_discovery.enums import DataFiles


def get_elemental_ref_entries(entries: Sequence[Entry]) -> dict[str, Entry]:
    """Map each element in entries to its lowest-energy elemental entry.

    Raises:
        ValueError: If some elements are missing terminal reference entries.
    """
    elemental_ref_entries: dict[str, Entry] = {}
    elements: set[str] = set()
    for entry in tqdm(entries, desc="Finding elemental reference entries"):
        comp = entry.composition
        elements.update(map(str, comp))
        if comp.is_element:
            symbol = str(comp.elements[0])
            ref_entry = elemental_ref_entries.get(symbol)
            if ref_entry is None or entry.energy_per_atom < ref_entry.energy_per_atom:
                elemental_ref_entries[symbol] = entry

    if missing := elements - set(elemental_ref_entries):
        raise ValueError(f"Missing terminal entries: {missing}")

    return elemental_ref_entries


# contains all MP elemental reference entries to compute formation energies
# produced by get_elemental_ref_entries() in build_mp_reference_entries.py
mp_elemental_ref_entries = (
    pd.read_json(DataFiles.mp_elemental_ref_entries.path, typ="series")
    .map(ComputedEntry.from_dict)
    .to_dict()
)

# tested to agree with TRI's MP reference energies
# https://github.com/TRI-AMDD/CAMD/blob/1c965cba636/camd/utils/data.py#L134
mp_elemental_ref_energies = {
    elem: entry.energy_per_atom for elem, entry in mp_elemental_ref_entries.items()
}


def calc_energy_from_e_refs(
    entry: Entry | Mapping[str, Any] | str,
    ref_energies: Mapping[str, float],
    total_energy: float | None = None,
) -> float:
    """Energy per atom relative to reference states, in the units of the inputs.

    Args:
        entry (Entry | Mapping | str): A pymatgen Entry, a mapping with 'energy' and
            'composition' keys, or a formula whose energy is total_energy.
        ref_energies (Mapping[str, float]): Reference energies per atom: elemental ones
            (e.g. mp_elemental_ref_energies) for formation energies, those of isolated
            atoms for cohesive energies.
        total_energy (float | None): Total energy of the formula, only used with one.

    Returns:
        float: Energy per atom relative to references.

    Raises:
        ValueError: If a formula has no total_energy or an element no reference energy.
    """
    if isinstance(entry, Entry):
        energy, comp = entry.energy, entry.composition
    elif isinstance(entry, Mapping):
        energy, comp = entry["energy"], Composition(entry["composition"])
    elif total_energy is None:
        raise ValueError(f"total_energy is required with a formula, got {entry!r}")
    else:
        energy, comp = total_energy, Composition(entry)

    if missing_refs := set(map(str, comp)) - set(ref_energies):
        raise ValueError(f"Missing reference energies for elements: {missing_refs}")

    e_ref = sum(ref_energies[str(el)] * amt for el, amt in comp.items())

    return (energy - e_ref) / comp.num_atoms
