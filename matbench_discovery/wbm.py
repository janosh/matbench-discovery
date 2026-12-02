"""Conversions from WBM source entries into benchmark reference data."""

from collections.abc import Sequence
from typing import Any

import pandas as pd
from pymatgen.entries.compatibility import MaterialsProject2020Compatibility
from pymatgen.entries.computed_entries import ComputedStructureEntry
from tqdm import tqdm

from matbench_discovery.enums import Key
from matbench_discovery.formation_energy import mp_elemental_ref_energies

# The published WBM formation-energy calculation used elemental energies to 4 decimals:
# https://github.com/janosh/matbench-discovery/blob/a7f693d1/matbench_discovery/energy.py#L74-L77
WBM_ELEMENTAL_REF_ENERGIES = {
    element: round(energy, 4) for element, energy in mp_elemental_ref_energies.items()
}

# The 524 WBM materials (502 + 22) with |e_form_per_atom_wbm| > 5 eV/atom that
# scripts/data/compile_wbm_test_set.py drops from the test set, as step: numbers of
# their wbm-<step>-<number> IDs. Prediction files of the earliest models (BOWSR, MEGNet,
# Voronoi RF, Wrenformer) predate that cut and still contain them.
_WBM_EXCLUDED_NUMBERS = {
    1: (
        "472 473 3065 3066 3067 3068 3069 3070 3071 3072 3073 3074 3822 3823 3824 "
        "3825 3826 3949 3950 3951 3952 5599 5600 5601 5602 5603 6130 6131 6132 6133 "
        "6595 6596 9173 9174 9175 9176 9611 9612 9613 9614 9615 9616 9617 9618 9619 "
        "9620 9621 9622 9623 9624 9625 9697 9698 9864 9865 9866 9867 12142 12143 "
        "12144 12145 12146 12855 12856 12857 12858 12924 12925 12926 12927 12928 "
        "12929 14432 14433 14434 14435 14436 14437 14609 14610 14611 14612 14613 "
        "14658 14659 14660 14661 14662 14697 14698 14699 14700 18092 18093 18094 "
        "18095 18096 18097 18098 18099 18100 18101 18102 19132 19133 19134 19135 "
        "19136 19137 19138 19228 19229 20176 20177 21612 21613 21614 21640 21641 "
        "21685 21686 21687 21688 21939 22423 22424 22425 22426 22427 22428 22429 "
        "22430 22431 22432 22433 22434 22504 22505 22506 22507 23210 23211 23212 "
        "23213 23214 23215 23216 23217 23218 23219 23220 23221 23222 23223 23224 "
        "23344 23345 23346 23347 23348 23349 26823 26824 26825 26826 26827 26828 "
        "28837 28838 28839 28840 28841 28842 28843 28844 28845 28846 28847 28848 "
        "30013 30014 30015 30016 30017 30018 30019 30020 30021 30216 33820 34234 "
        "34235 34236 34237 34238 34265 34266 34267 34268 36177 36178 36179 36180 "
        "36181 36182 36183 36184 36185 36186 36187 36188 36317 36318 36319 36320 "
        "36321 44874 44875 46489 46490 46571 46572 46573 46574 46575 46576 46577 "
        "47229 47230 47231 47232 47233 47240 47268 47269 47270 47324 47325 47326 "
        "47327 47328 47575 47576 47577 47578 47579 47580 47581 47582 47610 47611 "
        "48183 48184 48185 48186 48187 48188 48604 48605 48606 48607 48608 50884 "
        "50885 50886 50887 50888 50889 50890 50891 51014 51113 51114 52185 52186 "
        "52187 52188 52189 52190 53128 53129 53130 53131 53132 53133 53134 53135 "
        "53136 53137 55902 55903 56058 56059 56060 56517 56518 56519 56520 56521 "
        "56522 56523 56524 56955 56956 56957 56958 56959 56960 57056 57057 57058 "
        "57059 57117 57118 57119 57120 57121 57720 57723 57724 57725 57726 57727 "
        "57728 58782 58783 58784 58785 58786 58787 58788 58896 58897 58898 58899 "
        "58900 58901 58902 58903 58904 59623 59624 59625 59626 59627 59628 59629 "
        "59674 59675 59676 59677 60075 60076 60077 60078 60079 60080 60127 60128 "
        "60129 60130 60131 60132 61315 61316 61317 61318 61319 61320 61321 61322 "
        "61323 61324 61325 61326 61327 61328 61329 61845 61846 61847 61848 "
    ),
    2: (
        "378 379 3586 3587 7172 9577 12269 12270 12271 12875 12876 12929 12930 12931 "
        "14735 14867 14994 14995 18284 18285 18286 18287 18288 18289 18290 19386 "
        "22315 22834 22835 22836 23536 28322 31233 33254 37601 40202 43529 45320 "
        "45321 50528 51033 51034 51035 52489 52799 "
    ),
    3: (
        "5675 5676 5677 17974 17975 17976 17977 17978 17979 19049 27218 27219 27220 "
        "27221 27222 27223 27224 27225 27226 29428 33466 34683 34684 34685 43014 "
        "43015 43016 43017 43018 43019 47223 50025 50026 50027 60751 61026 62312 "
        "62313 63431 65605 73431 75234 78740 78741 78742 "
    ),
    4: (
        "2940 2941 8873 9911 12863 16579 21828 21829 30470 30471 31543 36372 38493 "
        "40056 "
    ),
    5: (
        "934 1575 3691 3903 4345 4931 4932 5347 5348 5349 5971 6140 8250 8251 9121 "
        "9211 10486 10659 11293 11829 13251 13254 13547 13548 14054 14595 14741 15124 "
        "15125 15126 17974 17975 19119 19215 20581 20844 21893 22190 "
    ),
}
WBM_EXCLUDED_IDS = frozenset(
    f"wbm-{step}-{number}"
    for step, numbers in _WBM_EXCLUDED_NUMBERS.items()
    for number in numbers.split()
)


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


def unique_wbm_prototypes(summary: pd.DataFrame, mp_prototypes: pd.Series) -> pd.Series:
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
