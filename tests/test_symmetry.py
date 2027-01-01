"""Tests for crystal symmetry analysis helpers."""

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest
from pymatgen.core import Lattice, Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from matbench_discovery import symmetry, symmetry_files
from matbench_discovery.enums import Key


@pytest.fixture
def cubic_struct() -> Structure:
    """Body-centered cubic Si cell."""
    lattice = Lattice.cubic(4.2)
    return Structure(lattice, ["Si", "Si"], [[0, 0, 0], [0.5, 0.5, 0.5]])


@pytest.fixture
def tetragonal_struct() -> Structure:
    """Tetragonal TiO2 cell."""
    lattice = Lattice.tetragonal(a=4, c=6)
    coords = [[0, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0.5]]
    return Structure(lattice, ["Ti", "O", "O"], coords)


@pytest.fixture
def monoclinic_struct() -> Structure:
    """Monoclinic PO4 cell."""
    lattice = Lattice.monoclinic(a=5, b=4, c=6, beta=100)
    x1 = [0, 0, 0]
    x2 = [0.25, 0.25, 0.25]
    x3 = [0.75, 0.75, 0.25]
    x4 = [0.25, 0.75, 0.75]
    x5 = [0.75, 0.25, 0.75]
    return Structure(lattice, ["P", "O", "O", "O", "O"], [x1, x2, x3, x4, x5])


def test_read_write_symmetry_files(tmp_path: Path) -> None:
    """Keep ordered IDs, extra fields, nulls, signed zero and hard-to-parse floats."""
    space_groups = {1e-2: 225, 1e-5: 2}
    analyses = {
        prec: pd.DataFrame(
            dict(
                symprec=[prec, prec],
                spg_num=[space_group, 1],
                extra=["000023", "NULL"],
                structure_rmsd_vs_dft=[0.010000000000000002, np.nan],
                max_pair_dist=[-0.0, np.nan],
            ),
            index=pd.Index(["wbm-1-2", "wbm-1-1"], name="material_id"),
        )
        for prec, space_group in space_groups.items()
    }

    with pytest.raises(ValueError, match=r"Expected a \.parquet"):
        symmetry_files.write_symmetry_file(analyses, f"{tmp_path}/analysis.csv")
    dest = f"{tmp_path}/analysis.parquet"
    symmetry_files.write_symmetry_file(analyses, dest)
    with pq.ParquetFile(dest) as parquet:
        group = parquet.metadata.row_group(0)
        for field in ("material_id", "structure_rmsd_vs_dft"):
            assert group.column(parquet.schema.names.index(field)).has_offset_index
    pairs = [
        f"{key}@symprec={prec}"
        for key in ("symprec", "spg_num", "extra")
        for prec in ("1e-2", "1e-5")
    ]
    assert pq.read_schema(dest).names == [
        "material_id",
        *pairs,
        "structure_rmsd_vs_dft",
        "max_pair_dist",
    ]
    for prec, analysis in analyses.items():
        frame = symmetry_files.read_symmetry_file(dest, prec)
        # exact values, dtypes, NaNs and row order; only the sign of zero needs a check
        pd.testing.assert_frame_equal(analysis, frame, check_exact=True)
        assert np.signbit(frame["max_pair_dist"].iloc[0])

    # files with exchanged precisions are never scored
    table = pq.read_table(dest)
    swapped = table.rename_columns({pairs[0]: pairs[1], pairs[1]: pairs[0]})
    for broken, error in (
        (swapped, "paired symmetry columns"),
        (swapped.select(table.column_names), "symprec=1e-2 in every row"),
    ):
        pq.write_table(broken, dest)
        with pytest.raises(ValueError, match=error):
            symmetry_files.read_symmetry_file(dest, 1e-2)


@pytest.mark.parametrize(
    ("field", "replacement", "error"),
    [
        ("symprec", [1e-5, 1e-2], "symprec=1e-5"),
        ("material_id", ["a", "a"], "unique non-null"),
        ("material_id", ["a", ""], "unique non-null"),
        ("material_id", ["b", "a"], "differing 'material_id'"),
        ("structure_rmsd_vs_dft", [-0.0, 0.1], "differing 'structure_rmsd_vs_dft'"),
        ("structure_rmsd_vs_dft", [0.0, 0.10000000000000002], "differing"),
    ],
)
def test_invalid_symmetry_pair(
    field: str, replacement: list[str] | list[float], error: str, tmp_path: Path
) -> None:
    """Inconsistent pairs must fail before replacing an existing artifact."""
    data = pd.DataFrame(dict(material_id=["a", "b"], structure_rmsd_vs_dft=[0.0, 0.1]))
    strict = data.assign(symprec=1e-5)
    strict[field] = replacement
    frames = {
        1e-2: data.assign(symprec=1e-2).set_index("material_id"),
        1e-5: strict.set_index("material_id"),
    }
    dest = tmp_path / "analysis.parquet"
    dest.write_bytes(b"untouched")
    with pytest.raises(ValueError, match=error):
        symmetry_files.write_symmetry_file(frames, str(dest))
    assert dest.read_bytes() == b"untouched"


def test_analyze_symmetry_multiple_structures(
    cubic_struct: Structure,
    tetragonal_struct: Structure,
    monoclinic_struct: Structure,
) -> None:
    """Space group numbers, symbols and operation counts for three lattice types."""
    structures = {
        "cubic": cubic_struct,
        "tetragonal": tetragonal_struct,
        "monoclinic": monoclinic_struct,
    }
    df_sym = symmetry.analyze_symmetry(structures)

    assert len(df_sym) == 3
    assert list(df_sym[Key.spg_num]) == [229, 47, 3]
    # columns of each geo-opt symmetry analysis
    assert list(df_sym) == [
        Key.spg_num,
        Key.hall_num,
        Key.international_spg_name,
        Key.wyckoff_symbols,
        Key.n_sym_ops,
        Key.hall_symbol,
        Key.symprec,
        Key.angle_tolerance,
    ]
    assert list(df_sym[Key.n_sym_ops]) == [96, 8, 2]
    assert list(df_sym[Key.international_spg_name]) == ["I m -3 m", "P m m m", "P 2"]
    # Hall symbols are the setting-specific symbols, not the international short names
    assert df_sym[Key.hall_symbol].iloc[0] == "-I 4 2 3"
    assert df_sym[Key.hall_num].iloc[0] == 529
    # spglib's origin choice, moyopy's default would give 526
    diamond = Structure.from_spacegroup("Fd-3m", Lattice.cubic(5), ["C"], [[0] * 3])
    df_sym = symmetry.analyze_symmetry({"diamond": diamond})
    assert df_sym[Key.hall_num].tolist() == [525]
    # an atom 0.003 A off the cell center is only noticed by the strict precision
    coords = [[0] * 3, [0.501, 0.5, 0.5]]
    off_center = {"off-center": Structure(Lattice.cubic(3), ["Na", "Cl"], coords)}
    for symprec, spg_num in ((1e-2, 221), (1e-5, 99)):
        df_sym = symmetry.analyze_symmetry(off_center, symprec=symprec)
        assert df_sym[Key.spg_num].tolist() == [spg_num]


def test_structure_distances() -> None:
    """Displacements up to one atomic length scale are measured. A cell expanded by 30%
    matches nothing, where rescaling it would give a perfect score.
    """
    species, center = ["Na", "Cl"], [[0] * 3, [0.5] * 3]
    preds = {
        "expanded": Structure(Lattice.cubic(3.9), species, center),
        "moved": Structure(Lattice.cubic(3), species, [[0] * 3, [0.5, 0, 0]]),
    }
    refs = dict.fromkeys(preds, Structure(Lattice.cubic(3), species, center))
    # half of the 1.5 * sqrt(2) A between the sites, over the cube root of 13.5 A^3
    rmsd = 0.75 * 2**0.5 / 13.5 ** (1 / 3)
    distances = symmetry.structure_distances(preds, refs)
    assert distances.T.to_dict("list") == {
        "expanded": pytest.approx([np.nan] * 2, nan_ok=True),
        "moved": pytest.approx([rmsd] * 2),
    }


def test_pred_vs_ref_struct_symmetry(tetragonal_struct: Structure) -> None:
    """Symmetry diffs use ML minus DFT, RMSD is measured, and columns survive."""
    key = "structure"
    pred_struct = tetragonal_struct.copy()
    # displace one O off its Wyckoff site: lowers symmetry and gives a nonzero RMSD
    pred_struct.translate_sites([1], [0.05, 0.02, 0.01], frac_coords=False)
    df_ml = symmetry.analyze_symmetry({key: pred_struct})
    df_dft = symmetry.analyze_symmetry({key: tetragonal_struct})
    df_ml_in = df_ml.assign(**{Key.structure: [pred_struct]})
    df_dft_in = df_dft.assign(**{Key.structure: [tetragonal_struct]})

    # must use same keys for both structures to match them in RMSD calculation
    cols_in = list(df_ml_in)
    df_compared = symmetry.pred_vs_ref_struct_symmetry(
        df_ml_in,
        df_dft_in,
        symmetry.structure_distances({key: pred_struct}, {key: tetragonal_struct}),
    )
    assert list(df_ml_in) == cols_in  # returns a copy, input left unchanged

    spg_ml, spg_dft = df_ml[Key.spg_num].iloc[0], df_dft[Key.spg_num].iloc[0]
    assert spg_dft == 47
    assert spg_ml != spg_dft
    assert df_compared[Key.spg_num_diff].iloc[0] == spg_ml - spg_dft
    n_ops_ml, n_ops_dft = (
        df_ml[Key.n_sym_ops].iloc[0],
        df_dft[Key.n_sym_ops].iloc[0],
    )
    assert n_ops_ml < n_ops_dft == 8
    assert df_compared[Key.n_sym_ops_diff].iloc[0] == n_ops_ml - n_ops_dft
    assert 0 < df_compared[Key.structure_rmsd_vs_dft].iloc[0] < 0.1

    # IDs without a DFT reference keep their row with missing RMSD and max distance
    preds = {key: pred_struct, "pred-only": tetragonal_struct}
    df_partial = symmetry.pred_vs_ref_struct_symmetry(
        symmetry.analyze_symmetry(preds),
        df_dft,
        symmetry.structure_distances(preds, {key: tetragonal_struct}),
    )
    rms_cols = [Key.structure_rmsd_vs_dft, Key.max_pair_dist]
    assert (df_partial[rms_cols].dtypes == "float64").all()
    assert df_partial.loc["pred-only", rms_cols].isna().all()
    assert (
        df_partial.loc[key, rms_cols].tolist()
        == df_compared.loc[key, rms_cols].tolist()
    )
    with pytest.raises(ValueError, match=r"IDs like \['pred-only'\]"):
        symmetry.structure_distances({"pred-only": pred_struct}, {key: pred_struct})
    # all input columns survive in order, followed by the compared ones
    diff_cols = [Key.spg_num_diff, Key.n_sym_ops_diff]
    assert list(df_compared) == [*cols_in, *diff_cols, *rms_cols]


def test_geo_opt_relaxed_boundary_cell() -> None:
    """A relaxed WBM lattice on a Niggli boundary matches itself with zero RMSD."""
    lattice = [
        [3.5162634007, 1.7628e-6, -1.02026e-5],
        [-5.28446e-5, 8.4037724935, 4.8518887469],
        [-2.1294e-6, 3.8997e-6, 9.7038417713],
    ]
    structures = {
        "boundary": Structure(lattice, ["Si", "O"], [[0, 0, 0], [0.25, 0.26, 0.2]])
    }
    summary = symmetry.analyze_symmetry(structures)
    result = symmetry.pred_vs_ref_struct_symmetry(
        summary, summary, symmetry.structure_distances(structures, structures)
    )
    # exactly 0 on macOS, 4.2e-17 on Linux CI (BLAS round-off, below f64 eps 2.2e-16);
    # a boundary mismatch gives None or a large RMSD
    rmsd = result.loc["boundary", Key.structure_rmsd_vs_dft]
    assert rmsd == pytest.approx(0, abs=1e-14)


@pytest.mark.parametrize(
    ("bad_input", "exc_type", "match"),
    [
        (
            Structure(Lattice.cubic(4), ["Na", "Cl"], np.zeros((2, 3))),
            ValueError,
            "symmetry search failed",
        ),
        ("not a structure", TypeError, None),  # moyopy raises; its wording is not ours
    ],
)
def test_analyze_symmetry_failure_names_structure(
    cubic_struct: Structure,
    bad_input: Structure | str,
    exc_type: type[Exception],
    match: str | None,
) -> None:
    """Search failures and non-structure inputs raise with a note naming the ID."""
    structures: dict[str, Any] = {"ok": cubic_struct, "bad": bad_input}
    with pytest.raises(exc_type, match=match) as exc_info:
        symmetry.analyze_symmetry(structures, pbar=False)
    assert exc_info.value.__notes__ == [f"{Key.mat_id}='bad'"]


@pytest.mark.parametrize("cell", ["supercell", "primitive"])
def test_analyze_symmetry_is_cell_choice_invariant(
    cubic_struct: Structure, cell: str
) -> None:
    """Supercells and primitive cells keep the conventional cell's space group."""
    other_struct = (
        cubic_struct * (2, 2, 2)
        if cell == "supercell"
        else SpacegroupAnalyzer(cubic_struct).get_primitive_standard_structure()
    )
    df_conventional = symmetry.analyze_symmetry({"conventional": cubic_struct})
    df_other = symmetry.analyze_symmetry({cell: other_struct})
    for df_sym, mat_id in ((df_conventional, "conventional"), (df_other, cell)):
        assert df_sym.index.name == Key.mat_id
        assert df_sym.index.tolist() == [mat_id]
        # space group name is a property of the lattice, not of the cell choice
        assert df_sym[Key.international_spg_name].iloc[0] == "I m -3 m"

    cols_to_drop = [  # columns that depend on the cell choice
        Key.wyckoff_symbols,
        Key.n_sym_ops,
    ]
    df_other.index = df_conventional.index
    pd.testing.assert_frame_equal(
        df_conventional.drop(columns=cols_to_drop),
        df_other.drop(columns=cols_to_drop),
        check_index_type=False,
    )


def test_analyze_symmetry_with_ase_atoms(cubic_struct: Structure) -> None:
    """ASE Atoms give the right symmetry and match equivalent pymatgen Structures."""
    from ase import Atoms
    from ase.spacegroup import crystal

    atoms = crystal("Cu", [(0, 0, 0)], spacegroup=225, cellpar=[3.6] * 3 + [90] * 3)
    assert isinstance(atoms, Atoms)

    pbar_kwargs = {"disable": True}
    df_ase = symmetry.analyze_symmetry({"ase": atoms}, pbar=pbar_kwargs)
    assert pbar_kwargs == {"disable": True}  # caller's dict is not mutated

    assert df_ase.index.tolist() == ["ase"]
    assert df_ase.index.name == Key.mat_id
    fcc_row = df_ase.loc["ase"]
    # conventional 4-atom fcc cell: 48 point ops x 4 centering translations
    assert fcc_row[Key.spg_num] == 225
    assert fcc_row[Key.international_spg_name] == "F m -3 m"
    assert fcc_row[Key.hall_symbol] == "-F 4 2 3"
    assert fcc_row[Key.n_sym_ops] == 192
    assert fcc_row[Key.wyckoff_symbols] == ["a"] * 4

    df_mixed = symmetry.analyze_symmetry({"pmg": cubic_struct, "ase": atoms})
    assert df_mixed.index.tolist() == ["pmg", "ase"]
    assert df_mixed[Key.spg_num].tolist() == [229, 225]

    # should give same results for Structure and equivalent Atoms
    df_struct = symmetry.analyze_symmetry({"struct": cubic_struct})
    df_atoms = symmetry.analyze_symmetry({"atoms": cubic_struct.to_ase_atoms()})
    df_struct.index = df_atoms.index
    pd.testing.assert_frame_equal(df_struct, df_atoms)
