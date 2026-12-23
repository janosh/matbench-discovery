"""Calculate MLFF pair-repulsion curves for diatomic molecules.

Thanks to Tamas Stenczel who first did this type of PES smoothness and physicality
analysis in https://github.com/stenczelt/MACE-MP-work for the MACE-MP paper
https://arxiv.org/abs/2401.00096 (see fig. 56).
"""

from collections.abc import Sequence

from ase import Atoms
from ase.calculators.calculator import Calculator
from tqdm import tqdm

HOMO_NUCLEAR_KEY = "homo-nuclear"
BOX_SIZE = 50.0  # Å
# one curve's distances/energies/forces lists, keyed by formula in DiatomicResults
CurveDict = dict[str, list[float | list[list[float]]]]
DiatomicResults = dict[str, CurveDict]


def generate_diatomics(symbol: str, distances: Sequence[float]) -> list[Atoms]:
    """Build homonuclear dimers along x, centered in a large cubic cell.

    A large periodic box (rather than ``pbc=False`` with no cell) is used so calculators
    that require an invertible cell matrix (graph MLIPs like CHGNet, eqnorm, TACE, which
    otherwise raise "box matrix is not invertible" / "Singular matrix") work. The box is
    large enough that periodic images don't interact within any short-range MLIP cutoff,
    so energies/forces match the isolated-molecule values.
    """
    center = BOX_SIZE / 2
    if (max_dist := max(distances)) >= center:
        raise ValueError(
            f"{max_dist=:.3f} Å must be < BOX_SIZE/2 = {center} Å, else periodic "
            "images give a wrong min-image distance"
        )
    return [
        Atoms(
            f"{symbol}2",
            positions=[[center, center, center], [center + dist, center, center]],
            cell=[BOX_SIZE] * 3,
            pbc=True,
        )
        for dist in distances
    ]


def calc_diatomic_curves(
    symbols: Sequence[str], calculator: Calculator, distances: Sequence[float]
) -> DiatomicResults:
    """Predict each element's dimer energies and forces at the given distances.

    Curves of elements the calculator doesn't support are left empty.
    """
    results: DiatomicResults = {}
    for symbol in (pbar := tqdm(symbols)):
        formula = f"{symbol}-{symbol}"
        pbar.set_description(f"{formula} diatomic curve")
        dimers = generate_diatomics(symbol, distances)
        energies, forces = [], []
        try:
            for atoms in dimers:
                energies.append(calculator.get_potential_energy(atoms))
                forces.append(calculator.get_forces(atoms).tolist())
        except (ValueError, RuntimeError, KeyError, AssertionError) as exc:
            # elements outside a model's training set (EMT's supported metals, GRACE's
            # asserted element list, ...) raise here; skip that pair's curve rather than
            # aborting the whole sweep
            print(f"{formula} failed: {exc!r}")
            energies, forces = [], []
        results[formula] = {
            "distances": list(distances),
            "energies": energies,
            "forces": forces,
        }
    return results
