"""Shared ASE optimizer and cell-filter resolution."""

from __future__ import annotations

from typing import TYPE_CHECKING, override

import numpy as np
from ase.filters import ExpCellFilter, FrechetCellFilter
from ase.optimize import BFGS, FIRE, LBFGS, GoodOldQuasiNewton
from ase.optimize.precon import PreconLBFGS
from ase.units import GPa

if TYPE_CHECKING:
    from ase import Atoms
    from ase.filters import Filter
    from ase.optimize.optimize import Optimizer


class CalculatorError(Exception):
    """A calculator's error in a line search, which would hide its own type."""


class ExpPreconLBFGS(PreconLBFGS):
    """ASE's PreconLBFGS with its exponential preconditioner for cells of any size.

    ASE turns the preconditioner off below 100 atoms, and its line search needs a
    calculator with free_energy if the cell relaxes. This one uses the energy.
    """

    def __init__(self, atoms: Atoms, logfile: str | None = None) -> None:
        """Take steps of up to 0.2 Å, ASE's limit for its other optimizers."""
        # a lone atom has no neighbors to move against, so ASE can't scale Exp to it
        precon = "Exp" if len(getattr(atoms, "atoms", atoms)) > 1 else None
        super().__init__(atoms, precon=precon, maxstep=0.2, logfile=logfile)
        # ASE's log and first line search would ask for free_energy if this were unset
        self.e1 = atoms.get_potential_energy(force_consistent=False)

    @override
    def func(self, x: np.ndarray) -> float:
        """Return the energy at flattened positions.

        ASE's line search takes any ValueError or RuntimeError, also a calculator's,
        for a step without a lower energy.
        """
        # a NaN energy or force makes the next trial step NaN, and the search never ends
        if not np.isfinite(x).all():
            raise FloatingPointError("NaN energy or forces in the line search")
        self._actual_atoms.set_positions(x.reshape(-1, 3))
        try:
            return self._actual_atoms.get_potential_energy(force_consistent=False)
        except (RuntimeError, ValueError) as exc:
            raise CalculatorError(f"{type(exc).__name__}: {exc}") from exc


class CachedFrechetCellFilter(FrechetCellFilter):
    """ASE's filter, computing its forces once per structure. Optimizers ask for them up
    to five times per step, which took longer than evaluating a fast model. Don't change
    its settings or the atoms' species, constraints or calculator after its first use.
    """

    _cached: tuple[tuple[object, ...], np.ndarray] | None = None

    @override
    def get_forces(self, **kwargs: object) -> np.ndarray:
        arrays = self.atoms.positions, self.atoms.cell.array, self.atoms.pbc
        key = (*(array.tobytes() for array in arrays), *kwargs.items())
        if self._cached is None or self._cached[0] != key:
            self._cached = key, super().get_forces(**kwargs)
        return self._cached[1].copy()


# supported structure optimizers and cell filters, keyed by their exact YAML names
OPTIMIZERS: dict[str, type[Optimizer]] = {
    "FIRE": FIRE,
    "BFGS": BFGS,
    "LBFGS": LBFGS,
    "PreconLBFGS": ExpPreconLBFGS,
    "GOQN": GoodOldQuasiNewton,
}
CELL_FILTERS: dict[str, type[Filter]] = {
    "FrechetCellFilter": CachedFrechetCellFilter,
    "ExpCellFilter": ExpCellFilter,
}
# struct_optimizer of models that relax structures with their own procedure: their
# calculator's relax(atoms) method updates atoms in place and returns the step count or
# (step count, converged)
CUSTOM_OPTIMIZER = "custom"
# cell-filter name for a fixed cell, so CLI args (strings) can request one
NO_CELL_FILTER = "none"


def resolve_optimizer(name: str) -> type[Optimizer]:
    """Resolve and validate an ASE optimizer name."""
    try:
        return OPTIMIZERS[name]
    except KeyError:
        raise ValueError(
            f"Unknown ASE optimizer {name!r}, choose from {sorted(OPTIMIZERS)}"
        ) from None


def resolve_cell_filter(name: str | None) -> type[Filter] | None:
    """Resolve and validate an ASE cell-filter name, None or 'none' = fixed cell."""
    if name is None or name == NO_CELL_FILTER:
        return None
    try:
        return CELL_FILTERS[name]
    except KeyError:
        raise ValueError(
            f"Unknown ASE cell filter {name!r}, choose from "
            f"{[*sorted(CELL_FILTERS), NO_CELL_FILTER]}"
        ) from None


def run_optimizer(
    optimizer: Optimizer,
    atoms: Atoms,
    *,
    max_force: float,
    max_stress: float | None,
    max_steps: int,
) -> bool:
    """Relax atoms until converged or out of steps, and return which it was.

    Without max_stress, ASE tests max_force (eV/Å) on all rows the optimizer sees,
    including a cell filter's. With it, max_force applies to the atoms and max_stress
    (GPa) to the largest stress component. If a line search finds no lower energy
    (noisy energies, or forces that aren't their gradient), the last accepted step
    counts as unconverged.
    """
    try:
        if max_stress is None:
            return bool(optimizer.run(fmax=max_force, steps=max_steps))
        for _ in optimizer.irun(fmax=0, steps=max_steps):  # fmax=0: ASE never stops
            force = np.linalg.norm(atoms.get_forces(), axis=1).max()
            stress = np.abs(atoms.get_stress()).max() / GPa
            if force < max_force and stress < max_stress:
                return True
    except RuntimeError as exc:
        if "linesearch failed" not in str(exc):
            raise
    return False
