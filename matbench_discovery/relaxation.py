"""Shared ASE optimizer and cell-filter resolution."""

from __future__ import annotations

from typing import TYPE_CHECKING

from ase.filters import ExpCellFilter, FrechetCellFilter
from ase.optimize import BFGS, FIRE, LBFGS, GoodOldQuasiNewton

if TYPE_CHECKING:
    from ase.filters import Filter
    from ase.optimize.optimize import Optimizer


# supported structure optimizers and cell filters, keyed by their exact YAML names
OPTIMIZERS: dict[str, type[Optimizer]] = {
    "FIRE": FIRE,
    "BFGS": BFGS,
    "LBFGS": LBFGS,
    "GOQN": GoodOldQuasiNewton,
}
CELL_FILTERS: dict[str, type[Filter]] = {
    "FrechetCellFilter": FrechetCellFilter,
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
