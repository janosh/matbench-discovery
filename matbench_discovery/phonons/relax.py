"""Symmetry-aware ASE relaxation run before the PhononDB phonon calculations."""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np
from ase.constraints import FixSymmetry

from matbench_discovery.relaxation import resolve_cell_filter, resolve_optimizer

if TYPE_CHECKING:
    from ase import Atoms
    from ase.calculators.calculator import Calculator

    from matbench_discovery.phonons.pipeline import PhononSettings

NO_TILT_MASK = [True, True, True, False, False, False]


@dataclass(frozen=True)
class RelaxationResult:
    """A relaxed structure and its symmetry/convergence metadata."""

    atoms: Atoms
    initial_spg_num: int
    final_spg_num: int
    max_stress: np.ndarray | None
    reached_max_steps: bool
    n_steps: int
    redirected_to_symmetry: bool = False


def max_abs_stress(atoms: Atoms) -> np.ndarray:
    """Largest absolute normal and shear Voigt stress components (eV/Å³).

    Absolute values so a large compressive (negative) stress isn't reported as ~0.
    """
    return np.abs(atoms.get_stress()).reshape((2, 3)).max(axis=1)


def space_group_number(atoms: Atoms, symprec: float) -> int:
    """Detect an ASE structure's space-group number with Moyo."""
    from moyopy import MoyoDataset
    from moyopy.interface import MoyoAdapter

    return int(MoyoDataset(MoyoAdapter.from_atoms(atoms), symprec=symprec).number)


def run_optimizer(
    atoms: Atoms, settings: PhononSettings, *, no_tilt: bool, log_file: str | None
) -> int:
    """Run the configured ASE optimizer on atoms (in the configured cell filter, tilts
    masked if no_tilt) and return its step count.
    """
    # Any: ASE's filters and optimizers accept more types than they are annotated with
    filter_class: Any = resolve_cell_filter(settings.cell_filter)
    target = (
        atoms
        if filter_class is None
        else filter_class(atoms, mask=NO_TILT_MASK if no_tilt else None)
    )
    if log_file:
        os.makedirs(os.path.dirname(log_file) or ".", exist_ok=True)
    optimizer = resolve_optimizer(settings.struct_optimizer)(target, logfile=log_file)
    optimizer.run(fmax=settings.max_force, steps=settings.max_steps)
    return int(optimizer.get_number_of_steps())


def relax_structure(
    atoms: Atoms,
    calculator: Calculator,
    settings: PhononSettings,
    *,
    log_file: str | None = None,
) -> RelaxationResult:
    """Relax atoms with the configured ASE optimizer and filter.

    Two-stage mode runs the (symmetry-constrained) relaxation without cell tilts, then
    again unconstrained, keeping the stage-1 geometry if stage 2 changes the symmetry.
    """
    initial_spg_num = space_group_number(atoms, settings.symprec)
    if settings.relaxation_mode == "none" or settings.max_steps == 0:
        return RelaxationResult(
            atoms=atoms,
            initial_spg_num=initial_spg_num,
            final_spg_num=initial_spg_num,
            max_stress=None,
            reached_max_steps=False,
            n_steps=0,
        )
    two_stage = settings.relaxation_mode == "two-stage"
    log_stem, log_suffix = os.path.splitext(log_file or "")
    atoms.calc = calculator
    if settings.enforce_relax_symm:
        atoms.set_constraint(FixSymmetry(atoms, symprec=settings.relax_symprec))
    n_steps = run_optimizer(
        atoms,
        settings,
        no_tilt=two_stage or settings.enforce_relax_symm,
        log_file=f"{log_stem}-stage1{log_suffix}"
        if log_file and two_stage
        else log_file,
    )
    final_spg_num = space_group_number(atoms, settings.symprec)
    max_stress = max_abs_stress(atoms)
    reached_max_steps = n_steps >= settings.max_steps
    redirected = False

    if two_stage:
        stage1_atoms = atoms.copy()
        atoms.constraints = None
        stage2_steps = run_optimizer(
            atoms,
            settings,
            no_tilt=True,
            log_file=f"{log_stem}-stage2{log_suffix}" if log_file else None,
        )
        n_steps += stage2_steps
        reached_max_steps |= stage2_steps >= settings.max_steps
        stage2_spg_num = space_group_number(atoms, settings.symprec)
        redirected = settings.enforce_relax_symm and stage2_spg_num != final_spg_num
        if redirected:
            atoms = stage1_atoms
        else:
            final_spg_num, max_stress = stage2_spg_num, max_abs_stress(atoms)

    atoms.calc = None
    atoms.constraints = None
    return RelaxationResult(
        atoms=atoms,
        initial_spg_num=initial_spg_num,
        final_spg_num=final_spg_num,
        max_stress=max_stress,
        reached_max_steps=reached_max_steps,
        n_steps=n_steps,
        redirected_to_symmetry=redirected,
    )
