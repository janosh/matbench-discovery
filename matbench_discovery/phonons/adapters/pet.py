"""PET-specific symmetrized force evaluation."""

from __future__ import annotations

from typing import TYPE_CHECKING

from matbench_discovery.phonons.adapters.standard import StandardPhononAdapter

if TYPE_CHECKING:
    from ase.calculators.calculator import Calculator

    from matbench_discovery.phonons.pipeline import PhononSettings


class PetPhononAdapter(StandardPhononAdapter):
    """Wrap PET in metatomic's rotational symmetrizer, which batches its internal
    rotational quadrature (settings.batch_size) on every ASE force call.
    """

    name = "pet"

    def prepare_calculator(
        self, calculator: Calculator, settings: PhononSettings
    ) -> Calculator:
        """Wrap a metatomic calculator in its rotational symmetrizer."""
        from metatomic_ase import SymmetrizedCalculator

        if isinstance(calculator, SymmetrizedCalculator):
            return calculator
        return SymmetrizedCalculator(
            calculator, batch_size=settings.batch_size, include_inversion=False
        )
