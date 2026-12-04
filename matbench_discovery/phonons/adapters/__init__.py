"""Central dispatch for standard and backend-specific kappa adapters."""

from __future__ import annotations

from matbench_discovery.calculators import CalcModel
from matbench_discovery.phonons.adapters.standard import (
    FairchemPhononAdapter,
    StandardPhononAdapter,
)


def get_phonon_adapter(model: CalcModel) -> StandardPhononAdapter:
    """Instantiate the custom adapter for a model or the standard ASE adapter."""
    if model == "pet_oam_xl_1_0_0":
        from matbench_discovery.phonons.adapters.pet import PetPhononAdapter

        return PetPhononAdapter()
    if model.startswith("equflash"):
        from matbench_discovery.phonons.adapters.equflash import EquFlashPhononAdapter

        return EquFlashPhononAdapter()
    if model.startswith(("eqv2_", "esen_", "equiformer_v3_")):
        return FairchemPhononAdapter()
    return StandardPhononAdapter()
