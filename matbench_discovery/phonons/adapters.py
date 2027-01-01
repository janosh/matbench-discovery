"""Model-specific calculator setup and FC3 force evaluation for the kappa pipeline."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from matbench_discovery.calculators import CalcModel
from matbench_discovery.phonons import thermal_conductivity as ltc

if TYPE_CHECKING:
    import numpy as np
    from ase import Atoms
    from ase.calculators.calculator import Calculator
    from phono3py.api_phono3py import Phono3py

    from matbench_discovery.phonons.pipeline import PhononSettings


def serial_fc3(
    phono3py: Phono3py,
    calculator: Calculator,
    _settings: PhononSettings,
    max_evaluations: int | None,
) -> np.ndarray:
    """Evaluate FC3 displacements with one ASE force call each."""
    return ltc.calc_fc3_set(
        phono3py, ltc.ase_batch_forces(calculator), max_evaluations=max_evaluations
    )


@dataclass(frozen=True)
class PhononAdapter:
    """The steps of the shared kappa flow that some model families replace."""

    # stored in run manifests, whose shards only merge under the same name
    name: str = "standard"
    prepare_calculator: Callable[[Calculator, PhononSettings], Calculator] = (
        lambda calculator, _settings: calculator
    )
    # must assign the returned forces to phono3py.forces: produce_fc3 runs right after
    calc_fc3: Callable[
        [Phono3py, Calculator, PhononSettings, int | None], np.ndarray
    ] = serial_fc3


def without_training_scaler(
    calculator: Calculator, _settings: PhononSettings
) -> Calculator:
    """Disable a fairchem checkpoint trainer's training-only force scaling."""
    if hasattr(trainer := getattr(calculator, "trainer", None), "scaler"):
        trainer.scaler = None
    return calculator


def rotationally_symmetrized(
    calculator: Calculator, settings: PhononSettings
) -> Calculator:
    """Wrap PET in metatomic's rotational symmetrizer, which batches its internal
    rotational quadrature (settings.batch_size) on every ASE force call.
    """
    from metatomic_ase import SymmetrizedCalculator

    return SymmetrizedCalculator(
        calculator, batch_size=settings.batch_size, include_inversion=False
    )


def atomicflow_fc3(
    phono3py: Phono3py,
    calculator: Calculator,
    settings: PhononSettings,
    max_evaluations: int | None,
) -> np.ndarray:
    """Batch displaced supercells while reusing the frozen trunk weights."""
    import torch

    atomicflow: Any = calculator  # ASE's Calculator type has no batched method
    batch_size = settings.batch_size
    if settings.max_atoms_per_batch is not None:
        batch_size = max(settings.max_atoms_per_batch // len(phono3py.supercell), 1)
    with torch.inference_mode(mode=False), torch.nn.utils.parametrize.cached():
        return ltc.calc_fc3_set(
            phono3py,
            atomicflow.predict_forces_batch,
            batch_size=batch_size,
            max_evaluations=max_evaluations,
        )


def equflash_fc3(
    phono3py: Phono3py,
    calculator: Calculator,
    settings: PhononSettings,
    max_evaluations: int | None,
) -> np.ndarray:
    """Evaluate EquFlash FC3 displacement graphs in GPU batches."""
    from fairchem.core.preprocessing import AtomsToGraphs
    from torch_geometric.data import Batch

    n_atoms = len(phono3py.supercell)
    graph_converter = AtomsToGraphs(r_edges=False)
    equflash: Any = calculator  # ASE's Calculator type has no trainer
    trainer = equflash.trainer

    def evaluate_batch(batch_atoms: list[Atoms]) -> np.ndarray:
        """Evaluate one EquFlash displacement batch through its trainer."""
        graphs = [graph_converter.convert(atoms) for atoms in batch_atoms]
        graph_batch = Batch.from_data_list(graphs).to(trainer.device)
        outputs = trainer.predict(graph_batch, per_image=False, disable_tqdm=True)
        return outputs["forces"].detach().cpu().numpy().reshape(-1, n_atoms, 3)

    batch_size = settings.batch_size
    if settings.max_atoms_per_batch is not None:
        batch_size = max(settings.max_atoms_per_batch // n_atoms, 1)
    return ltc.calc_fc3_set(
        phono3py, evaluate_batch, batch_size=batch_size, max_evaluations=max_evaluations
    )


def get_phonon_adapter(model: CalcModel) -> PhononAdapter:
    """Return a model family's adapter, the plain ASE one unless listed here."""
    if model == "atomicflow":
        return PhononAdapter("atomicflow", calc_fc3=atomicflow_fc3)
    if model == "pet_oam_xl_1_0_0":
        return PhononAdapter("pet", prepare_calculator=rotationally_symmetrized)
    if model.startswith("equflash"):
        return PhononAdapter("equflash", calc_fc3=equflash_fc3)
    if model.startswith(("eqv2_", "esen_", "equiformer_v3_")):
        return PhononAdapter("fairchem", prepare_calculator=without_training_scaler)
    return PhononAdapter()
