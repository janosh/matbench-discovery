"""AtomicFlow WBM discovery and geometry optimization, per discussion #433.

Run `uv run scripts/test_atomicflow_discovery.py` from the repo root.
Add --dry-run for four crystals or --limit N for a sample. The model performs
two macro steps and three refinement steps before the terminal energy readout.
"""

# /// script
# requires-python = ">=3.14"
# dependencies = [
#   "matbench-discovery", "torch==2.15.0", "e3nn==0.6.0", "torch-geometric", "matscipy",
#   "openequivariance>=0.6.8; sys_platform == 'linux' and platform_machine == 'x86_64'",
# ]
#
# [tool.uv.sources]
# matbench-discovery = { path = "..", editable = true }
# ///

import argparse
import gzip
import json
import time
from collections.abc import Iterator
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
import torch
from ase import Atoms
from pymatgen.core import Structure
from torch.nn.utils import parametrize
from tqdm import tqdm

from matbench_discovery import artifact_path, today
from matbench_discovery.datasets import ase_atoms_from_zip
from matbench_discovery.discovery import (
    MergedDiscoveryRun,
    RelaxationRecord,
    write_discovery_artifacts,
)
from matbench_discovery.enums import DataFiles, Key, Model
from matbench_discovery.model_yaml import artifact_filename
from matbench_discovery.models.atomicflow.runtime import (
    REVISION,
    get_checkpoint,
    load_cascade,
    setup_atomicflow,
)
from matbench_discovery.runs import (
    detect_runtime,
    material_id_from_atoms,
    memory_peaks,
    package_versions,
    reset_gpu_peak_memory,
)
from matbench_discovery.wbm import load_df_wbm

if TYPE_CHECKING:
    from prophet_flow.models.v51_energy_trunk_asvd import (
        V51AutonomousEnergyFirstCascade,
    )


def batches(structures: list[Atoms], batch_size: int) -> Iterator[list[Atoms]]:
    """Match AtomicFlow's 48-crystal and 2048-atom batch limits by default."""
    batch: list[Atoms] = []
    n_atoms = 0
    for atoms in structures:
        if batch and (len(batch) == batch_size or n_atoms + len(atoms) > 2048):
            yield batch
            batch, n_atoms = [], 0
        batch.append(atoms)
        n_atoms += len(atoms)
    if batch:
        yield batch


@torch.inference_mode()
def predict_batch(
    cascade: V51AutonomousEnergyFirstCascade,
    device: torch.device,
    structures: list[Atoms],
) -> Iterator[RelaxationRecord]:
    """Run one joint flow and split the relaxed coordinates in input site order."""
    counts = [len(atoms) for atoms in structures]
    numbers = np.concatenate([atoms.numbers for atoms in structures])
    frac = np.concatenate([atoms.get_scaled_positions() for atoms in structures])
    cells = np.stack([atoms.cell.array for atoms in structures])
    species = cascade.pes_model.map_atomic_numbers(
        torch.as_tensor(numbers, dtype=torch.long, device=device)
    )
    with parametrize.cached():
        result = cascade.relax_and_readout_batch(
            species=species,
            frac_coords=torch.as_tensor(frac, dtype=torch.float32, device=device),
            cell=torch.as_tensor(cells, dtype=torch.float32, device=device),
            batch=torch.as_tensor(
                np.repeat(np.arange(len(counts)), counts), device=device
            ),
        )
    if (
        result["teacher_loaded"]
        or result["teacher_calls"]
        or result["teacher_fire_steps"]
    ):
        raise RuntimeError("Unexpected teacher use in AtomicFlow discovery")
    positions = np.split(result["frac_relaxed"].cpu().numpy(), np.cumsum(counts)[:-1])
    lattices = result["cell_relaxed"].cpu().numpy()
    energies = result["raw_energy_eV"].cpu().numpy()
    for atoms, coords, lattice, energy in zip(
        structures, positions, lattices, energies, strict=True
    ):
        mat_id = material_id_from_atoms(atoms)
        if not (
            np.isfinite(energy)
            and np.isfinite(coords).all()
            and np.isfinite(lattice).all()
            and np.linalg.det(lattice) > 0
        ):
            raise ValueError(f"Invalid direct prediction for {mat_id}")
        structure = Structure(lattice, atoms.numbers, coords)
        yield RelaxationRecord(
            material_id=mat_id,
            structure=structure.as_dict(),
            energy=float(energy),
            # No force convergence criterion in a fixed-step flow (discussion #433).
            converged=None,
            n_steps=5,
        )


def sample_entries(ids: set[str]) -> pd.DataFrame:
    """Keep only sampled MP2020 inputs in memory for a smoke test."""
    entries = []
    with gzip.open(DataFiles.wbm_computed_structure_entries.path, "rb") as stream:
        for line in stream:
            entry = json.loads(line)
            if entry[Key.mat_id] in ids:
                entries.append(entry)
                if len(entries) == len(ids):
                    break
    return pd.DataFrame(entries)


def main() -> None:
    """Write dated discovery, geo-opt and run-info artifacts without editing YAML."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", help="Default to CUDA when available, else CPU")
    parser.add_argument(
        "--checkpoint", type=Path, help="Use a local copy of the pinned checkpoint"
    )
    parser.add_argument("--batch-size", type=int, default=48)
    parser.add_argument("--out-dir", type=Path)
    sample = parser.add_mutually_exclusive_group()
    sample.add_argument("--limit", type=int)
    sample.add_argument("--dry-run", dest="limit", action="store_const", const=4)
    args = parser.parse_args()
    if args.batch_size < 1 or (args.limit is not None and args.limit < 1):
        parser.error("--limit and --batch-size must be positive")

    model = Model["atomicflow"]
    out_dir = args.out_dir or Path(artifact_path(model.artifact_dir))
    if args.limit:
        out_dir /= "dry-run"
    paths = {
        role: out_dir / artifact_filename(today, role)
        for role in ("discovery", "geo_opt", "discovery_run_info")
    }
    for path in paths.values():
        if path.exists():
            raise FileExistsError(f"{path} exists. Choose a fresh --out-dir")

    structures = ase_atoms_from_zip(DataFiles.wbm_initial_atoms.path, limit=args.limit)
    ids = [material_id_from_atoms(atoms) for atoms in structures]
    summary = load_df_wbm()
    expected = set(summary.index)
    if not ids or len(set(ids)) != len(ids) or not set(ids) <= expected:
        raise ValueError("Empty WBM input, duplicate or unrecognized material IDs")
    if not args.limit and len(ids) != len(expected):
        raise ValueError("Incomplete initial WBM structures")

    setup_atomicflow()
    from prophet_flow.eval.zero_teacher_firewall import ZeroTeacherFirewall

    checkpoint = get_checkpoint(args.checkpoint)
    device = torch.device(
        args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    )
    if device.type == "cuda" and device.index is not None:
        torch.cuda.set_device(device)
    with ZeroTeacherFirewall(strict=True) as guard:
        load_start = time.perf_counter()
        cascade = load_cascade(str(device), checkpoint)
        runtime: dict[str, Any] = {
            "load_time_sec": round(time.perf_counter() - load_start, 3),
            **detect_runtime(cascade, requested_device=str(device)),
            "cost_source": "runner",
            "n_processes": 1,
            "versions": package_versions(
                (
                    "matbench-discovery",
                    "torch",
                    "e3nn",
                    "torch-geometric",
                    "matscipy",
                    "ase",
                    "numpy",
                    "pandas",
                    "scipy",
                    "pymatgen",
                    "openequivariance",
                )
            ),
        }
        if runtime["device"] != device.type:
            raise ValueError(
                f"Cascade loaded on {runtime['device']} instead of {device}"
            )
        if (cascade.macro_steps, cascade.micro_steps) != (2, 3):
            raise ValueError("Expected the two macro and three micro step checkpoint")
        attestation = guard.build_attestation(
            modules=[cascade],
            extra_shared_tensors=cascade.base_trunk_tensors.values(),
            loaded_ckpt_paths=[checkpoint],
        )
        if (
            attestation["total_inference_loaded_params"]
            != model.metadata["model_params"]
        ):
            raise ValueError("AtomicFlow parameter count differs from the model card")
        reset_gpu_peak_memory(runtime)
        records = []
        start = time.perf_counter()
        for batch in tqdm(
            batches(structures, args.batch_size), desc="AtomicFlow batches"
        ):
            records.extend(predict_batch(cascade, device, batch))
        runtime["run_time_sec"] = round(time.perf_counter() - start, 3)
        runtime.update(memory_peaks(runtime, cascade, succeeded=True))

    del structures
    if [record.material_id for record in records] != ids:
        raise ValueError("Predicted and input material IDs differ")
    settings = dict(
        macro_steps=2, micro_steps=3, energy_readouts=1, batch_size=args.batch_size
    )
    runtime.update(
        model_key=model.key,
        source_revision=REVISION,
        checkpoint_sha256=model.metadata["hyperparams"]["upstream_config"][
            "checkpoint_sha256"
        ],
        settings=settings,
        n_structures=len(records),
        n_shards=1,
        dry_run=bool(args.limit),
    )
    # Direct inference has no ASE optimizer. Only run_metadata is serialized.
    run = MergedDiscoveryRun(
        model_key=model.key,
        settings=settings,
        records=tuple(records),
        run_metadata=runtime,
        n_shards=1,
    )
    artifacts = write_discovery_artifacts(
        run,
        pred_file_path=str(paths["discovery"]),
        geo_opt_file_path=str(paths["geo_opt"]),
        apply_mp2020=True,
        df_wbm_summary=summary,
        df_wbm_cse=sample_entries(set(ids)) if args.limit else None,
    )
    print(
        f"{artifacts.n_success:,} structures in {out_dir} on {runtime['hardware']} "
        f"in {runtime['run_time_sec']} s"
    )
    if artifacts.n_failed:
        raise RuntimeError(f"MP2020 rejected {artifacts.n_failed} structures")


if __name__ == "__main__":
    main()
