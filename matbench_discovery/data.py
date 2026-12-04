"""Readers for benchmark dataset files: datasets.yml metadata and zipped extXYZ
structures.
"""

import functools
import io
import zipfile
from typing import Any

import ase.io
import yaml
from ase import Atoms
from tqdm import tqdm

from matbench_discovery import PKG_DIR


@functools.cache
def load_datasets() -> dict[str, dict[str, Any]]:
    """Load training/test dataset metadata from the packaged datasets.yml."""
    with open(f"{PKG_DIR}/datasets.yml", encoding="utf-8") as file:
        return yaml.safe_load(stream=file)


def ase_atoms_from_zip(
    zip_filename: str, *, limit: int | slice | None = None
) -> list[Atoms]:
    """Read ASE Atoms objects from the .extxyz members of a ZIP file.

    Args:
        zip_filename (str): Path to the ZIP file.
        limit (int | slice, optional): Maximum number of archive members to read, or
            a slice selecting them by archive order. Defaults to None (all members).
            Use a small number to speed up debugging runs.

    Returns:
        list[Atoms]: ASE Atoms objects.
    """
    atoms_list = []
    with zipfile.ZipFile(zip_filename) as zip_file:
        desc = f"Reading ASE Atoms from {zip_filename=}"
        filenames = zip_file.namelist()
        if limit is not None:
            slice_lim = slice(limit) if isinstance(limit, int) else limit
            filenames = filenames[slice_lim]

        for filename in tqdm(filenames, desc=desc, mininterval=5):
            if not filename.endswith(".extxyz"):
                continue
            with zip_file.open(filename) as file:
                # buffered read: ~50x faster than streaming lines from the zip
                content = io.StringIO(io.TextIOWrapper(file, encoding="utf-8").read())
                # every frame, in case a member holds a trajectory
                atoms_list.extend(ase.io.iread(content, format="extxyz", index=":"))
    return atoms_list
