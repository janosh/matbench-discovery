"""Benchmark dataset metadata and zipped extXYZ structures."""

import functools
import io
import os
import re
import zipfile
from collections.abc import Generator
from itertools import batched, islice
from typing import Any

import ase.io
import yaml
from ase import Atoms
from tqdm import tqdm

from matbench_discovery import PKG_DIR, atomic_output_path


@functools.cache
def load_datasets() -> dict[str, dict[str, Any]]:
    """Load training/test dataset metadata from the packaged datasets.yml."""
    with open(f"{PKG_DIR}/datasets.yml", encoding="utf-8") as file:
        return yaml.safe_load(stream=file)


def _wbm_member_name(first_id: str, last_id: str) -> str:
    """Name an extXYZ member by its inclusive range in WBM order."""
    stem = first_id if first_id == last_id else f"{first_id}--{last_id}"
    return f"{stem}.extxyz"


def iter_wbm_extxyz(zip_filename: str) -> Generator[tuple[str, bytes]]:
    """Yield material IDs and original, newline-terminated WBM frames in ZIP order."""
    seen: set[str] = set()
    with zipfile.ZipFile(zip_filename) as archive:
        for member in archive.infolist():
            data = archive.read(member)
            if not member.filename.endswith(".extxyz") or not data.endswith(b"\n"):
                raise ValueError(f"Invalid WBM extXYZ member {member.filename}")
            lines = data.splitlines(keepends=True)
            start = 0
            while start < len(lines):
                n_atoms = int(lines[start])
                stop = start + 2 + n_atoms
                if n_atoms <= 0 or stop > len(lines):
                    raise ValueError(f"Invalid frame length in {member.filename}")
                ids = re.findall(rb"(?<!\S)material_id=([\w-]+)\s", lines[start + 1])
                if len(ids) != 1:
                    raise ValueError(f"Expected one material_id in {member.filename}")
                material_id = ids[0].decode()
                if material_id in seen:
                    raise ValueError(f"Duplicate WBM material_id {material_id}")
                seen.add(material_id)
                if start == 0:
                    first_id = material_id
                if stop == len(lines) and member.filename != _wbm_member_name(
                    first_id, material_id
                ):
                    raise ValueError(f"WBM material_id mismatch in {member.filename}")
                yield material_id, b"".join(lines[start:stop])
                start = stop
    if not seen:
        raise ValueError(f"Empty WBM archive {zip_filename}")


def repack_wbm_atoms(source: str, dest: str) -> None:
    """Group 512 WBM structures per ZIP member and verify every frame before publish."""
    if os.path.realpath(source) == os.path.realpath(dest):
        raise ValueError("WBM source and destination must differ")
    with atomic_output_path(dest) as temporary_path:
        with zipfile.ZipFile(temporary_path, mode="w") as archive:
            for group in batched(iter_wbm_extxyz(source), 512, strict=False):
                name = _wbm_member_name(group[0][0], group[-1][0])
                # ZipInfo's fixed timestamp keeps repeated builds deterministic.
                archive.writestr(
                    zipfile.ZipInfo(name),
                    b"".join(frame for _, frame in group),
                    compress_type=zipfile.ZIP_DEFLATED,
                )
        for original, repacked in zip(
            iter_wbm_extxyz(source), iter_wbm_extxyz(temporary_path), strict=True
        ):
            if original != repacked:
                raise ValueError(f"Repacked WBM frame differs for {original[0]}")


def _iter_zip_atoms(
    archive: zipfile.ZipFile, *, reverse: bool = False
) -> Generator[Atoms]:
    """Read all frames in ZIP order, buffering each member before ASE seeks in it."""
    desc = f"Reading ASE Atoms from {archive.filename}"
    members = archive.infolist()
    if reverse:
        members = members[::-1]
    for member in tqdm(members, desc=desc, mininterval=5):
        if member.filename.endswith(".extxyz"):
            content = io.StringIO(archive.read(member).decode())
            index = "::-1" if reverse else ":"
            yield from ase.io.iread(content, format="extxyz", index=index)


def ase_atoms_from_zip(
    zip_filename: str, *, limit: int | slice | None = None
) -> list[Atoms]:
    """Read ASE Atoms objects from the .extxyz members of a ZIP file.

    Args:
        zip_filename (str): Path to the ZIP file.
        limit (int | slice, optional): Read the first N frames or slice all frames
            in archive order. Defaults to None (all frames). Negative indices and
            reverse slices follow Python list slicing.

    Returns:
        list[Atoms]: ASE Atoms objects.
    """
    with zipfile.ZipFile(zip_filename) as zip_file:
        if limit is None:
            return list(_iter_zip_atoms(zip_file))
        selection = slice(limit) if isinstance(limit, int) else limit
        start, stop, step = selection.start, selection.stop, selection.step
        if all(value is None or value >= 0 for value in (start, stop, step)):
            return list(islice(_iter_zip_atoms(zip_file), start, stop, step))
        # A short tail sample such as [-5:] only needs the final members.
        if (start or 0) < 0 and (stop is None or stop < 0) and (step or 1) > 0:
            tail = list(islice(_iter_zip_atoms(zip_file, reverse=True), -start))
            tail.reverse()
            return tail[selection]
        return list(_iter_zip_atoms(zip_file))[selection]
