"""Count structures containing each element in the external dataset snapshots.

Run `uv run --no-project -m scripts.data.count_dataset_elements --datasets QM9 QMOF`
or omit --datasets for all eight (~4 GB of cached downloads). For MP, MPtrj and
WBM use scripts/site_payloads/data_page.py, which also builds their other figures.
"""

import argparse
import csv
import gzip
import io
import json
import os
import re
import tarfile
import zipfile
from collections import Counter
from collections.abc import Iterator

import numpy as np
from ase.data import chemical_symbols

from matbench_discovery import DEFAULT_CACHE_DIR, SITE_FIG_DATA, atomic_output_path
from matbench_discovery.datasets import load_datasets
from matbench_discovery.remote.download import download_file
from matbench_discovery.remote.figshare import NDOWNLOADER_URL_PREFIX
from matbench_discovery.site_payloads import canonical_json

OUTPUT = f"{SITE_FIG_DATA}/element-counts/dataset-occurrences.json"
# Pin the individual files where the registry links to a collection or DOI.
FILES = {
    "MP Graphs": 15108200,
    "MP-ALOE": 57488704,
    "QMOF": 59573735,
    "QM9": 3195389,
    "rMD17": 23950376,
}
DATASETS = [*FILES, "JARVIS-DFT", "MatPES PBE", "MatPES r2SCAN"]


def element_symbol(atomic_number: int) -> str:
    """Map Z to its symbol: plain indexing would wrap negative Z to the heaviest."""
    if not 1 <= atomic_number < len(chemical_symbols):
        raise ValueError(f"Invalid atomic number {atomic_number}")
    return chemical_symbols[atomic_number]


def element_arrays(stream: io.Reader[bytes], field: bytes) -> Iterator[set[str]]:
    """Read the one flat atom/element array per record without loading entire graphs."""
    pattern = re.compile(rb'"' + field + rb'":\s*(\[[^]]*\])')
    symbol = element_symbol if field == b"atom" else str
    tail = b""
    while chunk := stream.read(1024**2):
        data = tail + chunk
        end = 0
        for match in pattern.finditer(data):
            yield set(map(symbol, json.loads(match[1])))
            end = match.end()
        tail = data[end:]
        if len(tail) > 8 * 1024**2:
            raise ValueError(f"No complete {field!r} array in 8 MiB")


def structures(key: str, path: str) -> Iterator[tuple[set[str], int]]:
    """Yield distinct symbols and frame multiplicity per structure or molecule."""
    if key in {"QM9", "rMD17"}:
        with tarfile.open(path, "r|bz2") as archive:
            for member in archive:
                if not member.isfile() or not member.name.endswith(
                    ".xyz" if key == "QM9" else ".npz"
                ):
                    continue
                stream = archive.extractfile(member)
                if stream is None:
                    raise ValueError(f"Cannot read {member.name}")
                if key == "QM9":
                    n_atoms = int(stream.readline())
                    stream.readline()  # comment
                    atoms = (stream.readline().split()[0] for _ in range(n_atoms))
                    yield {atom.decode() for atom in atoms}, 1
                else:
                    with np.load(io.BytesIO(stream.read())) as molecule:
                        charges = molecule["nuclear_charges"]
                        yield (
                            {element_symbol(num) for num in charges},
                            len(molecule["coords"]),
                        )
    elif key == "QMOF":
        with (
            zipfile.ZipFile(path) as archive,
            archive.open("qmof_database/qmof.csv") as data,
        ):
            for row in csv.DictReader(io.TextIOWrapper(data, encoding="utf-8")):
                yield set(re.findall(r"[A-Z][a-z]?", row["info.formula"])), 1
    elif key in {"MP Graphs", "JARVIS-DFT"}:
        with zipfile.ZipFile(path) as archive:
            (name,) = archive.namelist()
            with archive.open(name) as data:
                for symbols in element_arrays(
                    data, b"atom" if key == "MP Graphs" else b"elements"
                ):
                    yield symbols, 1
    else:
        with gzip.open(path) as data:
            for symbols in element_arrays(data, b"elements"):
                yield symbols, 1


def count_elements(key: str, path: str, expected: int) -> Counter[str]:
    """Reject incomplete releases and unknown symbols before publishing counts."""
    counts: Counter[str] = Counter()
    total = 0
    for symbols, frames in structures(key, path):
        if not symbols or frames < 1:
            raise ValueError(f"Empty structure in {key}")
        total += frames
        for symbol in symbols:
            counts[symbol] += frames
    if total != expected:
        raise ValueError(f"{key}: counted {total} structures, expected {expected}")
    if unknown := counts.keys() - set(chemical_symbols[1:]):
        raise ValueError(f"{key}: unknown elements {unknown}")
    return counts


def main() -> None:
    """Rebuild selected series while retaining unselected ones."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", choices=DATASETS)
    args = parser.parse_args()
    registry = load_datasets()
    result = {}
    if args.datasets:
        with open(OUTPUT, encoding="utf-8") as file:
            result = json.load(file)
    for key in args.datasets or DATASETS:
        entry = registry[key]
        url = (
            f"{NDOWNLOADER_URL_PREFIX}/{FILES[key]}"
            if key in FILES
            else entry["download_url"]
        )
        path = f"{DEFAULT_CACHE_DIR}/element-counts/{key}-{os.path.basename(url)}"
        if not os.path.isfile(path):
            download_file(path, url)
        expected = entry["n_structures"]
        result[key] = count_elements(key, path, expected)
        print(f"{key}: {len(result[key])} elements in {expected:,} structures")
    with atomic_output_path(OUTPUT) as tmp, open(tmp, "w", encoding="utf-8") as file:
        print(canonical_json(result), file=file)


if __name__ == "__main__":
    main()
