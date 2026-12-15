"""Global variables used all across the matbench_discovery package."""

import gzip
import hashlib
import json
import math
import os
import tempfile
import warnings
from collections.abc import Generator, Mapping
from contextlib import contextmanager
from datetime import UTC, datetime

import numpy as np

__version__ = "1.4.0"  # tests/test_init.py keeps it equal to pyproject.toml

PKG_DIR = os.path.dirname(__file__)  # Python package directory
ROOT = os.path.dirname(PKG_DIR)  # repo root directory


def repo_relative_path(file_path: str, root: str = ROOT) -> str:
    """Return file_path relative to root (default: repo root) as POSIX, raising if it
    escapes root.

    Relative inputs are resolved against root (not the cwd), so an escaping path
    like ``../outside.json`` is rejected just like an external absolute one.
    """
    root = os.path.abspath(root)
    abs_path = os.path.abspath(
        file_path if os.path.isabs(file_path) else f"{root}/{file_path}"
    )
    try:
        if os.path.commonpath([root, abs_path]) == root:
            return os.path.relpath(abs_path, root).replace(os.sep, "/")
    except ValueError:  # commonpath raises across Windows drives
        pass
    raise ValueError(f"{file_path=} must be inside {root!r}")


def file_digest(path: str, algorithm: str = "sha256") -> str:
    """Stream a file into a hex digest (``md5`` is only ever used for cache checks)."""
    with open(path, mode="rb") as file:
        # usedforsecurity=False keeps md5 cache checks working on FIPS-only builds
        digest = hashlib.file_digest(
            file, lambda: hashlib.new(algorithm, usedforsecurity=False)
        )
    return digest.hexdigest()


# read once at import: os.umask is only queryable by setting it, not thread-safe
UMASK = os.umask(0o022)
os.umask(UMASK)


def mkstemp_for(path: str, suffix: str) -> str:
    """Create a closed temp sibling of ``path`` (and its folder) with the mode open()
    would give ``path``: its current one, else 0o666 minus the umask. mkstemp's own 0600
    would lock other users out of shared caches and data. Always owner-writable, so
    callers can fill the replacement of a read-only file.
    """
    parent = os.path.dirname(path) or "."
    os.makedirs(parent, exist_ok=True)
    file_descriptor, temporary_path = tempfile.mkstemp(
        prefix=f".{os.path.basename(path)}.", suffix=suffix, dir=parent
    )
    os.close(file_descriptor)
    mode = os.stat(path).st_mode if os.path.isfile(path) else 0o666 & ~UMASK
    os.chmod(temporary_path, mode & 0o7777 | 0o200)
    return temporary_path


@contextmanager
def atomic_output_path(path: str, *, overwrite: bool = True) -> Generator[str]:
    """Publish a temp sibling atomically, optionally requiring a new destination."""
    temporary_path = mkstemp_for(path, ".tmp")
    try:
        yield temporary_path
        if overwrite:
            os.replace(temporary_path, path)
        else:
            os.link(temporary_path, path)
    finally:
        if os.path.isfile(temporary_path):
            os.remove(temporary_path)


def atomic_write_json(path: str, data: object, *, indent: int | None = None) -> None:
    """Atomically write strict JSON (json_ready, sorted keys, fsynced), gzipped when
    ``path`` ends in ``.gz``. An error mid-serialization leaves any old file intact.
    """
    open_fn = gzip.open if path.endswith(".gz") else open
    with (
        atomic_output_path(path) as temporary_path,
        open_fn(temporary_path, mode="wt", encoding="utf-8") as file,
    ):
        json.dump(
            json_ready(data), file, sort_keys=True, allow_nan=False, indent=indent
        )
        file.flush()
        os.fsync(file.fileno())


def json_ready(value: object, *, nan_to_none: bool = True) -> object:
    """Recursively convert NumPy scalars and arrays, tuples and mappings to strict
    JSON data. Non-finite floats become None, or raise ValueError when nan_to_none
    is False (e.g. run events, where NaN signals a bug rather than missing data).
    """
    if isinstance(value, Mapping):
        return {
            str(key): json_ready(item, nan_to_none=nan_to_none)
            for key, item in value.items()
        }
    if isinstance(value, np.ndarray):
        return json_ready(value.tolist(), nan_to_none=nan_to_none)
    if isinstance(value, np.generic):
        return json_ready(value.item(), nan_to_none=nan_to_none)
    if isinstance(value, tuple | list):
        return [json_ready(item, nan_to_none=nan_to_none) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        if nan_to_none:
            return None
        raise ValueError(f"Out of range float values are not JSON compliant: {value}")
    if isinstance(value, str | int | float | bool) or value is None:
        return value
    raise TypeError(f"Object of type {type(value).__name__} is not JSON serializable")


TEST_FILES = f"{ROOT}/tests/files"  # directory to store test data
# directory for data-only figure payloads (gzipped JSON written by
# matbench_discovery.site_payloads, imported by Svelte pages, rendered with matterviz)
SITE_FIG_DATA = f"{ROOT}/site/src/figs"
PDF_FIGS = f"{ROOT}/paper/figs"  # directory for light-themed PDF figures

# directory to cache downloaded data files, the same for repo clones and pip installs
DEFAULT_CACHE_DIR = os.getenv(
    "MBD_CACHE_DIR", os.path.expanduser("~/.cache/matbench-discovery")
)


def artifact_path(name: str) -> str:
    """Local path of a model YAML artifact name (``models/<family>/<key>/...``).

    Artifacts are downloads or runner outputs, so they live in the cache dir for repo
    clones and pip installs alike (model YAMLs ship in the package, artifacts don't).
    """
    return f"{DEFAULT_CACHE_DIR}/{name}"


def artifact_name(file_path: str) -> str:
    """Inverse of artifact_path: the ``models/...`` name of a file in the cache dir.

    Raises for files outside ``{DEFAULT_CACHE_DIR}/models`` so local absolute paths
    never end up in model YAMLs or Figshare file names.
    """
    name = repo_relative_path(os.path.abspath(file_path), root=DEFAULT_CACHE_DIR)
    if not name.startswith("models/"):
        raise ValueError(f"{file_path=} must be inside {DEFAULT_CACHE_DIR}/models")
    return name


# no import-time makedirs: writers create the directories they write to
MP_DIR = f"{DEFAULT_CACHE_DIR}/mp"
# MPtrj per-frame summary, built by scripts/data/build_mp_trj_summary.py
MP_TRJ_SUMMARY_PATH = f"{MP_DIR}/2022-09-16-mp-trj-summary.json.bz2"
WBM_DIR = f"{DEFAULT_CACHE_DIR}/wbm"

# threshold on hull distance for a material to be considered stable
STABILITY_THRESHOLD = 0

timestamp = f"{datetime.now(tz=UTC):%Y-%m-%d@%H-%M-%S}"
today = timestamp.split("@", maxsplit=1)[0]

# filter pymatgen warnings that spam the logs when e.g. applying corrections to
# ComputedStructureEntries or using PatchedPhaseDiagram to get e_above_hull
# and MaterialsProject2020Compatibility to get formation energies. Warnings are:
# > No Pauling electronegativity for Ne. Setting to NaN. This has no physical meaning
# > Failed to guess oxidation states for Entry
# pymatgen warns with stacklevel=2, attributing Element.X's warning to its caller
# (functools.cached_property, or user code), so that filter can't pin a module.
for msg, category, module in {
    ("No Pauling electronegativity for", UserWarning, ""),
    ("Failed to guess oxidation states for Entry", UserWarning, "pymatgen"),
    ("torch.load", FutureWarning, ""),
    ("logm result may be inaccurate, approximate err", RuntimeWarning, ""),
}:
    warnings.filterwarnings(
        action="ignore", category=category, module=module, message=msg
    )
