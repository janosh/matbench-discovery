"""Tests for package-level helpers and import-time configuration."""

import math
import os
import re
import runpy
import tomllib
import warnings
from pathlib import Path

import numpy as np
import pytest
from pymatgen.core import Element

import matbench_discovery
from matbench_discovery import (
    PKG_DIR,
    ROOT,
    __version__,
    artifact_name,
    artifact_path,
    atomic_output_path,
    json_ready,
    repo_relative_path,
)


@pytest.mark.parametrize(
    ("file_path", "expected"),
    [
        (f"{ROOT}/models/foo.json.gz", "models/foo.json.gz"),  # absolute, in repo
        ("models/foo.json.gz", "models/foo.json.gz"),  # relative, in repo
        (f"{ROOT}/a/../b.json", "b.json"),  # absolute, normalized into repo
        ("../outside.json", None),  # relative escape
        (f"{ROOT}/../outside.json", None),  # absolute outside
        ("models/../../escape.json", None),  # relative double escape
    ],
)
def test_repo_relative_path(file_path: str, expected: str | None) -> None:
    """In-repo inputs give POSIX repo-relative paths; paths escaping the root raise."""
    if expected is None:
        # escaped: Windows roots hold backslashes, which are regex escapes
        expected_msg = f"must be inside {os.path.abspath(ROOT)!r}"
        with pytest.raises(ValueError, match=re.escape(expected_msg)):
            repo_relative_path(file_path)
    else:
        assert repo_relative_path(file_path) == expected


@pytest.mark.parametrize(
    ("rel_path", "expected"),
    [
        ("models/mace/mace-mp-0/preds.json.gz", "models/mace/mace-mp-0/preds.json.gz"),
        ("models/a/../b/c.json", "models/b/c.json"),  # normalized
        ("mp/mp-elemental-ref-entries.json.gz", None),  # in cache but not models/
        ("../outside/models/x.json", None),  # outside cache dir
    ],
)
def test_artifact_name_and_path(
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
    rel_path: str,
    expected: str | None,
) -> None:
    """artifact_name inverts artifact_path inside cache/models and raises elsewhere."""
    abs_path = os.path.normpath(f"{artifact_cache}/{rel_path}")
    if expected is None:
        with pytest.raises(ValueError, match="must be inside"):
            artifact_name(abs_path)
        return
    assert artifact_path(expected) == f"{artifact_cache}/{expected}"
    assert artifact_name(abs_path) == expected
    assert artifact_name(artifact_path(expected)) == expected
    # relative inputs resolve against the cwd, not the cache dir
    monkeypatch.chdir(artifact_cache)
    assert artifact_name(rel_path) == expected
    monkeypatch.chdir(f"{artifact_cache}/..")
    with pytest.raises(ValueError, match="must be inside"):
        artifact_name(rel_path)


def test_atomic_output_path_keeps_old_file_on_error(tmp_path: Path) -> None:
    """A failed write keeps the previous file and leaves no temp file behind."""
    target = f"{tmp_path}/out.txt"
    with open(target, mode="w", encoding="utf-8") as file:
        file.write("old")

    def write_then_fail() -> None:
        """Write the new content, then crash before the rename."""
        with atomic_output_path(target) as temporary_path:
            with open(temporary_path, mode="w", encoding="utf-8") as file:
                file.write("new")
            raise RuntimeError

    with pytest.raises(RuntimeError):
        write_then_fail()
    with open(target, encoding="utf-8") as file:
        assert file.read() == "old"
    assert os.listdir(tmp_path) == ["out.txt"]


@pytest.mark.skipif(os.name == "nt", reason="Windows has no POSIX file modes")
@pytest.mark.parametrize("old_mode", [None, 0o640, 0o755, 0o444])
def test_atomic_output_path_file_mode(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, old_mode: int | None
) -> None:
    """Published files get open()'s mode (kept on overwrite), never mkstemp's 0600."""
    monkeypatch.setattr(matbench_discovery, "UMASK", 0o022)
    target = f"{tmp_path}/out.txt"
    if old_mode is not None:
        with open(target, mode="w", encoding="utf-8") as file:
            file.write("old")
        os.chmod(target, old_mode)
    with (
        atomic_output_path(target) as temporary_path,
        open(temporary_path, mode="w", encoding="utf-8") as file,
    ):
        file.write("new")
    assert os.stat(target).st_mode & 0o777 == (old_mode or 0o644) | 0o200


@pytest.mark.parametrize("nan_to_none", [True, False])
def test_json_ready(nan_to_none: bool) -> None:
    """NumPy, tuple and key conversion; non-finite floats become None or raise."""
    data = {1: (np.int64(2), np.array([0.5, 1.5])), "flag": np.bool_(1)}
    assert json_ready(data, nan_to_none=nan_to_none) == {
        "1": [2, [0.5, 1.5]],
        "flag": True,
    }
    if nan_to_none:
        assert json_ready([np.float32("nan"), math.inf]) == [None, None]
    else:
        with pytest.raises(ValueError, match="not JSON compliant: nan"):
            json_ready({"x": [np.nan]}, nan_to_none=False)
    with pytest.raises(TypeError, match="object is not JSON serializable"):
        json_ready(object(), nan_to_none=nan_to_none)


def test_pymatgen_electronegativity_warning_filtered() -> None:
    """Import-time filters silence pymatgen's missing-electronegativity warning."""
    n_warnings = []
    # pytest resets the filters, so run the package's import-time code again
    for add_filters in (lambda: None, lambda: runpy.run_path(f"{PKG_DIR}/__init__.py")):
        with warnings.catch_warnings(record=True, action="always") as caught:
            add_filters()
            # call the uncached getter: Element.X caches after its first access
            type(Element.Ne).X.func(Element.Ne)
        n_warnings.append(len(caught))
    assert n_warnings == [1, 0]


def test_version_matches_pyproject() -> None:
    """__version__ is a literal (importable without install) equal to pyproject's."""
    with open(f"{ROOT}/pyproject.toml", mode="rb") as file:
        assert __version__ == tomllib.load(file)["project"]["version"]
