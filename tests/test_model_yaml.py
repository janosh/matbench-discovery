"""Tests for model YAML updates, file refs and artifact filenames."""

import io
import os
import tempfile
from datetime import date
from pathlib import Path
from typing import Any, Self

import pytest

from matbench_discovery import model_yaml
from matbench_discovery.model_yaml import (
    GEO_OPT_SCORE_KEYS,
    artifact_filename,
    file_ref_name,
    file_ref_url,
    iter_file_refs,
    make_file_ref,
    merge_file_ref,
    parse_artifact_filename,
    register_geometry,
    round_trip_yaml,
    symprec_key,
    task_coverage,
    update_yaml_file,
)
from matbench_discovery.symmetry_files import SYMPRECS


def test_update_yaml_file(tmp_path: Path) -> None:
    """Dicts merge into the section, callables replace it, both keeping comments."""
    path = tmp_path / "test.yml"
    path.write_text("""\
metrics:
  discovery:  # Discovery metrics
    mae: 0.1  # Mean absolute error
    rmse: 0.2  # Root mean squared error
  md:
""")
    updated = update_yaml_file(str(path), "metrics.discovery", {"mae": 0.3, "F1": 1})
    assert updated["metrics"]["discovery"] == {"mae": 0.3, "rmse": 0.2, "F1": 1}
    # null (bare `md:`) and missing intermediate sections are created
    update_yaml_file(str(path), "metrics.md.nested", {"value": 1})
    update_yaml_file(
        str(path), "metrics.new.nested", lambda section: section | {"a": 2}
    )
    # the write lock must not be left next to the target, which for real model YAMLs
    # would leave an untracked .yml.lock sitting in the repo
    assert os.listdir(tmp_path) == ["test.yml"]
    assert (
        path.read_text(encoding="utf-8")
        == """\
metrics:
  discovery:  # Discovery metrics
    mae: 0.3  # Mean absolute error
    rmse: 0.2  # Root mean squared error
    F1: 1
  md:
    nested:
      value: 1
  new:
    nested:
      a: 2
"""
    )

    def drop_rmse(section: dict[str, Any]) -> dict[str, Any]:
        """Edit the section in place."""
        del section["rmse"]
        return section

    update_yaml_file(str(path), "metrics.discovery", drop_rmse)
    text = path.read_text(encoding="utf-8")
    assert "    mae: 0.3  # Mean absolute error\n    F1: 1\n" in text
    updated = update_yaml_file(str(path), "metrics.discovery", lambda _: {"F1": 2})
    assert updated["metrics"]["discovery"] == {"F1": 2}

    with pytest.raises(FileNotFoundError):
        update_yaml_file(f"{tmp_path}/non-existent.yml", "path", {"data": 1})
    for dotted_path in ("metrics..discovery", "metrics..", "metrics.discovery..", "."):
        with pytest.raises(ValueError, match="Invalid dotted_path="):
            update_yaml_file(str(path), dotted_path, {"data": 1})


def test_register_geometry(tmp_path: Path) -> None:
    """New geometry drops every score of the old one, unless the old one moved."""
    assert {symprec_key(prec) for prec in SYMPRECS} <= set(GEO_OPT_SCORE_KEYS)
    path = tmp_path / "model.yml"
    old = {"name": "old.jsonl.gz"}
    geo = {"pred_file": old, "notes": "kept"} | dict.fromkeys(GEO_OPT_SCORE_KEYS, 1)
    round_trip_yaml.dump({"metrics": {"geo_opt": geo}}, path)
    text = path.read_text("utf-8").replace("notes: kept", "notes: kept # why")
    path.write_text(text, encoding="utf-8")
    before = path.read_bytes()
    refs = {"pred_file": {"name": "new.jsonl.gz"}, "format_version": 2}
    with pytest.raises(RuntimeError, match="geometry changed"):
        register_geometry(str(path), refs, expected_pred={"name": "other.jsonl.gz"})
    assert path.read_bytes() == before
    for expected_pred in (old, None):  # None registers unconditionally
        path.write_bytes(before)
        register_geometry(str(path), refs, expected_pred=expected_pred)
        stored = round_trip_yaml.load(path)["metrics"]["geo_opt"]
        assert stored == refs | {"notes": "kept"}
        assert "notes: kept # why\n" in path.read_text("utf-8")


def test_update_yaml_file_lock_survives_differing_tmpdir(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Concurrent writers must share one lock even under different TMPDIR."""
    test_file = f"{tmp_path}/test.yml"
    with open(test_file, mode="w", encoding="utf-8") as file:
        round_trip_yaml.dump({"metrics": {}}, file)

    lock_paths: list[str] = []

    class RecordingLock:
        """Stand-in for FileLock that records the lock path it would take."""

        def __init__(self, lock_file: str, *_args: object, **_kwargs: object) -> None:
            lock_paths.append(str(lock_file))

        def __enter__(self) -> Self:
            return self

        def __exit__(self, *_exc_info: object) -> None:
            return

    monkeypatch.setattr(model_yaml, "FileLock", RecordingLock)
    for job_dir in ("slurm-job-a", "slurm-job-b"):
        # gettempdir() silently falls back when TMPDIR is missing, so it must exist
        tmpdir = tmp_path / job_dir
        tmpdir.mkdir()
        monkeypatch.setenv("TMPDIR", str(tmpdir))
        monkeypatch.setattr(tempfile, "tempdir", None)  # drop gettempdir()'s cache
        update_yaml_file(test_file, "metrics.discovery", {"mae": 0.1})

    assert lock_paths[0] == lock_paths[1]
    assert tmp_path.as_posix() not in lock_paths[0]  # never beside the target


@pytest.mark.parametrize("use_symlink", [False, True])
@pytest.mark.parametrize("failure_stage", ["dump", "replace"])
def test_update_yaml_file_preserves_original_on_write_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    use_symlink: bool,
    failure_stage: str,
) -> None:
    """Failed YAML writes preserve original bytes, symlinks, and file permissions."""
    target = tmp_path / "model.yml"
    original = "metrics:\n  discovery: {mae: 0.1}\n"
    target.write_text(original, encoding="utf-8")
    target.chmod(0o640)
    original_mode = target.stat().st_mode & 0o777
    path = target
    if use_symlink:
        path = tmp_path / "link.yml"
        path.symlink_to(target)
    expected_files = set(tmp_path.iterdir())

    def fail_dump(_data: object, stream: io.TextIOBase) -> None:
        """Simulate a partially written serialization failure."""
        stream.write("partial YAML")
        raise OSError("dump failed")

    def fail_replace(_source: str, _destination: str) -> None:
        """Simulate an unsuccessful atomic replacement."""
        raise OSError("replace failed")

    with monkeypatch.context() as patch_context:
        if failure_stage == "dump":
            patch_context.setattr(round_trip_yaml, "dump", fail_dump)
        else:
            patch_context.setattr(model_yaml.os, "replace", fail_replace)
        with pytest.raises(OSError, match=f"{failure_stage} failed"):
            update_yaml_file(str(path), "metrics.discovery", {"mae": 0.2})
    assert target.read_text(encoding="utf-8") == original
    assert path.is_symlink() is use_symlink
    assert set(tmp_path.iterdir()) == expected_files
    update_yaml_file(str(path), "metrics.discovery", {"mae": 0.3})
    with target.open(encoding="utf-8") as file:
        assert round_trip_yaml.load(file)["metrics"]["discovery"]["mae"] == 0.3
    assert target.stat().st_mode & 0o777 == original_mode
    assert path.is_symlink() is use_symlink
    assert set(tmp_path.iterdir()) == expected_files


# --- model artifact filenames / FileRef helpers ---

FILE_REF_PATH = "models/mace/mace-mp-0/2026-07-01-discovery.csv.gz"
UPDATED_FILE_REF_PATH = "models/mace/mace-mp-0/2026-07-02-discovery.csv.gz"
FILE_REF_URL = "https://figshare.com/files/1"


@pytest.mark.parametrize(
    ("symprec", "expected"), [(1e-5, "1e-5"), (0.01, "1e-2"), (2.5e-3, "2.5e-3")]
)
def test_symprec_key(symprec: float, expected: str) -> None:
    """Keys hold the shortest scientific notation, without exponent padding."""
    assert symprec_key(symprec) == f"symprec={expected}"


@pytest.mark.parametrize(
    ("role", "expected_suffix"),
    [
        ("discovery", "discovery.csv.gz"),
        ("geo_opt", "geo-opt.jsonl.gz"),
        ("geo_opt_index", "geo-opt-index.json.gz"),
        ("md_metrics", "md-metrics.csv.gz"),
        ("md_rollouts", "md-rollouts.tar"),
        ("diatomics", "diatomics.json.gz"),
    ],
)
def test_artifact_filename_static_roles(role: str, expected_suffix: str) -> None:
    """Static artifact roles render dated canonical filenames."""
    assert artifact_filename("2026-07-01", role) == f"2026-07-01-{expected_suffix}"
    assert parse_artifact_filename(f"2026-07-01-{expected_suffix}") == role


def test_artifact_filename_geo_opt_analysis_round_trip() -> None:
    """Geo-opt analysis filenames round-trip; invalid calendar dates are rejected."""
    filename = artifact_filename(
        date(2026, 7, 1), "geo_opt_analysis", moyo_version="0.22.0"
    )
    assert filename == "2026-07-01-geo-opt-moyo=0.22.0.parquet"
    assert parse_artifact_filename(filename) == "geo_opt_analysis"
    for version in (None, "v1"):
        with pytest.raises(ValueError, match="Invalid moyo version"):
            artifact_filename("2026-07-01", "geo_opt_analysis", moyo_version=version)
    with pytest.raises(ValueError, match="moyo_version is only"):
        artifact_filename("2026-07-01", "geo_opt", moyo_version="0.22.0")
    with pytest.raises(ValueError, match="Not a canonical"):
        parse_artifact_filename("2026-07-01-geo-opt-symprec=1e-5-moyo=0.4.2.csv.gz")
    with pytest.raises(ValueError, match="Invalid ISO date"):
        parse_artifact_filename("2026-02-30-discovery.csv.gz")


def test_make_file_ref() -> None:
    """Omit unset optionals; reject unpaired size/md5."""
    assert make_file_ref(FILE_REF_PATH) == {"name": FILE_REF_PATH}
    assert make_file_ref(FILE_REF_PATH, url=FILE_REF_URL, size=10, md5="a" * 32) == {
        "name": FILE_REF_PATH,
        "url": FILE_REF_URL,
        "size": 10,
        "md5": "a" * 32,
    }
    for size, md5 in ((10, None), (None, "a" * 32)):
        with pytest.raises(ValueError, match="size and md5"):
            make_file_ref(FILE_REF_PATH, size=size, md5=md5)


@pytest.mark.parametrize(
    ("same_name", "url", "replace", "expected_url", "keep_checksum"),
    [
        (True, None, False, FILE_REF_URL, True),
        (True, FILE_REF_URL, False, FILE_REF_URL, True),
        (
            True,
            "https://figshare.com/files/2",
            False,
            "https://figshare.com/files/2",
            False,
        ),
        (False, None, False, None, False),
        (True, None, True, None, False),
    ],
    ids=("unchanged", "same-url", "new-url", "new-name", "replace"),
)
def test_merge_file_ref(
    same_name: bool,
    url: str | None,
    replace: bool,
    expected_url: str | None,
    keep_checksum: bool,
) -> None:
    """Checksums survive only for an unchanged artifact and upload URL."""
    name = FILE_REF_PATH if same_name else UPDATED_FILE_REF_PATH
    existing = make_file_ref(
        FILE_REF_PATH,
        url=FILE_REF_URL,
        size=10,
        md5="a" * 32,
    )
    expected = make_file_ref(
        name,
        url=expected_url,
        size=10 if keep_checksum else None,
        md5="a" * 32 if keep_checksum else None,
    )
    assert merge_file_ref(existing, name, url=url, replace=replace) == expected


def test_file_ref_accessors() -> None:
    """Nested file refs expose names/URLs and can be traversed."""
    nested = {"name": FILE_REF_PATH, "url": FILE_REF_URL}
    assert file_ref_name(nested) == nested["name"]
    assert file_ref_url(nested) == nested["url"]
    assert file_ref_name("legacy/path.csv.gz") is None
    assert list(iter_file_refs({"metrics": {"pred_file": nested}})) == [
        (("metrics", "pred_file"), nested["name"])
    ]
    # reproducibility run files sit in a list: key paths carry the list index
    runs: list[dict[str, Any]] = [{"label": "a", "file": nested}, {"file": "b.gz"}]
    md_block = {"md": {"pred_file": None, "reproducibility": {"runs": runs}}}
    with pytest.raises(ValueError, match=r"at md\.reproducibility\.runs\.1\.file"):
        list(iter_file_refs(md_block))  # bare string instead of a FileRef
    runs[1]["file"] = {"name": "b.gz"}
    assert list(iter_file_refs(md_block)) == [
        (("md", "reproducibility", "runs", 0, "file"), nested["name"]),
        (("md", "reproducibility", "runs", 1, "file"), "b.gz"),
    ]


@pytest.mark.parametrize(
    ("metadata", "task", "expected"),
    [
        (
            {"metrics": {"discovery": {"pred_file": {"name": "x.csv.gz"}}}},
            "discovery",
            ("complete", None),
        ),
        ({"targets": "E"}, "md", ("not_applicable", "energy-only (no forces)")),
        ({"targets": "E"}, "discovery", ("pending", None)),
        ({"lifecycle": "aborted"}, "discovery", ("not_available", None)),
        ({}, "md", ("pending", None)),
        # bare `metrics:` / `md:` keys load as None
        ({"metrics": None}, "md", ("pending", None)),
        ({"metrics": {"md": None}}, "md", ("pending", None)),
        (
            {"metrics": {"md": {"status": "partial", "reason": "why", "mae": 1}}},
            "md",
            ("partial", "why"),
        ),
    ],
)
def test_task_coverage(
    metadata: dict[str, Any], task: str, expected: tuple[str, str | None]
) -> None:
    """Coverage is derived from metrics, targets, lifecycle, or explicit status."""
    assert task_coverage(metadata, task) == expected
