"""Tests for the scripts/run_md.py command-line interface."""

import shlex
import sys
from pathlib import Path

import pandas as pd
import pytest
from ase.calculators.emt import EMT

from matbench_discovery.calculators import CALCULATORS
from matbench_discovery.enums import Model
from matbench_discovery.metrics import md as md_metrics
from tests.utils import import_repo_script

RUN_MD = import_repo_script("run_md", "scripts/run_md.py")
# no --dtype: the printed command must not forward one either (calculator default)
DEFAULT_MD_OPTIONS = ["--seed", "0"]
CUSTOM_MD_OPTIONS = shlex.split(
    "--out-dir /tmp/md-out --ref-file /tmp/ref.h5 "
    "--private-ref-file /tmp/private-ref.h5 --seed 7 --dtype float32 --dry-run "
    "--systems bulkAu bulkCu"
)
WRITE_MD_OPTIONS = [*DEFAULT_MD_OPTIONS, "--write-yaml"]
REF_SYSTEMS = ("bulkAu", "bulkCu", "bulkSi")


def fake_load_calculator(
    *_args: object, task: str | None = None, **_kwargs: object
) -> tuple[EMT, dict[str, object]]:
    """Return a lightweight calculator and its runtime for CLI tests."""
    assert task == "md"  # task-aware factories (e.g. HyFF) pick their MD engine
    return EMT(), {"hardware": "CPU (test)"}


def test_run_md_cli_write_yaml_skips_non_submission_model(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`--write-yaml` for debug model emt must skip YAML write gracefully."""
    # avoid the real calculator + rollout pipeline; return metrics calc_md_metrics reads
    captured_kwargs: dict[str, object] = {}

    def fake_run_md_benchmark(**kwargs: object) -> pd.DataFrame:
        """Capture runner kwargs while returning minimal aggregateable metrics."""
        captured_kwargs.update(kwargs)
        return pd.DataFrame({"rdf_error": [1.0], "vdos_error": [2.0]})

    monkeypatch.setattr(RUN_MD, "load_calculator", fake_load_calculator)
    monkeypatch.setattr(RUN_MD, "run_md_benchmark", fake_run_md_benchmark)
    monkeypatch.setenv("MBD_MD_PRIVATE_REF_FILE", "/private/ref.h5")
    monkeypatch.setattr(sys, "argv", ["run_md", "--model", "emt", "--write-yaml"])

    assert RUN_MD.main() == 0  # would raise ValueError without the non-enum guard
    assert captured_kwargs["private_ref_file"] == "/private/ref.h5"
    assert captured_kwargs["runtime"] == {"hardware": "CPU (test)"}


@pytest.mark.parametrize(
    ("systems", "problem"),
    [
        (REF_SYSTEMS[:-1], "1 missing e.g. ['bulkSi']"),
        ((*REF_SYSTEMS, "bulkCu"), "duplicate systems ['bulkCu']"),
    ],
    ids=["missing", "duplicated"],
)
def test_run_md_cli_write_yaml_rejects_incomplete_coverage(
    systems: tuple[str, ...],
    problem: str,
    monkeypatch: pytest.MonkeyPatch,
    artifact_cache: Path,
) -> None:
    """`--write-yaml` refuses to publish metrics.md without exact system coverage."""
    yaml_path = Model["mace_mp_0"].yaml_path
    with open(yaml_path, encoding="utf-8") as file:
        yaml_before = file.read()
    yaml_writes: list[object] = []
    monkeypatch.setattr(RUN_MD, "load_calculator", fake_load_calculator)
    monkeypatch.setattr(
        RUN_MD,
        "run_md_benchmark",
        lambda **_kwargs: pd.DataFrame(
            {"rdf_error": 1.0, "vdos_error": 2.0}, index=list(systems)
        ),
    )
    monkeypatch.setattr(RUN_MD, "REFERENCE_THERMOSTATS", dict.fromkeys(REF_SYSTEMS))
    monkeypatch.setattr(
        md_metrics,
        "write_metrics_to_yaml",
        lambda *args, **_kw: yaml_writes.append(args),
    )
    monkeypatch.setattr(sys, "argv", ["run_md", "--model", "mace_mp_0", "--write-yaml"])

    with pytest.raises(
        ValueError, match=r"Not writing metrics\.md for mace_mp_0"
    ) as exc:
        RUN_MD.main()
    assert problem in str(exc.value)
    assert yaml_writes == []
    assert list(artifact_cache.iterdir()) == []  # no metrics CSV was written
    with open(yaml_path, encoding="utf-8") as file:
        assert file.read() == yaml_before


@pytest.mark.parametrize(
    ("argv", "expected_cmd"),
    [
        (
            ["run_md", "--model", "mace_mp_0", "--write-yaml", "--systems", "bulkAu"],
            None,
        ),
        (
            ["run_md", "--print-cmd", "--model", "mace-mp-0", *CUSTOM_MD_OPTIONS],
            CALCULATORS["mace_mp_0"].uv_run_cmd(
                "scripts/run_md.py", "--model", "mace_mp_0", *CUSTOM_MD_OPTIONS
            ),
        ),
        (
            ["run_md", "--print-cmd", "--model", "mace-mp-0", *WRITE_MD_OPTIONS],
            CALCULATORS["mace_mp_0"].uv_run_cmd(
                "scripts/run_md.py", "--model", "mace_mp_0", *WRITE_MD_OPTIONS
            ),
        ),
    ],
)
def test_run_md_cli_validation(
    argv: list[str],
    expected_cmd: list[str] | None,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """CLI rejects partial YAML writes and prints full canonical uv commands."""
    monkeypatch.setattr(sys, "argv", argv)

    if expected_cmd is None:
        with pytest.raises(SystemExit):  # parser.error exits before rollout pipeline
            RUN_MD.main()
        assert "--write-yaml needs a full run" in capsys.readouterr().err
    else:
        assert RUN_MD.main() == 0
        assert shlex.split(capsys.readouterr().out) == expected_cmd


@pytest.mark.parametrize(
    ("options", "error"),
    [
        (
            [
                *("--rescore", "--out-dir", "/tmp/md-out", "--ref-file"),
                *("/tmp/ref.h5", "--seed", "7", "--workers", "3"),
            ],
            "",
        ),
        (["--rescore"], "--rescore needs --out-dir"),
        (["--rescore", "--out-dir", "/tmp/md-out", "--write-yaml"], "--rescore needs"),
        (["--rescore", "--out-dir", "/tmp/md-out", "--print-cmd"], "--rescore needs"),
        (
            ["--rescore", "--out-dir", "/tmp/md-out", "--systems"],
            "expected at least one",
        ),
        (["--rescore", "--out-dir", "/tmp/md-out", "--systems", "bulkAu"], "needs"),
        (["--workers", "2"], "--workers only applies to --rescore"),
        (["--rescore", "--out-dir", "/tmp/md-out", "--workers", "0"], ">= 1, got 0"),
    ],
)
def test_run_md_cli_rescore(
    options: list[str],
    error: str,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """`--rescore` rescoring loads no calculator and skips the isolated relaunch;
    `--workers` is for it only.
    """
    rescored: list[dict[str, object]] = []
    monkeypatch.setattr(RUN_MD, "rescore_md_run", lambda **kw: rescored.append(kw))
    for name in ("load_calculator", "run_md_benchmark", "run_isolated"):
        monkeypatch.setattr(RUN_MD, name, None)  # calling any of them would raise
    argv = ["run_md", "--model", "mace-mp-0", *options]
    monkeypatch.setattr(sys, "argv", argv)

    if error:
        with pytest.raises(SystemExit):
            RUN_MD.main()
        assert error in capsys.readouterr().err
        assert rescored == []
        return
    assert RUN_MD.main() == 0
    assert rescored == [
        {
            "model": Model["mace_mp_0"],
            "out_dir": "/tmp/md-out",
            "ref_file": "/tmp/ref.h5",
            "seed": 7,
            "workers": 3,
        }
    ]
