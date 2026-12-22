"""Tests for assembling bundled DFT diatomic references."""

import gzip
import json
from pathlib import Path

import pytest

from scripts.evals.build_diatomic_reference import (
    build_reference,
    load_candidate_points,
)

FINITE_FORCES = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]


def write_curve_points(
    tmp_path: Path, points: list[dict[str, object]]
) -> dict[str, object]:
    """Write test curve points and return the shared valid point."""
    curve_dir = tmp_path / "H_pbe_n0"
    curve_dir.mkdir()
    valid_point = {"distance": 1.0, "energies": [-1.0], "forces": FINITE_FORCES}
    (curve_dir / "curve.json").write_text(
        json.dumps({"points": [valid_point, *points]})
    )
    return valid_point


def test_load_candidate_points_skips_malformed_points(tmp_path: Path) -> None:
    """Bad required data is skipped while malformed optional moments are nulled."""
    bad_magmom_point: dict[str, object] = {
        "distance": 1.1,
        "energies": [-0.9],
        "forces": FINITE_FORCES,
        "magmoms": [float("nan"), 0],
    }
    valid_point = write_curve_points(
        tmp_path,
        [
            {"distance": 1.1, "energies": [-0.9], "forces": bad_forces}
            for bad_forces in (
                [None],
                [[]],
                [[0, 0, 0]],
                [[0, 0, 0], [0, 0]],
                [[0, 0, float("nan")], [0, 0, 0]],
                [[0, 0, "x"], [0, 0, 0]],
            )
        ]
        + [
            {"distance": "bad", "energies": [-0.8], "forces": FINITE_FORCES},
            bad_magmom_point,
        ],
    )

    loaded_points = load_candidate_points(str(tmp_path), "H", "pbe", 0)

    assert loaded_points == [valid_point, bad_magmom_point | {"magmoms": None}]


@pytest.mark.parametrize(
    ("candidate_map", "expected_skipped", "expected_quality"),
    [
        ({}, {}, []),
        # a pair merging to <2 points (H has one valid point) counts as skipped and is
        # logged in the quality report instead of vanishing from the bundled reference
        (
            {"H": [0]},
            {"PBE": 1, "r2SCAN": 1},
            [("H", "pbe", True), ("H", "r2scan", True)],
        ),
    ],
    ids=["empty_map", "too_few_points"],
)
def test_build_reference_reports_skipped_pairs(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    candidate_map: dict[str, list[int]],
    expected_skipped: dict[str, int],
    expected_quality: list[tuple[str, str, bool]],
) -> None:
    """Empty/too-short inputs yield an empty reference plus skip diagnostics."""
    candidate_map_path = tmp_path / "candidate-map.json"
    out_path = "reference.json.gz"
    merged_dir = tmp_path / "merged"
    monkeypatch.chdir(tmp_path)
    candidate_map_path.write_text(json.dumps(candidate_map))
    if candidate_map:
        write_curve_points(tmp_path, [])  # one valid point -> merged curve too short

    summary = build_reference(
        src_dir=str(tmp_path),
        candidate_map_path=str(candidate_map_path),
        out_path=out_path,
        merged_dir=str(merged_dir),
        allow_incomplete=True,
    )

    with gzip.open(out_path, "rt", encoding="utf-8") as file:
        assert json.load(file) == {"PBE": {}, "r2SCAN": {}}
    assert summary == {
        "merged": {},
        "skipped": expected_skipped,
        "short_candidate_pairs": {},
        "tail_jump_pairs": {},
        "magmom_jump_pairs": {},
        "postprocess_edits": {},
    }
    quality_rows = json.loads((merged_dir / "reference-quality.json").read_text())
    assert [
        (row["symbol"], row["xc"], row["skipped"]) for row in quality_rows
    ] == expected_quality


def test_build_reference_refuses_incomplete_candidate_ladder(tmp_path: Path) -> None:
    """Production builds fail before overwriting the artifact with incomplete spins."""
    candidate_map_path = tmp_path / "candidate-map.json"
    out_path = tmp_path / "reference.json.gz"
    candidate_map_path.write_text(json.dumps({"H": [0, 2]}))
    write_curve_points(tmp_path, [])  # n0 is short and n2 is missing

    with pytest.raises(ValueError, match="Refusing to write incomplete DFT reference"):
        build_reference(
            src_dir=str(tmp_path),
            candidate_map_path=str(candidate_map_path),
            out_path=str(out_path),
        )
    assert not out_path.exists()


def test_build_reference_contents(tmp_path: Path) -> None:
    """Bundle merged curves and report their edits, tail jumps and spin flips."""
    candidate_map_path = tmp_path / "candidate-map.json"
    out_path = tmp_path / "reference.json.gz"
    merged_dir = tmp_path / "merged"
    candidate_map_path.write_text(json.dumps({"H": [0]}))
    tail_energies = [-1 + point_idx / 1000 for point_idx in range(1, 46)]
    tail_energies[-1] = -0.5
    points: list[dict[str, object]] = [
        {
            "distance": float(point_idx + 1),
            "energies": [energy],
            "forces": FINITE_FORCES,
        }
        for point_idx, energy in enumerate(tail_energies, start=1)
    ]
    points[4]["energies"] = [3.0]  # an isolated SCF glitch
    points[10]["magmoms"] = [1.5464, -1.5464]
    points[11]["magmoms"] = [0.1, 0.0]
    points[12]["magmoms"] = [float("nan"), 0]
    write_curve_points(tmp_path, points)

    summary = build_reference(
        src_dir=str(tmp_path),
        candidate_map_path=str(candidate_map_path),
        out_path=str(out_path),
        merged_dir=str(merged_dir),
        allow_incomplete=True,
    )

    assert summary == {
        "merged": {"PBE": 1},
        "skipped": {"r2SCAN": 1},
        "short_candidate_pairs": {"PBE": 0},
        "tail_jump_pairs": {"PBE": 1},
        "magmom_jump_pairs": {"PBE": 1},
        "postprocess_edits": {"PBE": 1},
    }
    quality_rows = json.loads((merged_dir / "reference-quality.json").read_text())
    assert quality_rows[0] == {
        "symbol": "H",
        "xc": "pbe",
        "merged_points": 45,
        "short_candidates": {},
        "tail_jumps": 1,
        "magmom_jumps": 1,
    }
    merged = json.loads((merged_dir / "H_pbe" / "curve.json").read_text())
    (edit,) = merged["postprocess"]["postprocess_edits"]
    assert edit.pop("expected_energy") == pytest.approx(-0.995, abs=1e-3)
    assert edit == {
        "kind": "isolated_energy_bump",
        "distance": 6,
        "original_spin": "0",
        "replacement_spin": None,
        "original_energy": 3,
        "replacement_energy": None,
    }

    with gzip.open(out_path, "rt", encoding="utf-8") as file:
        reference = json.load(file)
    del points[4]
    assert reference["r2SCAN"] == {}
    assert reference["PBE"]["H-H"] == {
        "distances": [1, *(point["distance"] for point in points)],
        "energies": [-1, *tail_energies[:4], *tail_energies[5:]],
        "forces": [FINITE_FORCES] * 45,
        "magmoms": [None] * 10 + [[1.546, -1.546], [0.1, 0]] + [None] * 33,
        "spin_candidates": ["0"] * 45,
    }
    assert out_path.read_bytes()[3:8] == bytes(5)  # no filename and mtime=0
