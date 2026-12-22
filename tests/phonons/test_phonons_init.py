"""Tests for phonon helper functions."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from matbench_discovery import phonons
from matbench_discovery.enums import Key


@pytest.mark.parametrize(
    ("freqs", "expected"),
    [
        (np.array([[0.1, 0.2, 0.3, 0.4]]), False),  # all positive
        (np.array([[0.1, 0.2, -0.3, 0.4]]), True),  # one negative after acoustic
        (np.array([[0.1, 0.2, 0.3], [-0.1, 0.2, 0.3]]), True),  # negative in non-gamma
        (np.array([[-1e-2, -0.1, 0.2, 0.3]]), True),  # below threshold
        (np.array([[-0.005, -1e-8, 0, 1e-8, 2, 3]]), True),  # soft optical mode
        (np.array([[-0.005, 0, 1e-8, 1, 2, 3]]), False),  # acoustic mode
        (np.full((2, 4), np.nan), True),  # all NaN
    ],
)
def test_check_imaginary_freqs(freqs: np.ndarray, expected: bool) -> None:
    """Test checking for imaginary frequencies."""
    assert phonons.check_imaginary_freqs(freqs) == expected


def test_read_kappa_json_sets_material_id_index(tmp_path: Path) -> None:
    """ID-indexed kappa JSON drops only flagged kappas; NaN flags count as absent."""
    json_path = tmp_path / "kappa.json"
    tensor = np.eye(3).tolist()
    # the shared runner writes conductivity_skipped only on skipped records
    records = [
        {
            Key.mat_id: "mp-2",
            "kappa_tot_rta": [tensor],
            "conductivity_skipped": True,
        },
        {Key.mat_id: "mp-1", "kappa_tot_rta": [[1, 2, 3, 4, 5, 6]], "errors": []},
        {Key.mat_id: "mp-3", "kappa_tot_rta": [tensor], "broken_symmetry": False},
        {Key.mat_id: "mp-4", "kappa_tot_rta": [tensor], "errors": ["FC3 failed"]},
    ]
    json_path.write_text(json.dumps(records))

    df_kappa = phonons.read_kappa_json(str(json_path))

    assert list(df_kappa.index) == ["mp-2", "mp-1", "mp-3", "mp-4"]  # file order
    assert df_kappa.index.name == Key.mat_id
    np.testing.assert_array_equal(  # Voigt xx, yy, zz, yz, xz, xy
        df_kappa.loc["mp-1", "kappa_tot_rta"], [[[1, 6, 5], [6, 2, 4], [5, 4, 3]]]
    )
    np.testing.assert_array_equal(df_kappa.loc["mp-3", "kappa_tot_rta"], [tensor])
    assert np.isnan(df_kappa.loc["mp-2", "kappa_tot_rta"])
    assert np.isnan(df_kappa.loc["mp-4", "kappa_tot_rta"])
    # a check that never ran stays missing instead of reading as passed
    assert df_kappa["broken_symmetry"].isna().tolist() == [True, True, False, True]


@pytest.mark.parametrize(
    ("columns", "match"),
    [
        ({"mp_id": ["mp-1"]}, r"Non-canonical kappa fields \['mp_id'\]"),
        # legacy fields fail even next to a valid ID
        *(
            ({Key.mat_id: ["mp-1"], field: [1]}, rf"fields \['{field}'\]")
            for field in (
                "has_imaginary_modes",
                "has_imaginary_freqs",
                "imaginary_freqs",
                "frequencies",
                "phonon_frequencies",
                "spg_num",
                "final_space_group_number",
            )
        ),
        ({"kappa_tot_rta": [1]}, "non-empty material_id, got None"),
        ({Key.mat_id: [""]}, "non-empty material_id, got ''"),
        ({Key.mat_id: [None]}, "non-empty material_id"),
        ({Key.mat_id: [1]}, "non-empty material_id, got 1"),
        (
            {Key.mat_id: ["mp-2", "mp-3", "mp-1", "mp-2", "mp-1", "mp-2"]},
            r"kappa\.json has duplicate material IDs \['mp-1', 'mp-2'\]",
        ),
    ],
)
def test_read_kappa_json_rejects_invalid_ids(
    tmp_path: Path, columns: dict[str, list[object]], match: str
) -> None:
    """Missing, empty, non-string, duplicate, and legacy-only IDs fail early."""
    json_path = tmp_path / "kappa.json"
    pd.DataFrame(columns).to_json(json_path)
    with pytest.raises(ValueError, match=match):
        phonons.read_kappa_json(str(json_path))
