"""Regression tests for the external element-count snapshots."""

import gzip
import io
import json
import sys
from pathlib import Path

import pytest

from scripts.data import count_dataset_elements as counter


@pytest.mark.parametrize(
    ("field", "values"), [(b"atom", [1, 8, 1]), (b"elements", ["H", "O", "H"])]
)
def test_element_arrays(field: bytes, values: list[str | int]) -> None:
    """An array crossing a read boundary counts repeated atoms once."""
    record = json.dumps({field.decode(): values}).encode()
    stream = io.BytesIO(b" " * (1024**2 - len(record) + 2) + record + b"\n" + record)
    assert list(counter.element_arrays(stream, field)) == [{"H", "O"}] * 2


@pytest.mark.parametrize("atomic_number", [-1, 0, 119])
def test_element_symbol_rejects_invalid(atomic_number: int) -> None:
    """Out-of-range Z raises instead of wrapping to a real element."""
    with pytest.raises(ValueError, match=f"Invalid atomic number {atomic_number}"):
        counter.element_symbol(atomic_number)


def test_update_counts(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Partial updates preserve other counts and reject incomplete releases."""
    output = tmp_path / "counts.json"
    output.write_text('{"QM9":{"C":2}}')
    monkeypatch.setattr(counter, "OUTPUT", str(output))
    monkeypatch.setattr(counter, "DEFAULT_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(sys, "argv", ["count", "--datasets", "MP-ALOE"])
    entry = {"n_structures": 2}
    monkeypatch.setattr(counter, "load_datasets", lambda: {"MP-ALOE": entry})
    cache = tmp_path / "element-counts"
    cache.mkdir()
    with gzip.open(cache / f"MP-ALOE-{counter.FILES['MP-ALOE']}", "wb") as file:
        file.write(b'{"elements":["Li","O"]}\n{"elements":["O"]}')
    counter.main()
    before = output.read_bytes()
    assert json.loads(before) == {"QM9": {"C": 2}, "MP-ALOE": {"Li": 1, "O": 2}}
    entry["n_structures"] = 3
    with pytest.raises(ValueError, match="counted 2 structures, expected 3"):
        counter.main()
    assert output.read_bytes() == before
