"""Tests for scripts/md_pack_rollouts.py's lossless extxyz rollout packing."""

import io
import tarfile
from compression import zstd
from pathlib import Path

import ase.io
import numpy as np
import pytest
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator

from scripts import md_pack_rollouts


def _rollout_bytes(
    momenta_scale: float, n_frames: int = 5, *, scale: float = 1
) -> bytes:
    """Text of a short extxyz rollout written like md._snapshot_frame frames."""
    rng = np.random.default_rng(0)
    buffer = io.StringIO()
    for step in range(n_frames):
        atoms = Atoms(
            "CsSnI3",
            positions=rng.uniform(0, 6 * scale, (5, 3)),
            cell=[6.1, 6.2, 6.3],
            pbc=True,
        )
        momenta = momenta_scale * rng.normal(size=(5, 3))
        momenta[0, 0] = -1e-10  # prints as -0.00000000: sign must survive
        atoms.set_momenta(momenta)
        forces = scale * rng.normal(size=(5, 3))
        atoms.calc = SinglePointCalculator(
            atoms, energy=-12.3 * step, forces=forces, stress=rng.normal(size=6)
        )
        atoms.info["md_step"] = step
        ase.io.write(buffer, atoms, format="extxyz")
    return buffer.getvalue().encode()


@pytest.mark.parametrize("momenta_scale", [1e-3, 1.0, 1e5])
def test_pack_round_trip_is_byte_identical(momenta_scale: float) -> None:
    """pack/unpack restores the exact bytes, incl. negative zero and wide values."""
    raw = _rollout_bytes(momenta_scale)
    assert b"-0.00000000" in raw
    blob = md_pack_rollouts.pack(raw)
    assert md_pack_rollouts.unpack(blob) == raw


@pytest.mark.parametrize("chunk", [7, 10**6])
def test_pack_round_trip_chunks_and_int16(
    monkeypatch: pytest.MonkeyPatch, chunk: int
) -> None:
    """Conversion chunks don't change the result; tiny steps use 2-byte integers."""
    monkeypatch.setattr(md_pack_rollouts, "CHUNK", chunk)
    # The first absolute positions and forces also have to fit in int16.
    frame = _rollout_bytes(1e-5, n_frames=1, scale=1e-5)
    with np.load(io.BytesIO(zstd.decompress(md_pack_rollouts.pack(frame)))) as data:
        assert np.dtype(str(data["dtype"])) == np.int16
    still = frame * 2
    for raw in (frame, still, _rollout_bytes(1.0)):
        assert md_pack_rollouts.unpack(md_pack_rollouts.pack(raw)) == raw


@pytest.mark.parametrize(
    ("raw", "match"),
    [
        (b"", "empty or cut off"),
        (_rollout_bytes(1.0)[:-1], "empty or cut off"),
        (_rollout_bytes(1.0).replace(b":momenta:R:3", b""), "expected Properties="),
        (_rollout_bytes(1.0).replace(b"     ", b"      ", 1), "155 characters"),
        # ASE widens columns past 16 chars
        (_rollout_bytes(1e7), "frame 0 atom 0: line must be 155 characters"),
        (_rollout_bytes(float("nan")), r"not in %16\.8f layout"),
    ],
)
def test_pack_rejects_unexpected_layout(raw: bytes, match: str) -> None:
    """Files outside the %-2s + 9 x ' %16.8f' layout raise instead of packing lossy."""
    with pytest.raises(ValueError, match=match):
        md_pack_rollouts.pack(raw)


def test_unpack_rejects_changed_content() -> None:
    """A rollout other than the packed one raises instead of being returned."""
    blob = md_pack_rollouts.pack(_rollout_bytes(1.0))
    with np.load(io.BytesIO(zstd.decompress(blob))) as data:
        arrays = dict(data)
    arrays["species"] = arrays["species"][::-1]
    buffer = io.BytesIO()
    np.savez(buffer, **arrays)
    with pytest.raises(ValueError, match="differs from the packed one"):
        md_pack_rollouts.unpack(zstd.compress(buffer.getvalue()))


def test_pack_unpack_cli(tmp_path: Path, capfd: pytest.CaptureFixture[str]) -> None:
    """The CLI restores a model's files, naming what it skips or can't pack."""
    run_dir, out_dir = tmp_path / "runs", tmp_path / "tars"
    model_dir = run_dir / "toy_model"
    model_dir.mkdir(parents=True)
    files = {
        "Cu-nvt-toy_model.extxyz": _rollout_bytes(1.0),
        "Cu-nvt-toy_model-run-info.json": b"{}",
        "2026-12-11-toy_model-md-metrics.csv.gz": b"csv",
    }
    skipped = {
        "Ag-nvt-toy_model.part.extxyz": b"1",
        "notes.json": b"{}",
        "private.csv.gz": b"other",
    }
    for name, content in (files | skipped).items():
        (model_dir / name).write_bytes(content)
    pack_args = ["pack", str(run_dir), str(out_dir), "--workers", "1"]
    assert md_pack_rollouts.main(pack_args) == 0
    assert f"not packing {sorted(skipped)}" in capfd.readouterr().out

    tar_path = out_dir / "toy_model.tar"
    with tarfile.open(tar_path) as tar:
        assert {member.uname for member in tar} == {""}  # no local user names
    assert md_pack_rollouts.main(["unpack", str(tar_path), str(tmp_path / "new")]) == 0
    restored = {path.name: path.read_bytes() for path in (tmp_path / "new").glob("*/*")}
    script = Path(md_pack_rollouts.__file__)
    assert restored == files | {script.name: script.read_bytes()}

    # a rollout that can't be packed or scored fails by name and leaves no tar
    tar_path.unlink()
    broken = model_dir / "Au-nvt-toy_model.extxyz"
    broken.write_bytes(b"cut off")
    with pytest.raises(FileNotFoundError, match=r"Au-nvt-toy_model-run-info"):
        md_pack_rollouts.main(pack_args)
    (model_dir / "Au-nvt-toy_model-run-info.json").write_text("{}")
    with pytest.raises(ValueError, match="file is empty") as exc:
        md_pack_rollouts.main(pack_args)
    assert (
        str(exc.value).replace("\\", "/").startswith(f"can't pack {broken.as_posix()}:")
    )
    assert list(out_dir.iterdir()) == []
    # a model's own directory instead of its parent
    with pytest.raises(SystemExit):
        md_pack_rollouts.main(["pack", str(model_dir), str(out_dir)])
