"""Tests for scripts/md_pack_rollouts.py."""

import io
import json
import tarfile
import zlib
from pathlib import Path

import ase.io
import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.calculators.singlepoint import SinglePointCalculator
from scipy.fft import idct

from matbench_discovery.md import NvtParams, Thermostat, run_nvt_md
from scripts import md_pack_rollouts


def _noise_rollout(n_frames: int = 5, *, scale: float = 1) -> bytes:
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
        momenta = rng.normal(size=(5, 3))
        momenta[0, 0] = -1e-10  # prints as -0.00000000
        atoms.set_momenta(momenta)
        forces = scale * rng.normal(size=(5, 3))
        atoms.calc = SinglePointCalculator(
            atoms, energy=-12.3 * step, forces=forces, stress=rng.normal(size=6)
        )
        atoms.info["md_step"] = step
        ase.io.write(buffer, atoms, format="extxyz")
    return buffer.getvalue().encode()


def _pack(raw: bytes, time_step_fs: float = 1) -> bytes:
    """Packed bytes of a rollout."""
    return md_pack_rollouts.pack(io.BytesIO(raw), time_step_fs)[0]


def _unpack(blob: bytes) -> bytes:
    """Text of a packed rollout."""
    return b"".join(md_pack_rollouts.unpack(blob))


def _md_rollout(
    thermostat: Thermostat,
    n_frames: int,
    *,
    wrapped: bool = False,
    time_step_fs: float = 1,
) -> bytes:
    """Text of a real EMT rollout of a cell with unequal masses. If
    wrapped, two atoms jump across the periodic boundary.
    """
    atoms = bulk("Cu", cubic=True) * (2, 1, 1)
    atoms.symbols[:3] = "Au"
    time_scale = 40 if thermostat == "nose_hoover" else 1
    params = NvtParams(800, time_step_fs, thermostat, time_scale)
    frames = run_nvt_md(atoms, EMT(), params=params, n_steps=n_frames - 1)
    for frame in frames:  # net force, as some models predict: the integrator removes it
        assert frame.calc is not None
        frame.calc.results["forces"] += 0.01 * frame.get_masses()[:, None]
    for frame in frames[700:] if wrapped else ():
        frame.positions[0] += frame.cell[1]
    for frame in frames[1025:] if wrapped else ():  # right after a chunk starts
        frame.positions[1] -= frame.cell[1]
    buffer = io.StringIO()
    ase.io.write(buffer, frames, format="extxyz")
    return buffer.getvalue().encode()


def _read(raw: bytes) -> list[Atoms]:
    """Frames of an extxyz rollout as ASE reads them."""
    return list(ase.io.iread(io.StringIO(raw.decode()), index=":", format="extxyz"))


@pytest.mark.parametrize("thermostat", ["nose_hoover", "velocity_rescaling"])
def test_pack_derives_motion_from_forces(thermostat: Thermostat) -> None:
    """Forces take 0.3 bytes per number, momenta and positions together half of that."""
    blob = _pack(_md_rollout(thermostat, 1100))
    meta = json.loads(blob.split(b"\n", 1)[0])
    forces, *_, momenta, pos = np.sum(meta["sizes"]["chunks"], axis=0)
    assert forces < 0.3 * (1100 * 8 * 3)
    assert momenta + pos < 0.55 * forces


@pytest.mark.parametrize(
    "raw",
    [
        _md_rollout("nose_hoover", 1100, wrapped=True),
        _md_rollout("velocity_rescaling", 1025),  # last chunk has a single frame
        _noise_rollout(400),  # noise: nothing to derive
        _noise_rollout(2),
        _noise_rollout(3, scale=3000),
    ],
    ids=["wrapped", "rescaling", "noise", "two-frames", "exploded"],
)
def test_error_is_bounded(raw: bytes) -> None:
    """Every number stays within the documented error and other text stays the same."""
    unpacked = _unpack(_pack(raw))
    old, new = _read(raw), _read(unpacked)
    for getter, max_error in (
        ("get_positions", 3e-6),
        ("get_momenta", 3e-4),
        ("get_forces", 3e-4),
        ("get_potential_energy", 5e-6),
        ("get_stress", 5e-11),
    ):
        before, after = ([getattr(atoms, getter)() for atoms in x] for x in (old, new))
        np.testing.assert_allclose(after, before, rtol=1e-12, atol=max_error * 1.0001)
    for before, after in zip(old, new, strict=True):
        assert before.info == after.info
        assert before.get_chemical_symbols() == after.get_chemical_symbols()
        assert (before.cell == after.cell).all()


# a rollout packed by the script in the archives of Figshare article 35342122
PUBLISHED = (
    "78daab564acb2fca4d2c892f4b2d2acecccf53b25230d45150ca8b4f2b4acc4d2d06728d81dce48c"
    "d2bc6c8490a181910950b424333735beb824b5203e0d2caa67802c081431d033b0b4303232b33431"
    "b7b030313331300319565c909a9c0936275ac92f510928e29ca3140ba472138b8b21e246467a9616"
    "96e6669646163a0ac6a67a26a620f98cd4c494d422b03e9fc49292cce454db1825333d03903d708c"
    "851fa3a41050945f905a5402b4d6166abd55b095a155417eb1559095b1556e7e6e6a5e4922980d0c"
    "8fe454b030c8690a0549c9405b421480304609ecccc2d244a05aa033aa9580fa81b451aaae8119c8"
    "fd1053201e373030b4440540af28410cc7a7a238393127156e6a2d284433528b72f3c1f6c1ad8e36"
    "04ca9aea2800294303222890bbf38b20a1670232b4a028b52c33b51cd55490a34c91541a81dc5352"
    "9499920ae21880f4156756815d578d709685218a794686b004038eca6863901b8026199aeb289802"
    "697393d8d8da5aae8a5bddf506f31b81e0a1bd5195cd7210f3e143c736dd973cbb26f2bcddc31338"
    "fba8cc5b0920d8b72fcde2d2c98419470c22e72abee46066d95064bca1c0c8c0c8d060b3b1c14683"
    "0466866bf7450c2b6e2527242478248041e20116062e3d865488e083f417090e0dda3c371aac9a0d"
    "84fc27262a3032c856331e07c92ac8333030d8303056dc1206eb0c483fc0c7c0ba8cc102a23521a1"
    "e2da890557b72419311f16616b4b2d968c78b6d2308121d48dcded980bc7edcecec68999aa871918"
    "19a627b2a757dcda7a6a23af830383c3c5e72a45bdef961934d87e09bbe019b372f72996b00d0db7"
    "92b844f75efffbe4b0167f90bcf8a4a29c9ee20f65b31e745d10bb61dfedc7fa359851ca7e07e301"
    "750e7e0036982198"
)


def test_unpack_reads_published_archives(monkeypatch: pytest.MonkeyPatch) -> None:
    """Rollouts that are already public stay readable, even if constants change."""
    for name in ("QUANTA", "THERMO_QUANTA", "PREVIEW_QUANTUM", "atomic_masses"):
        monkeypatch.setattr(md_pack_rollouts, name, None)
    frames = _read(_unpack(zlib.decompress(bytes.fromhex(PUBLISHED))))
    assert len(frames) == 3
    for step, atoms in enumerate(frames):
        assert atoms.get_chemical_symbols() == ["Na", "Cl"]
        assert (atoms.info["md_step"], atoms.cell[0, 0]) == (step, 6)
        assert atoms.get_potential_energy() == -7.5 - step
        for numbers, expected, max_error in (
            (atoms.positions, [[0.1 * step, 0, 0], [0, 2.8, 0.25 * step]], 3e-6),
            (atoms.get_momenta(), [[1 + step, 0, 0], [0, 0, 2.5 * step]], 3e-4),
            (atoms.get_forces(), [[0.5 * step, 0, 0], [0, -1, 0]], 3e-4),
            (atoms.get_stress(), np.arange(6) * 1e-3 * step, 1e-12),
        ):
            np.testing.assert_allclose(numbers, expected, rtol=0, atol=max_error)


@pytest.mark.parametrize("frame", [1, 2, 1022, 1023])
@pytest.mark.parametrize("length", [1, 1024], ids=["spike", "jump"])
def test_series_with_jump_at_the_edge(frame: int, length: int) -> None:
    """A jump next to a chunk's edge isn't mistaken for a steep slope."""
    series = np.sin(np.outer(np.arange(1024), [0.1, 0.2])) / 100
    series[frame : frame + length, 0] += 1000
    _, decoded = md_pack_rollouts.encode_series(series, 2e-5)
    np.testing.assert_allclose(decoded, series, rtol=0, atol=3.0001e-5)


def test_series_patches_rounding_errors_that_add_up() -> None:
    """Values off by more than 1.5 quanta after rounding the spectrum are patched."""
    # all coefficients are rounded down at once, which adds up at one frame per column
    phases = np.outer(np.arange(64), 2 * np.array([20, 41, 41]) + 1)
    coefs = 0.45 * np.sign(np.cos(np.pi * phases / 128))
    series = idct(coefs, axis=0, norm="ortho") * 1e-5
    stream, encoded = md_pack_rollouts.encode_series(series, 1e-5)
    decoded = md_pack_rollouts.decode_series(stream, 64, 3, 1e-5)
    np.testing.assert_allclose(decoded, encoded, rtol=0, atol=1e-18)
    np.testing.assert_allclose(decoded, series, rtol=0, atol=1.5e-5)


def test_int_limits() -> None:
    """Numbers up to 2**39 - 1 survive and larger ones or differences raise."""
    ints = np.array([0, -1, 1, 2**39 - 1, 1 - 2**39])
    stream = md_pack_rollouts.encode_ints(ints)
    np.testing.assert_array_equal(md_pack_rollouts.decode_ints(stream), ints)
    with pytest.raises(ValueError, match="too large"):
        md_pack_rollouts.encode_ints(np.array([2**39]))
    column = ints[:, None] // 16
    stream = md_pack_rollouts.encode_diffs(column, order=4)
    np.testing.assert_array_equal(md_pack_rollouts.decode_diffs(stream, 1, 4), column)
    with pytest.raises(ValueError, match="too large"):
        md_pack_rollouts.encode_diffs(ints[:, None], order=4)


@pytest.mark.parametrize(
    ("function", "call_idx", "shift", "match"),
    [
        ("decode_diffs", 0, 1, "energy or stress is off by 2.[89]"),
        ("decode_diffs", 1, 1, "preview is off by 0.00[67]"),
        ("decode_series", 0, 6.1e-4, "forces is off by"),
        ("decode_series", 2, 6.1e-4, "momenta is off by"),
        ("decode_series", 3, 6.1e-6, "pos is off by"),
    ],
)
def test_pack_rejects_excess_error(
    monkeypatch: pytest.MonkeyPatch,
    function: str,
    call_idx: int,
    shift: float,
    match: str,
) -> None:
    """Packing raises if what it decodes is off by more than the documented error."""
    decode, calls = getattr(md_pack_rollouts, function), []

    def decode_wrongly(*args: object) -> np.ndarray:
        """Shift the result of one call by as little as must be noticed."""
        calls.append(args)
        return decode(*args) + shift * (len(calls) == call_idx + 1)

    monkeypatch.setattr(md_pack_rollouts, function, decode_wrongly)
    with pytest.raises(ValueError, match=match):
        _pack(_noise_rollout())


def test_check_error_limit() -> None:
    """Errors up to the limit pass; larger ones and NaN raise."""
    md_pack_rollouts.check_error("x", np.array([1.0, 2]), np.array([1.0, 1]), 1)
    for wrong in (2.01, np.nan):
        with pytest.raises(ValueError, match="packed x is off by"):
            md_pack_rollouts.check_error("x", np.array([wrong]), np.ones(1), 1)


def _change_once(old: bytes, new: bytes) -> bytes:
    """_noise_rollout text with old replaced by new once in its second frame."""
    raw = _noise_rollout()
    start = raw.index(b"\n5\n")
    assert old in raw[start:]
    return raw[:start] + raw[start:].replace(old, new, 1)


@pytest.mark.parametrize(
    ("raw", "match"),
    [
        (b"", "no frames"),
        (_noise_rollout()[:-1], "frame 4 is cut off"),
        (_noise_rollout()[:-156], "frame 4 is cut off"),
        (_noise_rollout() + b"5\n", "expected Properties"),
        (_change_once(b":momenta:R:3", b""), "expected Properties="),
        (_change_once(b"md_step=1 ", b"md_step=2 "), "md_step=1"),
        (_change_once(b"energy=-12.3 ", b""), "md_step=1, energy and stress"),
        (_change_once(b"energy=-12.3 ", b"energy=nan "), "1 has numbers that are not"),
        (
            _change_once(b"-0.00000000", b"        nan"),
            "1 has numbers that are not finite",
        ),
        (_change_once(b"energy=-12.3 ", b"energy=1e7 "), "too large"),
        (
            _noise_rollout().replace(b'stress="', b'stress="0 1 2 3 4 5 6 7 8" old="'),
            "asymmetric stress",
        ),
        (_change_once(b'Lattice="6.1', b'Lattice="6.2'), "cell or other header"),
        (_change_once(b"\nSn ", b"\nPb "), "species, cell or other"),
        (_change_once(b"\nSn  ", b"\nSn "), "cut off or not 5 lines of 156 bytes"),
        (_change_once(b'pbc="T T T"', b'pbc="T T F"'), "cell or other header"),
    ],
)
def test_pack_rejects_unexpected_text(raw: bytes, match: str) -> None:
    """Rollouts that can't be restored raise instead of losing something."""
    with pytest.raises(ValueError, match=match):
        _pack(raw)


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        (b'"format_version": 1', b'"format_version": 2', "format version 2"),
        (b'"n_frames": 5', b'"n_frames": 4', r"cannot reshape|equal division"),
    ],
)
def test_unpack_rejects_changed_file(old: bytes, new: bytes, error: str) -> None:
    """Files that don't match their own description raise instead of unpacking."""
    blob = _pack(_noise_rollout())
    with pytest.raises(ValueError, match=error):
        _unpack(blob.replace(old, new, 1))
    with pytest.raises(ValueError, match=r"expected \d+ bytes"):
        _unpack(blob[:-1])


def test_tar_is_streamable(tmp_path: Path) -> None:
    """The index and byte ranges of a tar suffice to show the head or one chunk."""
    raw = _md_rollout("nose_hoover", 1100, time_step_fs=0.5)
    model_dir = tmp_path / "runs" / "toy"
    model_dir.mkdir(parents=True)
    (model_dir / "Cu.extxyz").write_bytes(raw)
    run_info = json.dumps({"nvt_params": {"time_step_fs": 0.5}})
    (model_dir / "Cu-run-info.json").write_text(run_info)
    pack_args = ["pack", str(tmp_path / "runs"), str(tmp_path)]
    assert md_pack_rollouts.main(pack_args) == 0

    tar = (tmp_path / "toy.tar").read_bytes()
    index = json.loads(tar[512:].split(b"}", 1)[0] + b"}")
    offset, size, head_size = index["Cu.extxyz.mdz"]
    start, end = index["Cu-run-info.json"][0], sum(index["Cu-run-info.json"])
    assert tar[start:end].decode() == run_info

    frames = _read(raw)
    positions = np.array([atoms.positions.ravel() for atoms in frames])
    meta, thermo, preview, _ = md_pack_rollouts.read_head(
        tar[offset : offset + head_size]
    )
    assert meta["time_step_fs"] == 0.5
    np.testing.assert_allclose(
        preview, positions[:: meta["preview"]["stride"]], rtol=0, atol=2.5001e-3
    )
    energies = [atoms.get_potential_energy() for atoms in frames]
    np.testing.assert_allclose(thermo[:, 0], energies, rtol=0, atol=5.0001e-6)
    stresses = [atoms.get_stress(voigt=False)[np.triu_indices(3)] for atoms in frames]
    np.testing.assert_allclose(thermo[:, 1:], stresses, rtol=0, atol=5.0001e-11)
    # positions hardly need corrections only if the time step is right
    *_, pos_size = np.sum(meta["sizes"]["chunks"], axis=0)
    assert pos_size < 1000

    chunk_start = offset + head_size + sum(meta["sizes"]["chunks"][0])
    last_chunk = md_pack_rollouts.read_chunk(meta, 1, tar[chunk_start : offset + size])
    np.testing.assert_allclose(last_chunk["pos"], positions[1024:], rtol=0, atol=3e-6)


def test_pack_unpack_cli(tmp_path: Path, capfd: pytest.CaptureFixture[str]) -> None:
    """The CLI restores a model's files, naming what it skips or can't pack."""
    run_dir, out_dir = tmp_path / "runs", tmp_path / "tars"
    model_dir = run_dir / "toy_model"
    model_dir.mkdir(parents=True)
    files = {
        "Cu-nvt-toy_model.extxyz": _noise_rollout(),
        "Cu-nvt-toy_model-run-info.json": b'{"nvt_params": {"time_step_fs": 1.0}}',
        "Pt-nvt-toy_model.extxyz": _noise_rollout(3),
        "Pt-nvt-toy_model-run-info.json": b'{"nvt_params": {"time_step_fs": 2.5}}',
        "2026-12-11-toy_model-md-metrics.csv.gz": b"csv",
    }
    skipped = {
        "Ag-nvt-toy_model.part.extxyz": b"1",
        "notes.json": b"{}",
        "private.csv.gz": b"other",
    }
    for name, content in (files | skipped).items():
        (model_dir / name).write_bytes(content)
    (run_dir / "empty").mkdir()
    pack_args = ["pack", str(run_dir), str(out_dir), "--workers", "2"]
    with pytest.raises(ValueError, match=r"no finished \.extxyz rollouts in .*empty"):
        md_pack_rollouts.main(pack_args)
    pack_args += ["--models", "toy_model"]
    assert md_pack_rollouts.main(pack_args) == 0
    assert f"not packing {sorted(skipped)}" in capfd.readouterr().out

    tar_path = out_dir / "toy_model.tar"
    with tarfile.open(tar_path) as tar:
        assert {member.uname for member in tar} == {""}  # no local user names
    assert md_pack_rollouts.main(["unpack", str(tar_path), str(tmp_path / "new")]) == 0
    restored = {path.name: path.read_bytes() for path in (tmp_path / "new").glob("*/*")}
    script = Path(md_pack_rollouts.__file__)
    for symbol, time_step_fs in (("Cu", 1), ("Pt", 2.5)):  # rounded
        name = f"{symbol}-nvt-toy_model.extxyz"
        files[name] = _unpack(_pack(files[name], time_step_fs))
    assert restored == files | {script.name: script.read_bytes()}

    # rounded rollouts don't replace the originals
    with pytest.raises(FileExistsError, match="might be the unrounded original"):
        md_pack_rollouts.main(["unpack", str(tar_path), str(run_dir)])
    assert (model_dir / "Cu-nvt-toy_model.extxyz").read_bytes() == _noise_rollout()

    metadata = tmp_path / "existing/toy_model/Cu-nvt-toy_model-run-info.json"
    metadata.parent.mkdir(parents=True)
    metadata.write_bytes(b"original")
    with pytest.raises(FileExistsError):
        md_pack_rollouts.unpack_tar(str(tar_path), str(tmp_path / "existing"))
    assert metadata.read_bytes() == b"original"

    # a rollout that can't be packed or scored fails by name and leaves no tar
    tar_path.unlink()
    broken = model_dir / "Au-nvt-toy_model.extxyz"
    broken.write_bytes(b"cut off")
    with pytest.raises(FileNotFoundError, match=r"Au-nvt-toy_model-run-info"):
        md_pack_rollouts.main(pack_args)
    run_info = files["Cu-nvt-toy_model-run-info.json"]
    (model_dir / "Au-nvt-toy_model-run-info.json").write_bytes(run_info)
    with pytest.raises(ValueError, match="expected Properties") as exc:
        md_pack_rollouts.main(pack_args)
    assert exc.value.__notes__ == [f"can't pack {broken}"]
    assert list(out_dir.iterdir()) == []
    broken.unlink()
    (model_dir / "2026-12-12-md-metrics.csv.gz").write_bytes(b"csv")
    with pytest.raises(ValueError, match="only with -toy_model in it"):
        md_pack_rollouts.main(pack_args)
    # a model's own directory instead of its parent
    with pytest.raises(SystemExit):
        md_pack_rollouts.main(["pack", str(model_dir), str(out_dir)])


@pytest.mark.parametrize(
    ("name", "error", "match"),
    [
        ("../evil.mdz", tarfile.OutsideDestinationError, "outside the destination"),
        ("toy/old.npz.zst", ValueError, "unpack it with its script"),
        ("toy/cut-off.mdz", ValueError, "not found"),
    ],
)
def test_unpack_rejects_unexpected_members(
    tmp_path: Path, name: str, error: type[Exception], match: str
) -> None:
    """Nothing is written outside the output directory or restored from other files."""
    tar_path = tmp_path / "toy.tar"
    with tarfile.open(tar_path, "w") as tar:
        tar.addfile(tarfile.TarInfo(name), io.BytesIO())
    with pytest.raises(error, match=match):
        md_pack_rollouts.main(["unpack", str(tar_path), str(tmp_path / "out")])
    assert not list(tmp_path.rglob("*.extxyz"))
    assert not (tmp_path / "evil.mdz").exists()
