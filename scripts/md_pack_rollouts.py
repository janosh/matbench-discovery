# /// script
# requires-python = ">=3.13"
# dependencies = ["ase", "numpy>=2", "scipy"]
# ///
"""Pack MD rollouts (extxyz text) into small archives that web pages can stream from.

Files shrink 140x on average (60-170x, depending on how smooth a model's forces are).
Every frame is kept. Numbers are rounded, but never off by more than MAX_ERROR (3e-6 A,
3e-4 sqrt(amu eV), 3e-4 eV/A) or half a THERMO_QUANTA (5e-6 eV, 5e-11 eV/A^3), which is
checked before anything is written. Most of a file is forces: the momenta and positions
follow from them by the velocity Verlet steps of the simulation, so only small
corrections are stored.

Each <model>.tar holds this script, so it can always be read back. A web page can show
any part of a rollout with HTTP range requests (as ``bytes=<first>-<last>``: browsers
may not send ``bytes=-<size>`` to Figshare) and DecompressionStream("deflate"):

1. index.json, from byte 512 of the tar: {file name: [offset, size]} in bytes, with the
   size of the file's head as third number for *.mdz files (rollouts). The size of the
   index is the octal number in bytes 124-135, about 160 bytes per file.
2. The head: one line of JSON (meta), then the streams ``thermo`` (energy and xx, xy,
   xz, yy, yz, zz stress of every frame) and ``preview`` (positions of every
   PREVIEW_STRIDE-th frame, to within 2.5e-3 A). meta["header"] has the parts of the
   extxyz header lines before md_step and after the stress; meta["time_step"] is in
   A sqrt(amu / eV).
3. One chunk of CHUNK_FRAMES frames, decodable on its own: the CHUNK_STREAMS. Chunks
   follow the head in order and meta["sizes"] has the size of every stream.

A stream is the zlib-compressed byte planes, lowest first, of zigzag-coded (0, -1, 1,
-2, ...) INT_BYTES-byte numbers, too wide for JavaScript's bitwise operators. ``thermo``
and ``preview`` are multiples of their quanta, one column after the other, differenced
``order`` times over time. For the chunks see decode_series (``scales`` has 2 columns,
the other series x, y, z of every atom), then read_chunk and the steps it calls.

Usage (<run-dir>/<model>/ holds what scripts/run_md.py wrote for that model):
    # one tar per model: packed rollouts, run-info JSONs and metric CSVs
    uv run scripts/md_pack_rollouts.py pack <run-dir> <out-dir> [--models <model> ...]
    # restore one tar into a new model directory
    uv run scripts/md_pack_rollouts.py unpack <model>.tar <out-dir>
"""

import argparse
import contextlib
import io
import json
import os
import re
import sys
import tarfile
import tempfile
import time
import zlib
from collections.abc import Iterator
from concurrent.futures import Executor, ProcessPoolExecutor
from functools import partial
from itertools import accumulate, batched, chain, count, islice
from typing import Any, BinaryIO

import numpy as np
from ase import units
from ase.data import atomic_masses, atomic_numbers
from scipy.fft import dct, idct

INDEX = "index.json"
SUFFIX = ".mdz"
FORMAT_VERSION = 1
N_COLS = 9  # pos(3) momenta(3) forces(3)
LINE_BYTES = 2 + 17 * N_COLS + 1  # "%-2s", N_COLS times " %16.8f", newline
PROPERTIES = "Properties=species:S:1:pos:R:3:momenta:R:3:forces:R:3"
HEADER = re.compile(r'(.*) md_step=(\d+) energy=(\S+) stress="([^"]*)"(.*)\n')
UPPER = [0, 1, 2, 4, 5, 8]  # xx xy xz yy yz zz of a flat 3x3 stress
FULL = [0, 1, 2, 1, 3, 4, 2, 4, 5]  # and the flat 3x3 stress from these
CHUNK_FRAMES = 1024  # a power of 2 keeps the transform simple for other readers
CHUNK_STREAMS = ("forces", "scales", "first_momenta", "momenta", "pos")
INT_BYTES = 5  # of every stored number: 4 would limit stresses to 0.2 eV/A^3
# in A, sqrt(amu eV), eV/A. No score uses momenta (the vDOS is that of the positions'
# differences) or forces. 10x finer ones would make files about 15% and 40% larger.
MAX_ERROR = {"pos": 3e-6, "momenta": 3e-4, "forces": 3e-4}
MAX_ERROR_QUANTA = 1.5
QUANTA = {key: val / MAX_ERROR_QUANTA for key, val in MAX_ERROR.items()} | {
    "scales": 2e-6
}
# energy in eV, UPPER stress in eV/A^3. The pressure histogram score moves by a whole
# step when rounding takes a frame across the edge of a bin: at 1e-10 that happened to
# none of 450 rollouts, at 1e-9 to 3, at 1e-7 to 73.
THERMO_QUANTA = [1e-5, *[1e-10] * 6]
PREVIEW_STRIDE = 20
PREVIEW_QUANTUM = 5e-3  # A


def _read_frames(
    file: BinaryIO,
) -> Iterator[tuple[tuple[list[str], list[str]], list[float], np.ndarray]]:
    """Read an extxyz rollout: what all its frames share (species, text of the header
    before md_step and after the stress), and each frame's thermo row and numbers
    (n_atoms, N_COLS).
    """
    shared = None
    for idx in count():
        if not (count_line := file.readline()):
            break
        header = file.readline().decode()
        match = HEADER.fullmatch(header)
        if not match or int(match[2]) != idx or PROPERTIES not in header.split():
            raise ValueError(
                f"expected {PROPERTIES}, md_step={idx}, energy and stress in {header!r}"
            )
        before, _, energy, stress_text, after = match.groups()
        n_atoms = int(count_line)
        text = b"".join(islice(file, n_atoms))
        cells = text.split()
        if (len(cells), len(text)) != (n_atoms * (1 + N_COLS), n_atoms * LINE_BYTES):
            raise ValueError(
                f"frame {idx} is cut off or not {n_atoms} lines of {LINE_BYTES} bytes"
            )
        species = [symbol.decode() for symbol in cells[:: 1 + N_COLS]]
        del cells[:: 1 + N_COLS]
        shared = shared or (species, [before, after])
        if shared != (species, [before, after]):
            raise ValueError(f"species, cell or other header entries change at {idx=}")
        numbers = np.fromiter(map(float, cells), float, len(cells))
        stress = np.array(stress_text.split(), dtype=float).reshape(3, 3)
        thermo = [float(energy), *stress.ravel()[UPPER]]
        if not (np.isfinite(numbers).all() and np.isfinite(thermo).all()):
            raise ValueError(f"frame {idx} has numbers that are not finite")
        if (stress != stress.T).any():
            raise ValueError(f"frame {idx} has an asymmetric stress")
        yield shared, thermo, numbers.reshape(n_atoms, N_COLS)
    if not shared:
        raise ValueError("file has no frames")


def encode_ints(ints: np.ndarray) -> bytes:
    """Stream of whole numbers (see the module docstring)."""
    if not np.abs(ints).max(initial=0) < 2 ** (8 * INT_BYTES - 1):  # or NaN
        raise ValueError("number too large to store")
    ints = ints.astype(np.int64).ravel()
    zigzag = ((ints << 1) ^ (ints >> 63)).astype("<u8")
    planes = zigzag.view(np.uint8).reshape(-1, 8)[:, :INT_BYTES].T.tobytes()
    # Z_FILTERED suits small numbers: 4-7% smaller than the default strategy
    deflate = zlib.compressobj(9, zlib.DEFLATED, 15, 6, zlib.Z_FILTERED)
    return deflate.compress(planes) + deflate.flush()


def decode_ints(stream: bytes) -> np.ndarray:
    """Inverse of encode_ints: flat int64 array."""
    planes = np.frombuffer(zlib.decompress(stream), np.uint8).reshape(INT_BYTES, -1)
    zigzag = np.pad(planes.T, ((0, 0), (0, 8 - INT_BYTES))).copy().view("<i8").ravel()
    return (zigzag >> 1) ^ -(zigzag & 1)


def encode_diffs(ints: np.ndarray, order: int) -> bytes:
    """Stream of a smooth time series (n_frames, n_cols) of whole numbers."""
    for _ in range(order):
        ints = np.diff(ints, axis=0, prepend=0)
    return encode_ints(ints.T)


def decode_diffs(stream: bytes, n_cols: int, order: int) -> np.ndarray:
    """Inverse of encode_diffs."""
    ints = decode_ints(stream).reshape(n_cols, -1).T
    for _ in range(order):
        ints = np.cumsum(ints, axis=0)
    return ints


def _trend_basis(n_frames: int) -> np.ndarray:
    """Columns t and t^2 for t from -1 (first frame) to 1 (last frame)."""
    time = np.linspace(-1, 1, n_frames)[:, None]
    return np.hstack([time, time**2])


def encode_series(series: np.ndarray, quantum: float) -> tuple[bytes, np.ndarray]:
    """Stream of a time series (n_frames, n_cols), and the series as decoded from it."""
    n_frames = len(series)
    first = np.rint(series[0] / quantum)
    target = series / quantum - first
    coefs = dct(target, axis=0, norm="ortho")
    # The transform treats both ends as flat. The kinks there leak into all frequencies,
    # doubling the size, unless a parabola takes up the slopes. Fit it to the highest
    # frequencies, where leakage dominates, then to all in proportion to their size.
    basis = _trend_basis(n_frames)
    leakage = dct(basis, axis=0, norm="ortho")
    weights = np.linspace(0, 1, n_frames)[:, None] ** 4
    for _ in range(3):
        trend = np.linalg.lstsq(leakage * weights, coefs * weights)[0]
        power = ((coefs - leakage @ trend) ** 2).mean(axis=1, keepdims=True)
        weights = (power + 0.1) ** -0.5
    trend = np.rint(trend)
    trend[:, (np.abs(trend) > 2**26).any(axis=0)] = 0  # jump or spike, not a slope
    coefs = np.rint(coefs - leakage @ trend)
    decoded = basis @ trend + idct(coefs, axis=0, norm="ortho")
    # rounding errors rarely add up: patch the values that are off too far
    errors = (target - decoded).ravel()
    patched = np.flatnonzero(np.abs(errors) > MAX_ERROR_QUANTA)
    patches = np.rint(errors[patched])
    decoded.ravel()[patched] += patches
    parts = (first, trend, coefs, np.diff(patched, prepend=0), patches)
    stream = encode_ints(np.concatenate([np.ravel(part) for part in parts]))
    return stream, (decoded + first) * quantum


def decode_series(
    stream: bytes, n_frames: int, n_cols: int, quantum: float
) -> np.ndarray:
    """Time series (n_frames, n_cols) from an encode_series stream, which has in units
    of quantum: first frame (n_cols), factors of t and t^2 (2, n_cols), orthonormal
    DCT-II coefficients (n_frames, n_cols), then the gaps between the flat indices of
    patched values and what to add to these.
    """
    ends = np.cumsum([n_cols, 2 * n_cols, n_frames * n_cols])
    first, trend, coefs, patches = np.split(decode_ints(stream), ends)
    series = _trend_basis(n_frames) @ trend.reshape(2, n_cols)
    series += idct(coefs.reshape(n_frames, n_cols).astype(float), axis=0, norm="ortho")
    gaps, patches = np.split(patches, 2)
    series.ravel()[np.cumsum(gaps)] += patches
    return (series + first) * quantum


def _kicks(forces: np.ndarray, masses: np.ndarray, time_step: float) -> np.ndarray:
    """Momentum gained in half a time step with the center of mass held fixed."""
    per_atom = forces.reshape(len(forces), -1, 3)
    net_force = per_atom.sum(axis=1, keepdims=True)
    share = (masses / masses.sum())[:, None]
    return time_step / 2 * (per_atom - share * net_force).reshape(forces.shape)


def _fit_scales(momenta: np.ndarray, kicks: np.ndarray) -> np.ndarray:
    """Thermostat scales (n_frames, 2) that _momentum_path needs to reproduce momenta,
    by least squares over all atoms. Zeros where they can't be told.
    """
    before = np.roll(momenta, 1, axis=0)
    both_kicks = kicks + np.roll(kicks, 1, axis=0)
    dot = partial(np.einsum, "ij,ij->i")  # over all atoms, for each frame
    mom_mom, mom_kick = dot(before, before), dot(before, both_kicks)
    kick_kick = dot(both_kicks, both_kicks)
    mom_new, kick_new = dot(before, momenta), dot(both_kicks, momenta)
    full = mom_new * kick_kick - kick_new * mom_kick
    second = kick_new * mom_mom - mom_new * mom_kick
    with np.errstate(divide="ignore", invalid="ignore"):
        scales = np.stack([full, second]) / (mom_mom * kick_kick - mom_kick**2) - 1
    scales = scales.T
    scales[0] = scales[min(1, len(scales) - 1)]  # unused: no step before frame 0
    scales[~(np.abs(scales) < 0.1).all(axis=1)] = 0
    return scales


def _momentum_path(
    first: np.ndarray, scales: np.ndarray, kicks: np.ndarray
) -> np.ndarray:
    """Momenta from velocity Verlet steps between two thermostat half steps. Row n of
    scales has how much (minus 1) the step to frame n scales the momenta of frame n-1
    in total, and how much its second half alone, which also scales the kicks.
    """
    path = np.empty_like(kicks)
    path[0] = first
    for idx, (full, second) in enumerate(scales[1:] + 1, start=1):
        path[idx] = full * path[idx - 1] + second * (kicks[idx - 1] + kicks[idx])
    return path


def _displacements(
    momenta: np.ndarray,
    scales: np.ndarray,
    kicks: np.ndarray,
    masses: np.ndarray,
    time_step: float,
) -> np.ndarray:
    """Displacements since the first frame by the same steps as _momentum_path."""
    first_half = (1 + scales[1:, :1]) / (1 + scales[1:, 1:])
    midpoint = first_half * momenta[:-1] + kicks[:-1]
    steps = midpoint * time_step / np.repeat(masses, 3)
    return np.concatenate([np.zeros_like(momenta[:1]), np.cumsum(steps, axis=0)])


def _encode_chunk(
    fields: dict[str, np.ndarray], masses: np.ndarray, time_step: float
) -> list[bytes]:
    """CHUNK_STREAMS of a chunk's pos, momenta and forces (n_frames, 3 * n_atoms).
    Every step builds on the decoded numbers of the one before, as in read_chunk.
    """
    quantum = QUANTA["momenta"]
    forces_stream, forces = encode_series(fields["forces"], QUANTA["forces"])
    kicks = _kicks(forces, masses, time_step)
    scales = _fit_scales(fields["momenta"], kicks)
    scales_stream, scales = encode_series(scales, QUANTA["scales"])
    first = np.rint(fields["momenta"][0] / quantum)
    path = _momentum_path(first * quantum, scales, kicks)
    momenta_stream, rest = encode_series(fields["momenta"] - path, quantum)
    path = _displacements(path + rest, scales, kicks, masses, time_step)
    pos_stream, _ = encode_series(fields["pos"] - path, QUANTA["pos"])
    return [
        forces_stream,
        scales_stream,
        encode_ints(first),
        momenta_stream,
        pos_stream,
    ]


def _cut(data: bytes, sizes: list[int]) -> list[bytes]:
    """Consecutive parts of data with these sizes."""
    if sum(sizes) != len(data):
        raise ValueError(f"expected {sum(sizes)} bytes, got {len(data)}")
    return [
        data[end - size : end]
        for size, end in zip(sizes, accumulate(sizes), strict=True)
    ]


def read_chunk(
    meta: dict[str, Any], chunk_idx: int, data: bytes
) -> dict[str, np.ndarray]:
    """Decode the ``pos``, ``momenta`` and ``forces`` (n_frames, 3 * n_atoms) of one
    chunk of a packed rollout from its bytes.
    """
    n_cols, quanta = 3 * len(meta["species"]), meta["quanta"]
    masses, time_step = np.array(meta["masses"]), meta["time_step"]
    start = chunk_idx * meta["chunk_frames"]
    n_frames = min(meta["chunk_frames"], meta["n_frames"] - start)
    streams = dict(
        zip(CHUNK_STREAMS, _cut(data, meta["sizes"]["chunks"][chunk_idx]), strict=True)
    )
    forces, scales, momenta, pos = (
        decode_series(
            streams[key], n_frames, 2 if key == "scales" else n_cols, quanta[key]
        )
        for key in ("forces", "scales", "momenta", "pos")
    )
    kicks = _kicks(forces, masses, time_step)
    first = decode_ints(streams["first_momenta"]) * quanta["momenta"]
    momenta += _momentum_path(first, scales, kicks)
    pos += _displacements(momenta, scales, kicks, masses, time_step)
    return {"pos": pos, "momenta": momenta, "forces": forces}


def read_head(blob: bytes) -> tuple[dict[str, Any], np.ndarray, np.ndarray, int]:
    """Read meta, thermo (n_frames, 7), preview positions (n_preview_frames, 3 *
    n_atoms) and the size of the head that starts a packed rollout.
    """
    start = blob.index(b"\n") + 1
    meta = json.loads(blob[:start])
    if (version := meta["format_version"]) != FORMAT_VERSION:
        raise ValueError(f"format version {version}, expected {FORMAT_VERSION}")
    sizes = [meta["sizes"][key] for key in ("thermo", "preview")]
    head_size = start + sum(sizes)
    streams = _cut(blob[start:head_size], sizes)
    thermo, preview = (
        decode_diffs(stream, n_cols, meta[key]["order"]) * meta[key]["quanta"]
        for key, stream, n_cols in zip(
            ("thermo", "preview"), streams, (7, 3 * len(meta["species"])), strict=True
        )
    )
    return meta, thermo, preview, head_size


def check_error(name: str, new: np.ndarray, old: np.ndarray, limit: float) -> None:
    """Raise if any number is off by more than limit, give or take float round-off."""
    if not (error := np.abs(new - old).max()) <= limit * (1 + 1e-6):
        raise ValueError(f"packed {name} is off by {error:.3g}, limit {limit:.3g}")


def pack(file: BinaryIO, time_step_fs: float) -> tuple[bytes, int]:
    """Pack an extxyz rollout with a frame per time step. Returns the packed bytes and
    the size of their head. Raises unless they decode to within MAX_ERROR.
    """
    frames = _read_frames(file)
    first_frame = next(frames)
    species, header = first_frame[0]
    masses = atomic_masses[[atomic_numbers[symbol] for symbol in species]]
    sizes: dict[str, Any] = {"thermo": 0, "preview": 0, "chunks": []}
    meta: dict[str, Any] = {
        "format_version": FORMAT_VERSION,
        "n_frames": 0,
        "chunk_frames": CHUNK_FRAMES,
        "time_step_fs": time_step_fs,
        "time_step": time_step_fs * units.fs,  # in A sqrt(amu / eV)
        "species": species,
        "masses": masses.tolist(),
        "header": header,
        "quanta": QUANTA,
        "thermo": {"quanta": THERMO_QUANTA, "order": 4},
        "preview": {"quanta": PREVIEW_QUANTUM, "order": 2, "stride": PREVIEW_STRIDE},
        "sizes": sizes,
    }
    thermo_rows, previewed, chunks = [], [], []
    for batch in batched(chain([first_frame], frames), CHUNK_FRAMES, strict=False):
        _, batch_thermo, batch_numbers = zip(*batch, strict=True)
        numbers = np.stack(batch_numbers)
        fields = {
            key: numbers[:, :, col : col + 3].reshape(len(batch), -1)
            for key, col in (("pos", 0), ("momenta", 3), ("forces", 6))
        }
        start = meta["n_frames"]
        try:
            streams = _encode_chunk(fields, masses, meta["time_step"])
            chunks.append(b"".join(streams))
            sizes["chunks"].append([len(stream) for stream in streams])
            meta["n_frames"] += len(batch)
            decoded = read_chunk(meta, len(chunks) - 1, chunks[-1])
            for key, limit in MAX_ERROR.items():
                check_error(key, decoded[key], fields[key], limit)
        except ValueError as exc:
            exc.add_note(f"in the chunk from frame {start}")
            raise
        thermo_rows += batch_thermo
        previewed.append(fields["pos"][-start % PREVIEW_STRIDE :: PREVIEW_STRIDE])

    thermo, positions = np.array(thermo_rows), np.concatenate(previewed)
    head = [
        encode_diffs(np.rint(thermo / THERMO_QUANTA), meta["thermo"]["order"]),
        encode_diffs(np.rint(positions / PREVIEW_QUANTUM), meta["preview"]["order"]),
    ]
    sizes |= {"thermo": len(head[0]), "preview": len(head[1])}
    blob = b"".join([json.dumps(meta).encode(), b"\n", *head, *chunks])
    _, new_thermo, preview, head_size = read_head(blob)
    half = np.array(THERMO_QUANTA) / 2
    check_error("energy or stress", new_thermo / half, thermo / half, 1)
    check_error("preview", preview, positions, PREVIEW_QUANTUM / 2)
    return blob, head_size


def unpack(blob: bytes) -> Iterator[bytes]:
    """Restore the extxyz text of every frame of a packed rollout."""
    meta, thermo, _, head_size = read_head(blob)
    before, after = meta["header"]
    atom_lines = "".join(
        f"{symbol:<2}{' %16.8f' * N_COLS}\n" for symbol in meta["species"]
    )
    data = _cut(blob[head_size:], [sum(sizes) for sizes in meta["sizes"]["chunks"]])
    chunks = (read_chunk(meta, idx, part) for idx, part in enumerate(data))
    frames = chain.from_iterable(
        zip(chunk["pos"], chunk["momenta"], chunk["forces"], strict=True)
        for chunk in chunks
    )
    for step, (row, fields) in enumerate(zip(thermo, frames, strict=True)):
        stress = " ".join(f"{val:.10f}" for val in row[1:][FULL])
        numbers = np.hstack([field.reshape(-1, 3) for field in fields])
        yield (
            f"{len(numbers)}\n{before} md_step={step} energy={row[0]:.5f} "
            f'stress="{stress}"{after}\n{atom_lines % tuple(numbers.flat)}'
        ).encode()


def _pack_file(path: str) -> tuple[bytes, int]:
    """pack() the rollout at path, which needs its run-info file next to it."""
    try:
        with open(f"{path.removesuffix('.extxyz')}-run-info.json", "rb") as file:
            time_step_fs = json.load(file)["nvt_params"]["time_step_fs"]
        with open(path, "rb") as file:
            return pack(file, time_step_fs)
    except Exception as exc:
        exc.add_note(f"can't pack {os.path.normpath(path)}")
        raise


def pack_model(model_dir: str, out_dir: str, pool: Executor) -> str:
    """Write <out_dir>/<model>.tar: packed rollouts plus run-info JSONs and CSVs as-is.
    Raises on a rollout that can't be packed or lacks its run-info, without which it
    can't be scored.
    """
    model = os.path.basename(os.path.abspath(model_dir))
    names = sorted(os.listdir(model_dir))
    rollouts = [
        name
        for name in names
        if name.endswith(".extxyz") and not name.endswith(".part.extxyz")
    ]
    if not rollouts:
        raise ValueError(f"no finished .extxyz rollouts in {model_dir}")
    run_infos = [f"{name.removesuffix('.extxyz')}-run-info.json" for name in rollouts]
    csvs = [
        name for name in names if "-md-metrics" in name and name.endswith(".csv.gz")
    ]
    if wrong := [name for name in csvs if f"-{model}-md-metrics" not in name]:
        raise ValueError(f"run_md.py --rescore finds {wrong} only with -{model} in it")
    if skipped := sorted(set(names) - {*rollouts, *run_infos, *csvs}):
        print(f"{model}: not packing {skipped}", flush=True)

    tar_path = f"{out_dir}/{model}.tar"
    try:
        with tarfile.open(f"{tar_path}.tmp", "w") as tar:
            index: dict[str, list[int]] = {}

            def add(name: str, content: bytes, *head_size: int) -> None:
                """Add a file without the local user's name and permissions."""
                info = tarfile.TarInfo(f"{model}/{name}")
                info.size, info.mtime = len(content), int(time.time())
                tar.addfile(info, io.BytesIO(content))
                n_blocks = -(-len(content) // tarfile.BLOCKSIZE)
                offset = tar.offset - n_blocks * tarfile.BLOCKSIZE
                index[name] = [offset, len(content), *head_size]

            # room for the index, which is known once everything else is written
            script = os.path.basename(__file__)
            all_names = [script, *run_infos, *csvs, *rollouts]
            room = len(json.dumps(all_names)) + 64 * len(all_names)
            add(INDEX, b" " * room)
            if index.pop(INDEX)[0] != tarfile.BLOCKSIZE:
                raise ValueError(f"{model=} must be shorter and ASCII")
            for path in [__file__, *(f"{model_dir}/{x}" for x in run_infos + csvs)]:
                with open(path, "rb") as file:
                    add(os.path.basename(path), file.read())
            packed = pool.map(_pack_file, [f"{model_dir}/{name}" for name in rollouts])
            for name, (blob, head_size) in zip(rollouts, packed, strict=True):
                add(f"{name}{SUFFIX}", blob, head_size)
        content = json.dumps(index).encode()
        if len(content) > room:
            raise ValueError(f"no room for {content=} in {room} bytes")
        with open(f"{tar_path}.tmp", "r+b") as file:
            file.seek(tarfile.BLOCKSIZE)
            file.write(content)
        os.replace(f"{tar_path}.tmp", tar_path)
    finally:
        with contextlib.suppress(FileNotFoundError):
            os.remove(f"{tar_path}.tmp")
    return tar_path


def unpack_tar(tar_path: str, out_dir: str) -> None:
    """Restore a single model in a new directory without replacing any originals."""
    os.makedirs(out_dir, exist_ok=True)
    with tarfile.open(tar_path) as tar, tempfile.TemporaryDirectory(dir=out_dir) as tmp:
        members = [info for info in tar if os.path.basename(info.name) != INDEX]
        if not any(info.name.endswith(SUFFIX) for info in members):
            raise ValueError(f"no *{SUFFIX} in {tar_path}: unpack it with its script")
        model = members[0].name.partition("/")[0]
        dest = f"{out_dir}/{model}"
        for info in members:
            tarfile.data_filter(info, tmp)
            if (
                not info.isfile()
                or not model
                or model in {".", ".."}
                or info.name != f"{model}/{os.path.basename(info.name)}"
            ):
                raise ValueError(f"Unexpected member {info.name}")
        if os.path.lexists(dest):
            raise FileExistsError(f"{dest} might be the unrounded original")
        for info in members:
            name = os.path.basename(info.name)
            if (file := tar.extractfile(info)) is None:
                raise ValueError(f"Unreadable tar member {info.name}")
            with file, open(f"{tmp}/{name.removesuffix(SUFFIX)}", "xb") as out:
                if name.endswith(SUFFIX):
                    out.writelines(unpack(file.read()))
                else:
                    out.write(file.read())
        os.rename(tmp, dest)
        print(dest, flush=True)


def main(raw_args: list[str] | None = None) -> int:
    """Pack run dirs into per-model tars, or unpack one tar."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="cmd", required=True)
    pack_cmd = sub.add_parser("pack", help="pack <run-dir>/<model>/ dirs")
    pack_cmd.add_argument("run_dir")
    pack_cmd.add_argument("out_dir")
    pack_cmd.add_argument(
        "--workers", type=int, default=2, help="rollouts to pack at the same time"
    )
    pack_cmd.add_argument("--models", nargs="+", help="subset of model dirs")
    unpack_cmd = sub.add_parser("unpack", help="restore the files of one tar")
    unpack_cmd.add_argument("tar")
    unpack_cmd.add_argument("out_dir")
    args = parser.parse_args(raw_args)
    if args.cmd == "unpack":
        unpack_tar(args.tar, args.out_dir)
        return 0
    models = args.models or sorted(
        name
        for name in os.listdir(args.run_dir)
        if os.path.isdir(f"{args.run_dir}/{name}")
    )
    if not models:
        parser.error(f"{args.run_dir} has no <model>/ directories")
    os.makedirs(args.out_dir, exist_ok=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for model in models:
            model_dir = f"{args.run_dir}/{model}"
            tar_path = pack_model(model_dir, args.out_dir, pool)
            print(tar_path, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
