# /// script
# requires-python = ">=3.14"
# dependencies = ["numpy>=2"]
# ///
"""Lossless compact archive format for MD rollout extxyz files (Figshare backup).

ASE writes each atom line as ``%-2s`` plus nine `` %16.8f`` columns (positions,
momenta, forces), so every number is an exact multiple of 1e-8. pack() stores them as
integers (read straight from the text, no float round trip), frame-to-frame
differences, narrowest signed int width, byte-shuffled, and zstd-compresses that
together with the verbatim per-frame header lines (lattice, energy, stress, md_step).
unpack() rebuilds the original file byte for byte and checks its SHA-256; pack() runs
it before returning. A MAPbBr3 rollout (40,001 frames x 96 atoms) shrinks 7x, vs 4.9x
for zstd on the text. Each tar includes this script, so it can always be read back.

Usage (<run-dir>/<model>/ holds what scripts/run_md.py wrote for that model):
    # <out-dir>/<model>.tar per model: rollouts, run-info JSONs and metric CSVs
    uv run scripts/md_pack_rollouts.py pack <run-dir> <out-dir> [--models <model> ...]
    # restore the files of one tar
    uv run scripts/md_pack_rollouts.py unpack <model>.tar <out-dir>
"""

import argparse
import contextlib
import hashlib
import io
import os
import sys
import tarfile
from compression import zstd
from concurrent.futures import ProcessPoolExecutor

import numpy as np

N_COLS = 9  # pos(3) momenta(3) forces(3)
FIELD = 17  # " %16.8f"
SPECIES = 2  # "%-2s"
LINE = SPECIES + N_COLS * FIELD  # 155 characters, newline excluded
PROPERTIES = b"Properties=species:S:1:pos:R:3:momenta:R:3:forces:R:3"
DIGIT_POWERS = np.array([10**exp for exp in range(14, -1, -1)], dtype=np.int64)
CHUNK = 1_000_000  # numbers converted at a time, each taking 120 bytes of digits
FORMAT_VERSION = 1
PACKED_SUFFIX = ".npz.zst"
ZSTD_OPTIONS: dict[int, int] = {
    zstd.CompressionParameter.compression_level: 19,
    zstd.CompressionParameter.window_log: 27,
    zstd.CompressionParameter.enable_long_distance_matching: 1,
    zstd.CompressionParameter.nb_workers: 4,
}


def _parse_fields(fields: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact values x 1e8 and negative-zero mask of (n, 16) uint8 '%16.8f' text."""
    if (fields[:, 7] != ord(".")).any():
        raise ValueError("number column not in %16.8f layout")
    is_digit = (fields >= ord("0")) & (fields <= ord("9"))
    digits = np.where(is_digit, fields - ord("0"), 0).astype(np.int64)
    digits = np.delete(digits, 7, axis=1)  # drop the decimal point: 15 digit slots
    values = digits @ DIGIT_POWERS
    negative = (fields == ord("-")).any(axis=1)
    values[negative] *= -1
    return values, negative & (values == 0)


def _format_fields(values: np.ndarray, neg_zero: np.ndarray) -> np.ndarray:
    """Inverse of _parse_fields: (n, 16) uint8 right-aligned '%16.8f' text."""
    digits = (np.abs(values)[:, None] // DIGIT_POWERS) % 10  # 15 slots, 1e14..1e0
    chars = (digits + ord("0")).astype(np.uint8)
    # integer part is slots 0-6; leading zeros before the units slot (6) become spaces
    first = np.where(
        (digits[:, :6] != 0).any(axis=1), (digits[:, :6] != 0).argmax(axis=1), 6
    )
    slot = np.arange(15)
    chars[slot < first[:, None]] = ord(" ")
    sign_slot = first - 1
    if ((sign_slot < 0) & ((values < 0) | neg_zero)).any():
        raise ValueError("negative number wider than %16.8f")
    has_sign = (values < 0) | neg_zero
    chars[np.flatnonzero(has_sign), sign_slot[has_sign]] = ord("-")
    return np.insert(chars, 7, ord("."), axis=1)


def pack(raw: bytes) -> bytes:
    """Compact zstd blob of one extxyz rollout; raises unless unpack() restores it."""
    blob = _encode(raw)
    unpack(blob)  # after _encode's arrays are freed, as both peak at several GB
    return blob


def _encode(raw: bytes) -> bytes:
    """Unverified pack() blob."""
    lines = raw.split(b"\n")
    if len(lines) < 2 or lines[-1] != b"":
        raise ValueError("file is empty or cut off: it must end with a newline")
    if PROPERTIES not in lines[1].split():
        raise ValueError(f"expected {PROPERTIES.decode()}, got header {lines[1][:300]}")
    n_atoms = int(lines[0])
    block = n_atoms + 2
    if (len(lines) - 1) % block:
        raise ValueError(f"{len(lines) - 1} lines not a multiple of {block}")
    n_frames = (len(lines) - 1) // block
    counts = lines[0 : n_frames * block : block]
    if any(count != lines[0] for count in counts):
        raise ValueError("atom count line varies between frames")
    headers = b"\n".join(lines[1 : n_frames * block : block])
    atom_lines = [line for idx, line in enumerate(lines[:-1]) if idx % block >= 2]
    for idx, line in enumerate(atom_lines):
        if len(line) != LINE:  # ASE widens columns of numbers over 16 characters
            raise ValueError(
                f"frame {idx // n_atoms} atom {idx % n_atoms}: line must be {LINE} "
                f"characters (species, then 9 numbers as %16.8f), got {line!r}"
            )
    text = np.frombuffer(b"".join(atom_lines), dtype=np.uint8).reshape(
        n_frames, n_atoms, LINE
    )
    del lines, atom_lines  # the largest arrays
    species = text[0, :, :SPECIES].copy()
    if (text[:, :, :SPECIES] != species).any():
        raise ValueError("species change between frames")
    fields = text[:, :, SPECIES:].reshape(-1, N_COLS, FIELD)
    if (fields[:, :, 0] != ord(" ")).any():
        raise ValueError("number columns must be space-separated")
    numbers = fields.reshape(-1, FIELD)
    parsed = [
        _parse_fields(numbers[start : start + CHUNK, 1:])
        for start in range(0, len(numbers), CHUNK)
    ]
    values, neg_zero = (np.concatenate(parts) for parts in zip(*parsed, strict=True))
    values = values.reshape(n_frames, n_atoms, N_COLS)
    deltas = np.diff(values, axis=0, prepend=0)
    dtype = next(
        dt
        for dt in (np.int16, np.int32, np.int64)
        if np.abs(deltas).max() <= np.iinfo(dt).max
    )
    # column-major (atom-coordinate time series), then byte planes
    narrow = np.ascontiguousarray(deltas.transpose(2, 1, 0)).astype(dtype)
    shuffled = np.ascontiguousarray(
        narrow.view(np.uint8).reshape(-1, narrow.itemsize).T
    )
    buffer = io.BytesIO()
    np.savez(
        buffer,
        format_version=FORMAT_VERSION,
        sha256=np.frombuffer(hashlib.sha256(raw).digest(), dtype=np.uint8),
        shape=np.array([n_frames, n_atoms, N_COLS]),
        dtype=np.array(np.dtype(dtype).str),
        deltas=shuffled,
        neg_zero=np.flatnonzero(neg_zero),
        species=species,
        headers=np.frombuffer(headers, dtype=np.uint8),
    )
    return zstd.compress(buffer.getvalue(), options=ZSTD_OPTIONS)


def unpack(blob: bytes) -> bytes:
    """Original extxyz bytes of a pack() blob, raising if their SHA-256 differs."""
    with np.load(io.BytesIO(zstd.decompress(blob))) as data:
        if (version := int(data["format_version"])) != FORMAT_VERSION:
            raise ValueError(f"format version {version}, expected {FORMAT_VERSION}")
        sha256 = data["sha256"].tobytes()
        n_frames, n_atoms, n_cols = (int(val) for val in data["shape"])
        dtype = np.dtype(str(data["dtype"]))
        narrow = data["deltas"].T.copy().view(dtype).reshape(n_cols, n_atoms, n_frames)
        values = np.cumsum(narrow.transpose(2, 1, 0).astype(np.int64), axis=0)
        neg_zero = np.zeros(values.size, dtype=bool)
        neg_zero[data["neg_zero"]] = True
        species, headers = data["species"], data["headers"].tobytes().split(b"\n")
    values = values.ravel()
    fields = np.full((values.size, FIELD), ord(" "), dtype=np.uint8)
    for start in range(0, values.size, CHUNK):
        chunk = slice(start, start + CHUNK)
        fields[chunk, 1:] = _format_fields(values[chunk], neg_zero[chunk])
    text = np.empty((n_frames, n_atoms, LINE + 1), dtype=np.uint8)
    text[:, :, :SPECIES] = species
    text[:, :, SPECIES:LINE] = fields.reshape(n_frames, n_atoms, n_cols * FIELD)
    text[:, :, LINE] = ord("\n")
    count = f"{n_atoms}\n".encode()
    raw = b"".join(
        count + headers[idx] + b"\n" + text[idx].tobytes() for idx in range(n_frames)
    )
    if hashlib.sha256(raw).digest() != sha256:
        raise ValueError("unpacked rollout differs from the packed one")
    return raw


def pack_model(model_dir: str, out_dir: str) -> str:
    """<out_dir>/<model>.tar: packed rollouts plus run-info JSONs and CSVs as-is.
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
    if missing := sorted(set(run_infos) - set(names)):
        raise FileNotFoundError(f"{model_dir} lacks {missing}")
    as_is = run_infos + [
        name for name in names if "-md-metrics" in name and name.endswith(".csv.gz")
    ]
    if skipped := sorted(set(names) - {*rollouts, *as_is}):
        print(f"{model}: not packing {skipped}", flush=True)

    tar_path = f"{out_dir}/{model}.tar"
    try:
        with tarfile.open(f"{tar_path}.tmp", "w") as tar:

            def add(name: str, content: bytes, source: str) -> None:
                """Add a file without the local user's name and permissions."""
                info = tarfile.TarInfo(f"{model}/{name}")
                info.size, info.mtime = len(content), int(os.path.getmtime(source))
                tar.addfile(info, io.BytesIO(content))

            for path in [__file__, *(f"{model_dir}/{name}" for name in as_is)]:
                with open(path, "rb") as file:
                    add(os.path.basename(path), file.read(), path)
            for name in rollouts:
                path = f"{model_dir}/{name}"
                with open(path, "rb") as file:
                    raw = file.read()
                try:
                    blob = pack(raw)
                except ValueError as exc:
                    raise ValueError(f"can't pack {path}: {exc}") from exc
                add(f"{name}{PACKED_SUFFIX}", blob, path)
        os.replace(f"{tar_path}.tmp", tar_path)
    finally:
        with contextlib.suppress(FileNotFoundError):
            os.remove(f"{tar_path}.tmp")
    return tar_path


def unpack_tar(tar_path: str, out_dir: str) -> None:
    """Restore the files pack_model read into <out_dir>/<model>/."""
    with tarfile.open(tar_path) as tar:
        for member in tar:
            model, name = member.name.split("/")  # ValueError on any other depth
            if ".." in {model, name} or (file := tar.extractfile(member)) is None:
                raise ValueError(f"unexpected member {member.name!r} in {tar_path}")
            content = file.read()
            if name.endswith(PACKED_SUFFIX):
                name = name.removesuffix(PACKED_SUFFIX)
                content = unpack(content)
            os.makedirs(f"{out_dir}/{model}", exist_ok=True)
            out_path = f"{out_dir}/{model}/{name}"
            with open(f"{out_path}.tmp", "wb") as out:
                out.write(content)
            os.replace(f"{out_path}.tmp", out_path)
            print(out_path, flush=True)


def main(raw_args: list[str] | None = None) -> int:
    """Pack run dirs into per-model tars, or unpack one."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="cmd", required=True)
    pack_cmd = sub.add_parser("pack", help="pack <run-dir>/<model>/ dirs into tars")
    pack_cmd.add_argument("run_dir")
    pack_cmd.add_argument("out_dir")
    pack_cmd.add_argument("--workers", type=int, default=2)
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
        futures = [
            pool.submit(pack_model, f"{args.run_dir}/{model}", args.out_dir)
            for model in models
        ]
        for future in futures:
            print(future.result(), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
