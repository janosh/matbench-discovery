"""Model YAML metadata: round-trip updates, file refs and canonical artifact names."""

import hashlib
import os
import posixpath
import re
from collections.abc import Callable, Iterator, Mapping
from datetime import date
from decimal import Decimal, InvalidOperation
from typing import Any, Final, NotRequired, TypedDict

from filelock import BaseFileLock, FileLock
from ruamel.yaml import YAML
from ruamel.yaml.comments import CommentedMap

from matbench_discovery import atomic_output_path

round_trip_yaml = YAML()  # round-trippable YAML for updating model metadata files
round_trip_yaml.preserve_quotes = True
round_trip_yaml.width = 1000  # avoid changing line wrapping
round_trip_yaml.indent(mapping=2, sequence=2, offset=0)

# fixed home for YAML write locks, deliberately independent of TMPDIR (see
# update_yaml_file) and outside the repo
YAML_LOCK_DIR: Final = os.path.expanduser("~/.cache/matbench-discovery/locks")

ISO_DATE_PATTERN: Final = re.compile(r"^\d{4}-\d{2}-\d{2}$")
MOYO_VERSION_PATTERN: Final = re.compile(
    r"^[0-9]+(?:\.[0-9]+)*(?:[-+][0-9A-Za-z.-]+)?$"
)
_GEO_OPT_ANALYSIS_SUFFIX: Final = re.compile(
    r"^geo-opt-symprec=([^=]+)-moyo=([^=]+)\.csv\.gz$"
)

# role -> suffix after ``YYYY-MM-DD-``
ARTIFACT_SUFFIXES: Final[dict[str, str]] = {
    "discovery": "discovery.csv.gz",
    "discovery_run_info": "discovery-run-info.json",
    "geo_opt": "geo-opt.jsonl.gz",
    "geo_opt_index": "geo-opt-index.json.gz",
    "phonons_kappa_103": "phonons-kappa-103.json.gz",
    "phonons_kappa_103_forces": "phonons-kappa-103-forces.h5",
    "phonons_kappa_103_phonons": "phonons-kappa-103-phonons.json.gz",
    "phonons_kappa_103_run_info": "phonons-kappa-103-run-info.json",
    "md_metrics": "md-metrics.csv.gz",
    "diatomics": "diatomics.json.gz",
}

# ``file`` is a reproducibility run's artifact (metrics.<task>.reproducibility.runs)
_FILE_REF_KEYS: Final = frozenset(
    {
        "pred_file",
        "index_file",
        "analysis_file",
        "force_file",
        "phonon_file",
        "run_info_file",
        "file",
    }
)
# Tasks that require forces (not applicable when targets == "E")
FORCE_TASKS: Final = frozenset({"geo_opt", "phonons", "md", "diatomics"})
_COVERAGE_META_KEYS: Final = frozenset({"status", "reason"})


def commented_map_with_units(
    mapping: Mapping[str, Any], units: Mapping[str, str]
) -> CommentedMap:
    """Build a YAML block with unit comments on matching keys."""
    block = CommentedMap(mapping)
    for key in block:
        if unit := units.get(key):
            block.yaml_add_eol_comment(unit, key, column=1)
    return block


class FileRef(TypedDict):
    """Local path plus optional download URL and content checksums."""

    name: str
    url: NotRequired[str]
    size: NotRequired[int]
    md5: NotRequired[str]


def task_coverage(metadata: dict[str, Any], task: str) -> tuple[str, str | None]:
    """Derive task coverage from metrics, targets, and lifecycle.

    Precedence:
    1. Explicit ``metrics.<task>.status`` (optional exception note, e.g.
       ``metrics.md: {status: pending, reason: ...}``)
    2. Metrics results present → complete
    3. ``lifecycle: aborted`` → not_available
    4. ``targets: E`` for force tasks → not_applicable
    5. Else → pending
    """
    # `or {}`: YAML `metrics:` / `metrics.<task>:` with no value load as None
    task_metrics = (metadata.get("metrics") or {}).get(task) or {}
    if (status := task_metrics.get("status")) is not None:
        return status, task_metrics.get("reason")
    if task_metrics.keys() - _COVERAGE_META_KEYS:
        return "complete", None

    if metadata.get("lifecycle") == "aborted":
        return "not_available", None
    if metadata.get("targets") == "E" and task in FORCE_TASKS:
        return "not_applicable", "energy-only (no forces)"
    return "pending", None


def make_file_ref(
    name: str,
    *,
    url: str | None = None,
    size: int | None = None,
    md5: str | None = None,
) -> FileRef:
    """Build a file reference; ``size``/``md5`` must both be set or both omitted."""
    if (size is None) ^ (md5 is None):
        raise ValueError("size and md5 must both be set or both omitted")
    if name.startswith("models/"):
        parse_artifact_filename(name)
    ref: FileRef = {"name": name}
    if url is not None:
        ref["url"] = url
    if size is not None and md5 is not None:
        ref["size"], ref["md5"] = size, md5
    return ref


def merge_file_ref(
    existing: object,
    name: str,
    *,
    url: str | None = None,
    replace: bool = False,
) -> FileRef:
    """Build an updated file ref, retaining metadata when its path is unchanged.

    The existing URL and checksum pair survive only when ``name`` still identifies
    the same artifact. A new explicit URL replaces the existing URL and drops the
    old checksums (they describe the old upload). ``replace=True`` deliberately
    drops all old metadata.
    """
    size = md5 = None
    if not replace and file_ref_name(existing) == name:
        existing_url = file_ref_url(existing)
        same_upload = url is None or url == existing_url
        url = url or existing_url
        if same_upload and isinstance(existing, dict):
            existing_size, existing_md5 = existing.get("size"), existing.get("md5")
            if isinstance(existing_size, int) and isinstance(existing_md5, str):
                size, md5 = existing_size, existing_md5
    return make_file_ref(name, url=url, size=size, md5=md5)


def file_ref_name(ref: object) -> str | None:
    """Return the local path from a nested file reference."""
    name = ref.get("name") if isinstance(ref, dict) else None
    return name if isinstance(name, str) else None


def file_ref_url(ref: object) -> str | None:
    """Return the download URL from a nested file ref, if present."""
    url = ref.get("url") if isinstance(ref, dict) else None
    return url if isinstance(url, str) else None


def iter_file_refs(
    value: object, prefix: tuple[str | int, ...] = ()
) -> Iterator[tuple[tuple[str | int, ...], str]]:
    """Yield key paths (dict keys, list indices) and names of nested artifact refs."""
    if isinstance(value, list):
        for idx, item in enumerate(value):
            yield from iter_file_refs(item, (*prefix, idx))
        return
    if not isinstance(value, dict):
        return
    for key, nested in value.items():
        if not isinstance(key, str):
            continue
        key_path = (*prefix, key)
        if key in _FILE_REF_KEYS:
            if nested is None:
                continue
            if (name := file_ref_name(nested)) is None:
                raise ValueError(f"Invalid FileRef at {'.'.join(map(str, key_path))}")
            yield key_path, name
        elif isinstance(nested, dict | list):
            yield from iter_file_refs(nested, key_path)


def canonical_scientific_notation(value: float | str | Decimal) -> str:
    """Format a positive finite number without exponent padding (e.g. ``1e-5``)."""
    try:
        decimal_value = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValueError(f"Invalid numeric value {value!r}") from exc
    if not decimal_value.is_finite() or decimal_value <= 0:
        raise ValueError(f"Expected a positive finite number, got {value!r}")

    mantissa, _, exponent = f"{decimal_value.normalize():e}".partition("e")
    return f"{mantissa.rstrip('0').rstrip('.')}e{int(exponent)}"


def symprec_key(symprec: float | str | Decimal) -> str:
    """YAML key of one symprec's geo-opt metrics; readers must build it the same way."""
    return f"symprec={canonical_scientific_notation(symprec)}"


def _iso_date(value: date | str) -> str:
    """Return a validated ISO calendar date."""
    iso_date = value.isoformat() if isinstance(value, date) else value
    if not ISO_DATE_PATTERN.fullmatch(iso_date):
        raise ValueError(f"Expected an ISO date, got {value!r}")
    try:
        date.fromisoformat(iso_date)
    except ValueError as exc:
        raise ValueError(f"Invalid ISO date {value!r}") from exc
    return iso_date


def artifact_date_from_prefix(prefix: str, *, fallback: str) -> str:
    """Return the leading ISO date from an artifact prefix, else ``fallback``."""
    try:
        return _iso_date(os.path.basename(prefix)[:10])
    except ValueError:
        return fallback


def artifact_filename(
    artifact_date: date | str,
    role: str,
    *,
    symprec: float | str | Decimal | None = None,
    moyo_version: str | None = None,
) -> str:
    """Return a canonical dated artifact basename for ``role``."""
    iso_date = _iso_date(artifact_date)
    if role == "geo_opt_paired":
        if (
            symprec is not None
            or not moyo_version
            or not MOYO_VERSION_PATTERN.fullmatch(moyo_version)
        ):
            raise ValueError(
                "geo_opt_paired requires a valid moyo_version and no symprec"
            )
        suffix = f"geo-opt-moyo={moyo_version}.parquet"
    elif role == "geo_opt_analysis":
        if symprec is None or moyo_version is None:
            raise ValueError(
                "symprec and moyo_version are required for geo_opt_analysis"
            )
        if not MOYO_VERSION_PATTERN.fullmatch(moyo_version):
            raise ValueError(f"Invalid moyo version {moyo_version!r}")
        suffix = f"geo-opt-{symprec_key(symprec)}-moyo={moyo_version}.csv.gz"
    else:
        if symprec is not None or moyo_version is not None:
            raise ValueError("symprec and moyo_version are only for geo_opt_analysis")
        if (suffix := ARTIFACT_SUFFIXES.get(role)) is None:
            raise ValueError(f"Unknown artifact role {role!r}")
    return f"{iso_date}-{suffix}"


def validate_artifact_path(name: str, model_dir: str) -> None:
    """Validate a POSIX artifact name (``models/<family>/<key>/...``, relative to the
    cache dir) within its model directory.
    """
    if "\\" in name or not posixpath.normpath(name).startswith(f"{model_dir}/"):
        raise ValueError(f"Artifact {name!r} must live under {model_dir!r}")
    parse_artifact_filename(posixpath.basename(name))


def parse_artifact_filename(filename: str) -> str:
    """Validate a canonical artifact filename and return its role key."""
    basename = os.path.basename(filename)
    if not ISO_DATE_PATTERN.match(basename[:10]) or basename[10:11] != "-":
        raise ValueError(f"Not a canonical model artifact filename: {filename!r}")
    artifact_date, suffix = basename[:10], basename[11:]
    _iso_date(artifact_date)
    for role, expected_suffix in ARTIFACT_SUFFIXES.items():
        if suffix == expected_suffix:
            return role
    if (
        match := re.fullmatch(r"geo-opt-moyo=(.+)\.parquet", suffix)
    ) and MOYO_VERSION_PATTERN.fullmatch(match[1]):
        return "geo_opt_paired"
    if match := _GEO_OPT_ANALYSIS_SUFFIX.fullmatch(suffix):
        symprec, moyo_version = match.groups()
        if (
            artifact_filename(
                artifact_date,
                "geo_opt_analysis",
                symprec=symprec,
                moyo_version=moyo_version,
            )
            == basename
        ):
            return "geo_opt_analysis"
    raise ValueError(f"Not a canonical model artifact filename: {filename!r}")


def paired_symmetry_name(names: Mapping[float, str]) -> str:
    """Require the same directory, date and algorithm version on both CSV inputs."""
    paired = set()
    for prec, name in names.items():
        directory, basename = posixpath.split(name)
        version = basename.split("-moyo=")[-1].removesuffix(".csv.gz")
        if basename != artifact_filename(
            basename[:10], "geo_opt_analysis", symprec=prec, moyo_version=version
        ):
            raise ValueError(f"Unexpected symmetry input {name}")
        filename = artifact_filename(
            basename[:10], "geo_opt_paired", moyo_version=version
        )
        paired.add(f"{directory}/{filename}" if directory else filename)
    if len(paired) != 1:
        raise ValueError("Mismatched symmetry paths, dates or moyo versions")
    return paired.pop()


def file_lock(path: str) -> BaseFileLock:
    """Share a lock across workers with different temporary directories."""
    # Lock outside the repo, since filelock never removes its lock file and locking a
    # tracked file in place litters the repo with .lock files. Not tempfile.gettempdir()
    # Slurm sets TMPDIR per job and macOS per user, so concurrent writers would take
    # different locks and interleave their read-modify-write into a corrupt file.
    # realpath so two spellings of one file (symlink, relative) share a lock.
    os.makedirs(YAML_LOCK_DIR, exist_ok=True)
    lock_digest = hashlib.sha256(os.path.realpath(path).encode()).hexdigest()[:16]
    return FileLock(f"{YAML_LOCK_DIR}/{lock_digest}.lock")


def kappa_sidecar_section(metrics: Mapping[str, Any]) -> dict[str, Any]:
    """The section holding a kappa run's sidecar refs (phonon_file, force_file):
    ``kappa_103.harmonic`` for a harmonic-only rerun, else ``kappa_103`` (mutable for
    round-trip YAML), or {} without kappa results.
    """
    kappa_103 = (metrics.get("phonons") or {}).get("kappa_103") or {}
    return kappa_103.get("harmonic") or kappa_103


def update_yaml_file(
    file_path: str,
    dotted_path: str,
    data: dict[str, Any] | Callable[[dict[str, Any]], dict[str, Any]],
    *,
    preserve_existing: bool = True,
) -> dict[str, Any]:
    """Update a YAML file at a specific dotted path with new data.

    File-locked and atomically replaced so failed writes preserve the original file.

    Args:
        file_path (str): Path to YAML file to update
        dotted_path (str): Dotted path to update (e.g. 'metrics.discovery')
        data (dict | Callable): Data to write, or a locked section transformer
            that receives a copy of the prior section and returns the replacement.
            Callables own merging; preserve_existing does not apply to them.
        preserve_existing (bool): If True (default) and data is a dict, keep
            existing keys in the target section that aren't in data. If False,
            replace the section with data as given. Ignored for callables.

    Returns:
        dict[str, Any]: The complete updated YAML data written to file.

    Example:
        update_yaml_file(
            "matbench_discovery/models/mace/mace-mp-0.yml",
            "metrics.discovery",
            dict(mae=0.1, rmse=0.2),
        )
    """
    # raise on repeated or trailing dots in dotted path
    if not re.match(r"^[a-zA-Z0-9-+=_]+(\.[a-zA-Z0-9-+=_]+)*$", dotted_path):
        raise ValueError(f"Invalid {dotted_path=}")
    file_path = os.path.realpath(file_path)

    with file_lock(file_path):
        with open(file_path, encoding="utf-8") as file:
            yaml_data = round_trip_yaml.load(file)

        current = yaml_data
        *parts, last = dotted_path.split(".")

        for part in parts:
            # a key with no value (e.g. `metrics:`) loads as None: replace it
            if current.get(part) is None:
                current[part] = CommentedMap()
            current = current[part]

        previous = current.get(last)
        # Callables own the merge (they receive a copy of the prior section). Plain dict
        # updates keep unspecified prior keys unless preserve_existing=False, which lets
        # a recompute drop keys that are no longer emitted.
        if isinstance(data, dict):
            if preserve_existing and isinstance(previous, dict):
                updated_data = previous.copy()
                updated_data.update(data)
                if isinstance(updated_data, CommentedMap) and isinstance(
                    data, CommentedMap
                ):
                    updated_data.ca.items.update(data.ca.items)
            else:
                updated_data = data.copy()
        else:
            # copy() keeps a CommentedMap's comments, which dict() would drop
            updated_data = data(
                previous.copy() if isinstance(previous, dict) else CommentedMap()
            )
        current[last] = updated_data

        with (
            atomic_output_path(file_path) as temporary_path,
            open(temporary_path, mode="w", encoding="utf-8") as file,
        ):
            round_trip_yaml.dump(yaml_data, file)
            file.flush()
            os.fsync(file.fileno())

        return yaml_data
