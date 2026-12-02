"""Download, cache and hydrate data files from the Matbench Discovery Figshare article.

https://figshare.com/articles/dataset/22715158

Environment Variables:
    MBD_CACHE_DIR: Directory to cache downloaded data files.
        Defaults to ~/.cache/matbench-discovery.
"""

import functools
import hashlib
import io
import json
import os
import posixpath
import re
import stat
import urllib.parse
import urllib.request
import zipfile
from collections.abc import Callable, Iterator, Mapping, Sequence
from datetime import date
from decimal import Decimal, InvalidOperation
from glob import glob
from typing import Any, Final, NotRequired, TypedDict

import ase.io
import pandas as pd
import yaml
from ase import Atoms
from filelock import BaseFileLock, FileLock
from ruamel.yaml import YAML
from ruamel.yaml.comments import CommentedMap
from tqdm import tqdm

from matbench_discovery import PKG_DIR, atomic_output_path
from matbench_discovery.enums import DataFiles, Key, Model, TestSubset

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
    "phonons_kappa_103": "phonons-kappa-103.json.gz",
    "phonons_kappa_103_forces": "phonons-kappa-103-forces.h5",
    "phonons_kappa_103_phonons": "phonons-kappa-103-phonons.json.gz",
    "phonons_kappa_103_run_info": "phonons-kappa-103-run-info.json",
    "md_metrics": "md-metrics.csv.gz",
    "diatomics": "diatomics.json.gz",
}

# ``file`` is a reproducibility run's artifact (metrics.<task>.reproducibility.runs)
_FILE_REF_KEYS: Final = frozenset(
    {"pred_file", "analysis_file", "force_file", "phonon_file", "run_info_file", "file"}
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
    if role == "geo_opt_analysis":
        if symprec is None or moyo_version is None:
            raise ValueError(
                "symprec and moyo_version are required for geo_opt_analysis"
            )
        if not MOYO_VERSION_PATTERN.fullmatch(moyo_version):
            raise ValueError(f"Invalid moyo version {moyo_version!r}")
        suffix = (
            f"geo-opt-symprec={canonical_scientific_notation(symprec)}"
            f"-moyo={moyo_version}.csv.gz"
        )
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


@functools.cache
def load_datasets() -> dict[str, dict[str, Any]]:
    """Load training/test dataset metadata from the packaged datasets.yml."""
    with open(f"{PKG_DIR}/datasets.yml", encoding="utf-8") as file:
        return yaml.safe_load(stream=file)


def glob_to_df(
    pattern: str,
    *,
    reader: Callable[..., pd.DataFrame] | None = None,
    pbar: bool = True,
    **kwargs: object,
) -> pd.DataFrame:
    """Combine data files matching a glob pattern into a single dataframe.

    Args:
        pattern (str): Glob file pattern.
        reader (Callable[..., pd.DataFrame], optional): Function that loads data from
            disk. Defaults to pd.read_csv if ".csv" in pattern else pd.read_json.
        pbar (bool, optional): Whether to show progress bar. Defaults to True.
        **kwargs: Keyword arguments passed to reader (i.e. pd.read_csv or pd.read_json).

    Returns:
        pd.DataFrame: Combined dataframe.

    Raises:
        FileNotFoundError: If no files match the glob pattern.
        ValueError: If reader is None and the file extension is unrecognized.
    """
    if reader is None:
        # dict value type erases pandas' concrete read_csv/read_json overloads, keeping
        # reader as the broad Callable[..., DataFrame] so it can forward **kwargs
        ext_to_reader: dict[str, Callable[..., pd.DataFrame]] = {
            ".csv": pd.read_csv,
            ".json": pd.read_json,
        }
        reader = next(
            (fn for ext, fn in ext_to_reader.items() if ext in pattern.lower()), None
        )
        if reader is None:
            raise ValueError(f"Unsupported file extension in {pattern=}")

    files = glob(pattern)
    if not files:
        raise FileNotFoundError(f"No files matching glob {pattern=}")

    # Join Slurm job array results into a single dataframe
    return pd.concat(reader(file, **kwargs) for file in tqdm(files, disable=not pbar))


def ase_atoms_from_zip(
    zip_filename: str, *, limit: int | slice | None = None
) -> list[Atoms]:
    """Read ASE Atoms objects from the .extxyz members of a ZIP file.

    Args:
        zip_filename (str): Path to the ZIP file.
        limit (int | slice, optional): Maximum number of archive members to read, or
            a slice selecting them by archive order. Defaults to None (all members).
            Use a small number to speed up debugging runs.

    Returns:
        list[Atoms]: ASE Atoms objects.
    """
    atoms_list = []
    with zipfile.ZipFile(zip_filename) as zip_file:
        desc = f"Reading ASE Atoms from {zip_filename=}"
        filenames = zip_file.namelist()
        if limit is not None:
            slice_lim = slice(limit) if isinstance(limit, int) else limit
            filenames = filenames[slice_lim]

        for filename in tqdm(filenames, desc=desc, mininterval=5):
            if not filename.endswith(".extxyz"):
                continue
            with zip_file.open(filename) as file:
                content = io.TextIOWrapper(file, encoding="utf-8").read()
                atoms = ase.io.read(
                    io.StringIO(content), format="extxyz", index=slice(None)
                )  # reads multiple Atoms objects as frames if file contains trajectory
                if isinstance(atoms, Atoms):
                    atoms = [atoms]
                atoms_list.extend(atoms)
    return atoms_list


# str() around Key.mat_id added for https://github.com/janosh/matbench-discovery/issues/81
df_wbm = pd.read_csv(DataFiles.wbm_summary.path).set_index(str(Key.mat_id), drop=False)

# formation-energy predictions further than this from DFT (eV/atom) are treated as
# unrealistic outliers and masked out of all downstream metrics
MAX_E_FORM_ERROR_THRESHOLD = 5.0


def align_to_index(
    values: pd.Series,
    index: pd.Index,
    *,
    label: str,
    allow_missing: bool = False,
    ignore: list[str] | tuple[str, ...] = (),
) -> pd.Series:
    """Reorder values to index by label. Labels in ignore are dropped. With
    allow_missing, index labels without a value become NaN (missing predictions).

    Raises:
        ValueError: If index or values have duplicate labels, values have labels in
            neither index nor ignore, or lack some of index's labels (unless
            allow_missing): pandas would silently drop or NaN-fill them.
    """
    for name, labels in (("reference", index), (label, values.index)):
        if not labels.is_unique:
            dupes = labels[labels.duplicated()].unique().tolist()
            raise ValueError(f"{name} has {len(dupes):,} duplicate labels: {dupes[:5]}")
    if values.index.equals(index):
        return values
    if len(unknown := values.index.difference(index).difference(ignore)):
        raise ValueError(
            f"{label} has {len(unknown):,} labels not in the reference: "
            f"{unknown[:5].tolist()}"
        )
    if not allow_missing and len(missing := index.difference(values.index)):
        raise ValueError(
            f"{label} lacks {len(missing):,} reference labels: {missing[:5].tolist()}"
        )
    return values.reindex(index)


def load_df_wbm_with_preds(
    *,
    models: Sequence[str | Model] | None = None,
    pbar: bool = True,
    id_col: str = Key.mat_id,
    subset: pd.Index | Sequence[str] | TestSubset | None = None,
    max_error_threshold: float | None = MAX_E_FORM_ERROR_THRESHOLD,
    nrows: int | None = None,
) -> pd.DataFrame:
    """Load WBM summary dataframe with model predictions from disk.

    Args:
        models (Sequence[str | Model] | None, optional): Models to load, given as
            Model members, enum names, or canonical keys. Defaults to active models
            when None. Pass an empty sequence to load no model predictions.
        pbar (bool, optional): Whether to show progress bar. Defaults to True.
        id_col (str, optional): Column to set as df.index. Defaults to "material_id".
        subset (pd.Index | Sequence[str] | TestSubset | None, optional):
            Subset of material IDs to keep. Defaults to None (same as
            TestSubset.full_test_set), which loads all materials.
            'uniq_protos' drops WBM structures with matching prototype in MP
            training set and duplicate prototypes in WBM test set (keeping only the most
            stable structure per prototype). This increases the 'OOD-ness' of WBM.
        max_error_threshold (float, optional): Maximum absolute error between predicted
            and DFT formation energies before a prediction is filtered out as
            unrealistic. Doing this filtering is acceptable as it could also be done by
            a practitioner doing a prospective discovery effort. Predictions exceeding
            this threshold will be ignored in all downstream calculations of metrics.
            Defaults to 5 eV/atom.
        nrows (int | None, optional): Only read the first nrows of each model's
            prediction file (passed to the pandas reader). Useful to speed up tests.
            Defaults to None, i.e. read all rows.

    Raises:
        ValueError: On unknown model names, or a prediction file without ID or
            e_form_per_atom column, with duplicate IDs, or with IDs outside WBM (IDs
            of materials dropped from the test set are ignored). WBM materials
            without a prediction are allowed and stay NaN.

    Returns:
        pd.DataFrame: WBM summary with prediction columns keyed by ``model_key``.
    """
    models_to_load = (
        Model.active() if models is None else tuple(map(Model.from_ref, models))
    )

    if max_error_threshold is not None and not max_error_threshold >= 0:
        raise ValueError(f"{max_error_threshold=} must be nonnegative")

    # deferred: wbm imports pymatgen's compatibility and entry modules
    from matbench_discovery.wbm import WBM_STEP_SIZES

    # every original WBM ID, incl. materials dropped from the test set
    wbm_ids = [
        f"wbm-{step}-{number}"
        for step, size in enumerate(WBM_STEP_SIZES, start=1)
        for number in range(1, size + 1)
    ]

    model_name = ""
    df_out = df_wbm.copy()

    try:
        prog_bar = tqdm(models_to_load, disable=not pbar, desc="Loading preds")
        for model in prog_bar:
            model_key, model_name = model.key, model.name
            prog_bar.set_postfix_str(model_name)

            pred_path = model.discovery_path
            df_preds = pd.read_csv(pred_path, nrows=nrows)
            if missing_cols := {str(id_col), "e_form_per_atom"} - set(df_preds):
                raise ValueError(
                    f"{pred_path} has no {sorted(missing_cols)} column(s), "
                    f"found {list(df_preds)}"
                )
            df_out[model_key] = align_to_index(
                df_preds.set_index(id_col)["e_form_per_atom"],
                df_out.index,
                label=pred_path,
                allow_missing=True,
                ignore=wbm_ids,
            )
            if max_error_threshold is not None:
                bad_mask = (
                    abs(df_out[model_key] - df_out[Key.e_form_dft])
                    > max_error_threshold
                )
                n_preds, n_bad = df_out[model_key].notna().sum(), bad_mask.sum()
                df_out.loc[bad_mask, model_key] = pd.NA
                if n_bad > 0:
                    print(
                        f"{n_bad:,} of {n_preds:,} unrealistic preds for {model_name}"
                    )
    except Exception as exc:
        exc.add_note(f"Failed to load {model_name=}")
        raise

    # isinstance guard: a pd.Index subset would make the == comparison elementwise.
    # TestSubset(str) also rejects unknown subset names instead of indexing by them.
    if isinstance(subset, str):
        if TestSubset(subset) == TestSubset.uniq_protos:
            df_out = df_out.query(Key.uniq_proto)
    elif subset is not None:
        df_out = df_out.loc[subset]

    return df_out


def load_discovery_predictions() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load WBM model predictions and derive hull-distance predictions and errors."""
    from matbench_discovery.cli import complete_models
    from matbench_discovery.preds import load_prediction_errors

    models_to_load = complete_models()
    df_preds, df_each_err = load_prediction_errors(models_to_load)

    from matbench_discovery.metrics.discovery import pred_hull_dist

    model_keys = [model.key for model in models_to_load]
    df_each_pred = pred_hull_dist(
        df_preds[model_keys], df_preds[Key.each_true], df_preds[Key.e_form_dft]
    )
    return df_preds, df_each_pred, df_each_err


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
            updated_data = data(dict(previous) if isinstance(previous, dict) else {})
        current[last] = updated_data

        with (
            atomic_output_path(file_path) as temporary_path,
            open(temporary_path, mode="w", encoding="utf-8") as file,
        ):
            round_trip_yaml.dump(yaml_data, file)
            file.flush()
            os.fsync(file.fileno())
            os.chmod(temporary_path, stat.S_IMODE(os.stat(file_path).st_mode))

        return yaml_data


MP_API_URL: Final = "https://api.materialsproject.org"


def query_mp_api(
    endpoint: str, fields: Sequence[str], *, page_size: int = 1000, **params: str | int
) -> list[dict[str, Any]]:
    """Fetch every document of a Materials Project API endpoint as plain dicts.

    Args:
        endpoint (str): API path such as "materials/thermo".
        fields (Sequence[str]): Document fields to return.
        page_size (int): Documents per request (the API allows at most 1000).
        **params: Query filters, e.g. thermo_types="GGA_GGA+U" or nelements=1.

    Returns:
        list[dict[str, Any]]: All matching documents, in API order.
    """
    if not (api_key := os.environ.get("MP_API_KEY")):
        raise KeyError("set MP_API_KEY to a Materials Project API key")
    docs: list[dict[str, Any]] = []
    while True:
        query = {**params, "_fields": ",".join(fields), "_limit": page_size}
        query["_skip"] = len(docs)
        url = f"{MP_API_URL}/{endpoint.strip('/')}/?{urllib.parse.urlencode(query)}"
        # fixed https host, so urllib's file:/custom-scheme risk (S310) cannot apply
        request = urllib.request.Request(url, headers={"X-API-KEY": api_key})  # noqa: S310
        with urllib.request.urlopen(request, timeout=120) as response:  # noqa: S310
            page = json.load(response)
        docs += page["data"]
        if not page["data"] or len(docs) >= page["meta"]["total_doc"]:
            return docs
