"""Tests for scripts/evals/geo_opt.py's paired symmetry analysis."""

import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from threading import Barrier
from unittest.mock import PropertyMock, patch

import pandas as pd
import pytest
from pymatgen.core import Lattice, Structure

from matbench_discovery import file_digest
from matbench_discovery.cli import eval_models, parse_cli_args
from matbench_discovery.enums import Key, Model
from matbench_discovery.model_yaml import symprec_key
from matbench_discovery.symmetry_files import (
    SYMPRECS,
    read_symmetry_file,
    write_symmetry_file,
)
from scripts.evals import geo_opt as eval_geo_opt
from tests.utils import patch_model_metadata

MOYO_VERSION = "0.4.2"
ANALYSIS_FILE = f"2026-07-01-geo-opt-moyo={MOYO_VERSION}.parquet"
# registered analysis from an older moyopy: must be recomputed, never overwritten
STALE_CSV = "2026-07-01-geo-opt-symprec=1e-2-moyo=0.4.1.csv.gz"
ARTIFACT_DIR = Model["alignn"].artifact_dir  # models/<family>/<key> in the cache dir


def write_geo_opt_file(model_dir: Path, material_ids: list[str]) -> Path:
    """Write a canonical geo-opt JSONL artifact with one cubic structure per ID."""
    struct = Structure(Lattice.cubic(3.0), ["Na", "Cl"], [[0] * 3, [0.5] * 3])
    geo_opt_path = model_dir / "2026-07-01-geo-opt.jsonl.gz"
    model_dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(geo_opt_path, mode="wt") as file:
        for mat_id in material_ids:
            record = {"material_id": mat_id, "structure": struct.as_dict()}
            file.write(f"{json.dumps(record)}\n")
    return geo_opt_path


def fake_analysis(material_ids: list[str], symprec: float = 1e-2) -> pd.DataFrame:
    """Analysis frame with the columns calc_geo_opt_metrics needs."""
    return pd.DataFrame(
        {
            Key.symprec: symprec,
            Key.structure_rmsd_vs_dft: [0.01] * len(material_ids),
            Key.spg_num_diff: [0] * len(material_ids),
            Key.n_sym_ops_diff: [0] * len(material_ids),
        },
        index=pd.Index(material_ids, name="material_id"),
    )


def register_geometry(
    model_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    section: dict[str, object],
    *,
    lifecycle: str = "active",
) -> Model:
    """Use a real on-disk registry and file resolution inside the test cache."""
    model = Model["alignn"]
    path = model_dir / "model.yml"
    data = {
        "model_name": model.label,
        "lifecycle": lifecycle,
        "metrics": {"geo_opt": section},
    }
    path.write_text(json.dumps(data), encoding="utf-8")
    patch_model_metadata(monkeypatch, model, yaml_path=str(path))
    return model


@pytest.mark.parametrize(
    ("debug_mode", "cache"),
    [
        (0, "unregistered"),
        (0, "null-yaml"),
        (0, "old-moyo"),
        (0, "pending"),
        (0, "wrong-digest"),
        (0, "unbound"),
        (3, "fresh"),
        (3, "unregistered"),
    ],
)
def test_analyze_model_metrics_and_debug_paths(
    debug_mode: int, cache: str, artifact_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Pending submissions, debug runs and unbound caches always recompute."""
    ids = [f"wbm-1-{idx}" for idx in range(5)]
    model_dir = artifact_cache / ARTIFACT_DIR
    source = write_geo_opt_file(model_dir, ids)
    old = model_dir / STALE_CSV
    fake_analysis(ids[:1]).to_csv(old)
    historical_bytes = old.read_bytes()
    full = model_dir / ANALYSIS_FILE
    path = model_dir / "debug" / str(debug_mode) / ANALYSIS_FILE if debug_mode else full
    selected = ids[: debug_mode or None]
    if cache not in {"fresh", "old-moyo"}:
        write_symmetry_file(
            {prec: fake_analysis(selected, prec) for prec in SYMPRECS}, str(path)
        )

    pred = {"name": f"{ARTIFACT_DIR}/{source.name}"}
    section: dict[str, object] = {"pred_file": pred}
    if cache == "null-yaml":
        section["symprec=1e-2"] = None
    if cache == "old-moyo":
        section["symprec=1e-2"] = {
            "analysis_file": {"name": f"{ARTIFACT_DIR}/{old.name}"}
        }
    if cache in {"wrong-digest", "unbound", "pending"}:
        ref = dict(
            name=f"{ARTIFACT_DIR}/{full.name}",
            md5=file_digest(str(full), "md5"),
            size=full.stat().st_size,
        )
        section.update({symprec_key(prec): {"analysis_file": ref} for prec in SYMPRECS})
        if cache != "unbound":
            pred["md5"] = file_digest(str(source), "md5")
            section["analysis_input_md5"] = (
                "2" * 32 if cache == "wrong-digest" else pred["md5"]
            )
    model = register_geometry(
        model_dir,
        monkeypatch,
        section,
        lifecycle="pending" if cache == "pending" else "active",
    )
    before = Path(model.yaml_path).read_bytes()
    structures = eval_geo_opt.load_model_structs(model, 0)
    references = {
        prec: eval_geo_opt.symmetry.analyze_symmetry(
            structures, symprec=prec, pbar=False
        )
        for prec in SYMPRECS
    }
    with (
        patch.object(
            eval_geo_opt.symmetry,
            "structure_distances",
            wraps=eval_geo_opt.symmetry.structure_distances,
        ) as distances,
        patch.object(
            eval_geo_opt, "load_dft_structs", return_value=structures
        ) as load_dft,
        patch.object(
            eval_geo_opt,
            "resolve_verified_file",
            side_effect=AssertionError("stale cache"),
        ),
    ):
        scores = eval_geo_opt.analyze_model(
            model, MOYO_VERSION, references, debug_mode=debug_mode
        )
    distances.assert_called_once()
    load_dft.assert_called_once_with(set(selected))
    assert old.read_bytes() == historical_bytes
    assert scores is not None
    for prec in SYMPRECS:
        assert scores[prec]["n_structures"] == len(selected)
        assert scores[prec]["rmsd_auc"] == pytest.approx(1.0, rel=1e-12)
        assert list(read_symmetry_file(str(path), prec).index) == selected
    if debug_mode:
        assert not full.is_file()
        assert Path(model.yaml_path).read_bytes() == before
    else:
        stored = model.metrics["geo_opt"]
        assert stored["analysis_input_md5"] == file_digest(str(source), "md5")
        for prec in SYMPRECS:
            assert stored[symprec_key(prec)]["analysis_file"] == {
                "name": f"{ARTIFACT_DIR}/{full.name}",
                "md5": file_digest(str(full), "md5"),
                "size": full.stat().st_size,
            }


@pytest.mark.parametrize("published", [True, False])
def test_score_registered_files(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch, published: bool
) -> None:
    """A verified pair needs no geometry download and preserves published links."""
    ids = ["wbm-1-0", "wbm-1-1"]
    model_dir = artifact_cache / ARTIFACT_DIR
    path = model_dir / ANALYSIS_FILE
    write_symmetry_file(
        {prec: fake_analysis(ids, prec) for prec in SYMPRECS}, str(path)
    )
    ref = {
        "name": f"{ARTIFACT_DIR}/{path.name}",
        "md5": file_digest(str(path), "md5"),
        "size": path.stat().st_size,
        **({"url": "https://figshare.com/files/1"} if published else {}),
    }
    model = register_geometry(
        model_dir,
        monkeypatch,
        {
            "pred_file": dict(
                name=f"{ARTIFACT_DIR}/indexed/abc/2026-07-01-geo-opt.jsonl.gz",
                md5="1" * 32,
            ),
            "analysis_input_md5": "1" * 32,
            **{symprec_key(prec): {"analysis_file": ref} for prec in SYMPRECS},
        },
    )
    refs = dict.fromkeys(SYMPRECS, pd.DataFrame(index=ids))
    with patch.object(
        eval_geo_opt, "resolve_verified_file", wraps=eval_geo_opt.resolve_verified_file
    ) as check:
        scores = eval_geo_opt.analyze_model(model, MOYO_VERSION, refs)
    check.assert_called_once()
    assert scores is not None
    for prec in SYMPRECS:
        assert scores[prec]["rmsd_auc"] == pytest.approx(0.8, rel=1e-12)
        assert model.metrics["geo_opt"][symprec_key(prec)]["analysis_file"] == ref


def test_load_model_structs_preserves_coordinates(tmp_path: Path) -> None:
    """Keep JSON float precision and reject duplicate material IDs."""
    coord = 0.12345678901234566
    struct = Structure(Lattice.cubic(3.0), ["Na"], [[coord, coord, coord]])
    record = {"material_id": "wbm-1-1", "structure": struct.as_dict()}
    path = tmp_path / "geometry.jsonl.gz"
    with gzip.open(path, "wt") as file:
        file.write(f"{json.dumps(record)}\n" * 2)
    model = Model["alignn"]
    subset = eval_geo_opt.load_model_structs(model, 1, str(path))
    assert subset["wbm-1-1"].frac_coords.tolist() == [[coord, coord, coord]]
    with pytest.raises(ValueError, match="Duplicate material_id"):
        eval_geo_opt.load_model_structs(model, 0, str(path))


@pytest.mark.parametrize(
    ("requested", "expected"),
    [
        (None, ["wbm-1-1", "wbm-1-2", "wbm-2-1"]),
        ({"wbm-2-1", "wbm-1-1", "wbm-9-9"}, ["wbm-1-1", "wbm-2-1"]),  # 9-9 not in WBM
        ({"wbm-1-2"}, ["wbm-1-2"]),
        (set(), []),
    ],
)
def test_load_dft_structs(
    tmp_path: Path, requested: set[str] | None, expected: list[str]
) -> None:
    """Requested DFT structures load in file order; reading stops once all are found."""
    cse_path = tmp_path / "wbm-cses.jsonl.gz"
    lattices = {"wbm-1-1": 3.0, "wbm-1-2": 3.1, "wbm-2-1": 3.2}
    with gzip.open(cse_path, mode="wt") as file:
        for mat_id, lattice in lattices.items():
            struct = Structure(Lattice.cubic(lattice), ["Na"], [[0] * 3])
            cse = {"structure": struct.as_dict(), "energy": -1.0}
            row = {"material_id": mat_id, "computed_structure_entry": cse}
            file.write(f"{json.dumps(row)}\n")
    load = partial(eval_geo_opt.load_dft_structs, requested, chunk_size=2)
    with patch.object(
        eval_geo_opt.DataFiles,
        "path",
        new_callable=PropertyMock,
        return_value=str(cse_path),
    ):
        dft_structs = load()
        assert list(dft_structs) == expected
        assert [struct.lattice.a for struct in dft_structs.values()] == [
            lattices[mat_id] for mat_id in expected
        ]
        with gzip.open(cse_path, mode="at") as file:
            file.write("{corrupt\n")  # lands in the second chunk
        # only a request the first chunk completes never parses the second one
        if requested is not None and requested <= {"wbm-1-1", "wbm-1-2"}:
            assert list(load()) == expected
        else:
            with pytest.raises(ValueError, match="Expected object or value"):
                load()


def test_write_dft_reference_never_overwrites(tmp_path: Path) -> None:
    """--write-dft-reference writes a new dated file, never clobbering an old one."""
    df_sym = pd.DataFrame(
        {"spg_num": [225]}, index=pd.Index(["wbm-1-1"], name="material_id")
    )
    barrier = Barrier(2)
    args = ({}, 1e-2, MOYO_VERSION, str(tmp_path))

    def simultaneous(*_args: object, **_kwargs: object) -> pd.DataFrame:
        """Let both workers pass the existing-file check before publication."""
        barrier.wait(timeout=10)
        return df_sym

    with (
        patch.object(eval_geo_opt.symmetry, "analyze_symmetry", simultaneous),
        ThreadPoolExecutor(max_workers=2) as pool,
    ):
        jobs = [pool.submit(eval_geo_opt.write_dft_reference, *args) for _ in range(2)]
        errors = [job.exception() for job in jobs]
        assert sum(error is None for error in errors) == 1
        assert sum(isinstance(error, FileExistsError) for error in errors) == 1
        with pytest.raises(FileExistsError, match="Refusing to overwrite"):
            eval_geo_opt.write_dft_reference(*args)
    (out_path,) = (tmp_path / "wbm").iterdir()
    assert out_path.name.endswith(
        f"-dft-geo-opt-symprec=1e-2-moyo={MOYO_VERSION}.csv.gz"
    )
    pd.testing.assert_frame_equal(
        pd.read_csv(out_path, index_col="material_id"), df_sym
    )


@pytest.mark.parametrize(
    ("symprec", "moyo_version", "write_reference", "error"),
    [
        ("1e-2", "0.21.0", False, None),
        ("1e-2", "0.22.0", False, "moyopy 0.22.0 does not match the registered"),
        # substring matches must not pass (0.2 is not 0.21.0)
        ("1e-2", "0.2", False, "moyopy 0.2 does not match the registered"),
        ("1e-2", "0.22.0", True, None),
        ("0.5", "0.21.0", True, "No registered DFT reference for symprec=0.5"),
    ],
)
def test_main_checks_dft_reference_before_loading(
    tmp_path: Path,
    symprec: str,
    moyo_version: str,
    write_reference: bool,
    error: str | None,
) -> None:
    """main() checks the DFT reference first; only a rewrite loads DFT structures."""
    ref_csv = tmp_path / "reference.csv"
    ref_csv.write_text("material_id,spg_num\nwbm-1-1,225\n")
    raw_args = ["--symprec", symprec]  # default models: every non-pending one
    raw_args += ["--write-dft-reference"] * write_reference
    with (
        patch.object(
            eval_geo_opt.importlib.metadata, "version", return_value=moyo_version
        ),
        patch.object(
            eval_geo_opt.DataFiles,
            "path",
            new_callable=PropertyMock,
            return_value=str(ref_csv),
        ) as mock_path,
        patch.object(
            eval_geo_opt.DataFiles,
            "rel_path",
            new_callable=PropertyMock,
            return_value="wbm/dft-geo-opt-symprec=1e-2-moyo=0.21.0.csv.gz",
        ),
        patch.object(eval_geo_opt, "ProcessPoolExecutor", ThreadPoolExecutor),
        patch.object(eval_geo_opt, "analyze_model") as mock_analyze,
        patch.object(eval_geo_opt, "load_dft_structs") as mock_load,
        patch.object(eval_geo_opt, "write_dft_reference") as mock_write,
        pytest.raises(ValueError, match=error) if error else nullcontext(),
    ):
        with pytest.raises(SystemExit):
            eval_geo_opt.main([*raw_args, "--full-roster"])
        mock_load.assert_not_called()
        mock_write.assert_not_called()
        assert eval_geo_opt.main(raw_args) == 0
    # failed checks read no WBM file; the reference CSV is read only when not rewritten
    ran = error is None
    assert mock_path.call_count == len(SYMPRECS) * (ran and not write_reference)
    assert mock_load.call_count == mock_write.call_count == (ran and write_reference)
    # threads finish in any order
    analyzed = sorted(call.kwargs["model"].name for call in mock_analyze.call_args_list)
    expected = sorted(model.name for model in eval_models(parse_cli_args([])))
    assert analyzed == (expected if ran and not write_reference else [])
    if analyzed:  # model analyses load the DFT structures they need themselves
        assert "dft_structs" not in mock_analyze.call_args.kwargs
