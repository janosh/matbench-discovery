"""Tests for scripts/evals/geo_opt.py's paired symmetry analysis."""

import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path
from unittest.mock import PropertyMock, patch

import pandas as pd
import pytest
from pymatgen.core import Lattice, Structure

from matbench_discovery import file_digest, relaxed_structures, wbm_symmetry
from matbench_discovery.enums import DataFiles, Key, Model
from matbench_discovery.model_yaml import symprec_key
from matbench_discovery.relaxed_structures import GEO_OPT_SCHEMA, geo_index_path
from matbench_discovery.symmetry_files import (
    SYMPRECS,
    read_symmetry_file,
    write_symmetry_file,
)
from scripts.evals import geo_opt as eval_geo_opt
from tests.utils import patch_model_metadata

ANALYSIS_FILE = f"2026-07-01-geo-opt-moyo={wbm_symmetry.MOYO_VERSION}.parquet"
# registered analysis from an older moyopy: must be recomputed, never overwritten
STALE_ANALYSIS = "2026-07-01-geo-opt-moyo=0.4.1.parquet"
ARTIFACT_DIR = Model["alignn"].artifact_dir  # models/<family>/<key> in the cache dir
# numeric and lexicographic order differ within a batch and across batches
FILE_ORDER = ["wbm-2-1", "wbm-1-10", "wbm-1-9", "wbm-1-2", "wbm-1-1"]
SORTED = ["wbm-1-1", "wbm-1-2", "wbm-1-9", "wbm-1-10", "wbm-2-1"]


def write_geo_opt_file(
    model_dir: Path,
    material_ids: list[str],
    struct: Structure,
    *,
    indexed: bool = False,
) -> Path:
    """Write a geo-opt JSONL artifact with one structure per ID, plain in the given
    order or indexed (ID-sorted with a companion index).
    """
    geo_opt_path = model_dir / "2026-07-01-geo-opt.jsonl.gz"
    model_dir.mkdir(parents=True, exist_ok=True)
    records = [
        {"material_id": mat_id, "structure": struct.as_dict()}
        for mat_id in material_ids
    ]
    if indexed:
        relaxed_structures.write_geo_opt_file(str(geo_opt_path), records)
    else:
        with gzip.open(geo_opt_path, mode="wt", encoding="utf-8") as file:
            file.writelines(f"{json.dumps(record)}\n" for record in records)
    return geo_opt_path


def write_fake_analysis(path: Path, material_ids: list[str]) -> None:
    """Write a paired analysis with the columns calc_geo_opt_metrics needs."""
    columns = {
        Key.structure_rmsd_vs_dft: 0.01,
        Key.spg_num_diff: 0,
        Key.n_sym_ops_diff: 0,
    }
    index = pd.Index(material_ids, name="material_id")
    frames = {
        prec: pd.DataFrame({Key.symprec: prec} | columns, index=index)
        for prec in SYMPRECS
    }
    write_symmetry_file(frames, str(path))


def analysis_ref(path: Path) -> dict[str, str | int]:
    """Expected registry entry for the current bytes of a paired analysis."""
    return {
        "name": f"{ARTIFACT_DIR}/{path.name}",
        "md5": file_digest(str(path), "md5"),
        "size": path.stat().st_size,
    }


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
        (0, "bad-index"),
        (0, "unindexed"),
        (3, "fresh"),
        (3, "unregistered"),
        (3, "gap"),
    ],
)
def test_analyze_model_metrics_and_debug_paths(
    debug_mode: int, cache: str, artifact_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Pending submissions, debug runs and unbound or stale caches always recompute,
    in the file's row order: ID-sorted once indexed, which production scoring requires.
    """
    model_dir = artifact_cache / ARTIFACT_DIR
    struct = Structure(Lattice.cubic(3.0), ["Na", "Cl"], [[0] * 3, [0.5] * 3])
    # production scores indexed geometry, debug runs take any file as is
    source = write_geo_opt_file(model_dir, FILE_ORDER, struct, indexed=not debug_mode)
    selected = FILE_ORDER[:debug_mode] if debug_mode else SORTED
    old = model_dir / STALE_ANALYSIS
    write_fake_analysis(old, selected[:1])
    old_bytes = old.read_bytes()
    full = model_dir / ANALYSIS_FILE
    path = model_dir / "debug" / str(debug_mode) / ANALYSIS_FILE if debug_mode else full
    if cache not in {"fresh", "gap", "old-moyo"}:
        write_fake_analysis(path, selected)

    pred = {"name": f"{ARTIFACT_DIR}/{source.name}"}
    section: dict[str, object] = {"pred_file": pred}
    if not debug_mode and cache != "unindexed":
        index_ref = {"name": geo_index_path(pred["name"])}
        section |= {"format_version": GEO_OPT_SCHEMA, "index_file": index_ref}
    if cache == "null-yaml":
        section["symprec=1e-2"] = None
    elif cache in {"old-moyo", "wrong-digest", "unbound", "pending", "unindexed"}:
        ref = analysis_ref(old if cache == "old-moyo" else full)
        section.update({symprec_key(prec): {"analysis_file": ref} for prec in SYMPRECS})
        if cache != "unbound":
            pred["md5"] = file_digest(str(source), "md5")
            section["analysis_input_md5"] = (
                "2" * 32 if cache == "wrong-digest" else pred["md5"]
            )
    lifecycle = "pending" if cache == "pending" else "active"
    model = register_geometry(model_dir, monkeypatch, section, lifecycle=lifecycle)
    # threads see the patched functions below
    monkeypatch.setattr(eval_geo_opt, "ProcessPoolExecutor", ThreadPoolExecutor)
    monkeypatch.setattr(eval_geo_opt, "CHUNK_SIZE", 1)
    before = Path(model.yaml_path).read_bytes()
    structures = eval_geo_opt.load_model_structs(str(source))
    # IDs in gaps of the WBM test set are not scored, also not as failures
    gap = ["wbm-1-10"] if cache == "gap" else []
    scored = [mat_id for mat_id in selected if mat_id not in gap]
    references = {
        prec: eval_geo_opt.symmetry.analyze_symmetry(
            structures, symprec=prec, pbar=False
        )
        .assign(init_spg_num=221)
        .drop(index=gap)
        for prec in SYMPRECS
    }
    error = rf"Convert {model.label} geometry with scripts/ingest_model\.py first"
    if cache == "bad-index":  # rows no longer pair with the index the archiver checks
        index_path = geo_index_path(str(source))
        with gzip.open(index_path, "rt", encoding="utf-8") as file:
            index = json.load(file)
        with gzip.open(index_path, "wt", encoding="utf-8") as file:
            json.dump(index | {"ids_sha256": "0" * 64}, file)
        error = "rows disagree with its geometry index"
    if cache in {"bad-index", "unindexed"}:
        analysis_bytes = full.read_bytes()
        with pytest.raises(ValueError, match=error):
            eval_geo_opt.analyze_model(model, references)
        assert Path(model.yaml_path).read_bytes() == before
        assert full.read_bytes() == analysis_bytes
        return
    with (
        patch.object(
            eval_geo_opt.symmetry,
            "structure_distances",
            wraps=eval_geo_opt.symmetry.structure_distances,
        ) as distances,
        patch.object(  # a gap ID has no DFT structure either
            eval_geo_opt,
            "load_dft_structs",
            return_value={key: structures[key] for key in structures if key in scored},
        ) as load_dft,
        patch.object(
            eval_geo_opt,
            "resolve_verified_file",
            side_effect=AssertionError("stale cache"),
        ),
    ):
        scores = eval_geo_opt.analyze_model(
            model, references, debug_mode=debug_mode, workers=2
        )
    assert distances.call_count == len(selected)  # one structure per chunk
    load_dft.assert_called_once_with(set(selected))
    assert old.read_bytes() == old_bytes
    assert scores is not None
    for prec in SYMPRECS:
        assert scores[prec]["n_structures"] == len(scored)
        assert scores[prec]["rmsd_auc"] == pytest.approx(1.0, rel=1e-12)
        assert list(read_symmetry_file(str(path), prec).index) == selected
    if debug_mode:
        assert not full.is_file()
        assert Path(model.yaml_path).read_bytes() == before
    else:
        stored = model.metrics["geo_opt"]
        assert stored["analysis_input_md5"] == file_digest(str(source), "md5")
        for prec in SYMPRECS:
            assert stored[symprec_key(prec)]["analysis_file"] == analysis_ref(full)


@pytest.mark.parametrize("published", [True, False])
def test_score_registered_files(
    artifact_cache: Path, monkeypatch: pytest.MonkeyPatch, published: bool
) -> None:
    """A verified pair needs no geometry download and preserves published links."""
    ids = ["wbm-1-0", "wbm-1-1"]
    model_dir = artifact_cache / ARTIFACT_DIR
    path = model_dir / ANALYSIS_FILE
    write_fake_analysis(path, ids)
    ref = analysis_ref(path)
    if published:
        ref["url"] = "https://figshare.com/files/1"
    pred_name = f"{ARTIFACT_DIR}/indexed/abc/2026-07-01-geo-opt.jsonl.gz"
    section: dict[str, object] = {
        "pred_file": dict(name=pred_name, md5="1" * 32),
        "analysis_input_md5": "1" * 32,
        "format_version": GEO_OPT_SCHEMA,
        "index_file": {"name": geo_index_path(pred_name)},
        **{symprec_key(prec): {"analysis_file": ref} for prec in SYMPRECS},
    }
    model = register_geometry(model_dir, monkeypatch, section)
    refs = dict.fromkeys(
        SYMPRECS,
        pd.DataFrame({"spg_num": [221, 12], "init_spg_num": [12, 12]}, index=ids),
    )
    with patch.object(
        eval_geo_opt, "resolve_verified_file", wraps=eval_geo_opt.resolve_verified_file
    ) as check:
        scores = eval_geo_opt.analyze_model(model, refs)
    check.assert_called_once()
    assert scores is not None
    for prec in SYMPRECS:
        score = scores[prec]
        assert score["rmsd_auc"] == pytest.approx(0.8, rel=1e-12)
        assert score["symmetry_preservation"] == score["symmetry_recovery"] == 1
        assert model.metrics["geo_opt"][symprec_key(prec)]["analysis_file"] == ref


def test_load_model_structs_preserves_coordinates(tmp_path: Path) -> None:
    """Keep JSON float precision and reject duplicate material IDs."""
    coord = 0.12345678901234566
    struct = Structure(Lattice.cubic(3.0), ["Na"], [[coord, coord, coord]])
    path = write_geo_opt_file(tmp_path, ["wbm-1-1"] * 2, struct)
    subset = eval_geo_opt.load_model_structs(str(path), 1)
    assert subset["wbm-1-1"].frac_coords.tolist() == [[coord, coord, coord]]
    with pytest.raises(ValueError, match="Duplicate material_id"):
        eval_geo_opt.load_model_structs(str(path))


@pytest.mark.parametrize(
    ("requested", "expected"),
    [
        ({"wbm-2-1", "wbm-1-1", "wbm-9-9"}, ["wbm-1-1", "wbm-2-1"]),  # 9-9 not in WBM
        ({"wbm-1-2"}, ["wbm-1-2"]),
        (set(), []),
    ],
)
def test_load_dft_structs(
    tmp_path: Path, requested: set[str], expected: list[str]
) -> None:
    """Requested DFT structures load in file order; reading stops once all are found."""
    cse_path = tmp_path / "wbm-cses.jsonl.gz"
    lattices = {"wbm-1-1": 3.0, "wbm-1-2": 3.1, "wbm-2-1": 3.2}
    with gzip.open(cse_path, mode="wt", encoding="utf-8") as file:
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
        with gzip.open(cse_path, mode="at", encoding="utf-8") as file:
            file.write("{corrupt\n")  # lands in the second chunk
        # only a request the first chunk completes never parses the second one
        if requested <= {"wbm-1-1", "wbm-1-2"}:
            assert list(load()) == expected
        else:
            with pytest.raises(ValueError, match="Expected object or value"):
                load()


def test_wbm_reference(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Pair shuffled IDs, check the version and never overwrite a reference."""
    struct = Structure(Lattice.cubic(3), ["Na"], [[0] * 3]).as_dict()
    distorted = struct | {"lattice": Lattice.orthorhombic(3, 4, 5).as_dict()}
    ids = ["wbm-1-2", "wbm-1-1"]
    for idx, source in enumerate(wbm_symmetry.SOURCES):
        with gzip.open(tmp_path / source.name, "wt", encoding="utf-8") as stream:
            for mat_id in ids[::-1] if idx else ids:
                initial = distorted if mat_id == ids[0] else struct
                entry = (
                    {"computed_structure_entry": {"structure": struct}}
                    if idx
                    else {"initial_structure": initial}
                )
                stream.write(f"{json.dumps({'material_id': mat_id} | entry)}\n")
    monkeypatch.setattr(wbm_symmetry, "ProcessPoolExecutor", ThreadPoolExecutor)
    monkeypatch.setattr(
        DataFiles, "path", property(lambda source: f"{tmp_path}/{source.name}")
    )
    path = DataFiles.wbm_symmetry.path
    wbm_symmetry.write_reference(path, 1)
    frames = wbm_symmetry.load_reference(wbm_symmetry.TOLERANCES)
    for prec, frame in frames.items():
        assert frame.spg_num.tolist() == [221, 221]
        assert frame.init_spg_num.to_dict() == {ids[0]: 47, ids[1]: 221}
        # Only the scoring tolerances carry operation counts.
        assert frame.get(Key.n_sym_ops, pd.Series()).tolist() == (
            [48, 48] if prec in eval_geo_opt.SYMPRECS else []
        )
    with pytest.raises(FileExistsError, match="Refusing to overwrite"):
        wbm_symmetry.write_reference(path, 1)
    # a reference built with another moyopy is never scored against
    monkeypatch.setattr(wbm_symmetry, "MOYO_VERSION", "other")
    with pytest.raises(ValueError, match="was built from other sources or moyopy"):
        wbm_symmetry.load_reference()


def test_tolerance_scan(tmp_path: Path) -> None:
    """Exclude overlapping sites and count nonmonotone first matches only once."""
    struct = Structure(Lattice.cubic(3), ["Na", "Cl"], [[0] * 3, [0.01] * 3])
    path = write_geo_opt_file(tmp_path, ["overlap"], struct)
    shifts = {"ok": [0.49] * 3, "shifted": [0.001, 0, 0], "not selected": [0] * 3}
    with gzip.open(path, "at", encoding="utf-8") as stream:
        for mat_id, shift in shifts.items():
            struct.translate_sites([1], shift)
            record = dict(material_id=mat_id, structure=struct.as_dict())
            stream.write(f"{json.dumps(record)}\n")
    ids = ["ok", "shifted"]
    groups, excluded = wbm_symmetry.scan_model(str(path), pd.Index(["overlap", *ids]))
    assert excluded == 1
    # 0.003 A off the center is cubic again at 0.01 A
    assert groups.T.to_dict("list") == {
        "ok": [221] * 5,
        "shifted": [99, 99, 99, 221, 221],
    }
    references = {
        prec: pd.DataFrame({"init_spg_num": [221, 1], "spg_num": [group, 99]}, ids)
        for prec, group in zip(
            wbm_symmetry.TOLERANCES, [1, 221, 1, 221, 221], strict=True
        )
    }
    assert wbm_symmetry.tolerance_metrics(groups, references) == dict(
        n=2,
        changed=[2, 1, 2, 1, 1],
        recovered=[1, 1, 1, 0, 0],
        preserved=[0, 1, 0, 1, 1],
        n_stable=1,
        stable_matches=[1, 1, 1, 0, 0],
        first_match=[1, 1, 0, 0, 0],
    )


def test_main_reports_every_model(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A failing model hides neither later failures nor models without geometry."""
    outcomes = {
        "mace_mp_0": ValueError("boom 1"),
        "chgnet_0_3_0": RuntimeError("boom 2"),
        "m3gnet": None,
    }

    def fake_analyze(model: Model, *_args: object, **kwargs: object) -> None:
        assert kwargs["workers"] == 3
        if error := outcomes[model.name]:
            raise error

    monkeypatch.setattr(eval_geo_opt, "analyze_model", fake_analyze)
    monkeypatch.setattr(wbm_symmetry, "load_reference", dict)
    assert eval_geo_opt.main(["--workers", "3", "--models", *outcomes]) == 1
    assert "1 skipped, 2 failed" in capsys.readouterr().out
