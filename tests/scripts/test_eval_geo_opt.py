"""Tests for scripts/evals/geo_opt.py's per-model, per-symprec analysis step."""

import gzip
import json
import os
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from threading import Barrier
from unittest.mock import PropertyMock, patch

import pandas as pd
import pytest
from pymatgen.core import Lattice, Structure

from matbench_discovery.cli import eval_models, parse_cli_args
from matbench_discovery.enums import Key, Model
from scripts.evals import geo_opt as eval_geo_opt

MOYO_VERSION = "0.4.2"
SYMPREC = 1e-2
ANALYSIS_CSV = f"2026-07-01-geo-opt-symprec=1e-2-moyo={MOYO_VERSION}.csv.gz"
# registered analysis from an older moyopy: must be recomputed, never overwritten
STALE_CSV = "2026-07-01-geo-opt-symprec=1e-2-moyo=0.4.1.csv.gz"
ARTIFACT_DIR = Model["alignn"].artifact_dir  # models/<family>/<key> in the cache dir
STALE_REF = {"analysis_file": {"name": f"{ARTIFACT_DIR}/{STALE_CSV}"}}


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


def fake_analysis(material_ids: list[str]) -> pd.DataFrame:
    """Analysis frame with the columns calc_geo_opt_metrics needs."""
    return pd.DataFrame(
        {
            Key.structure_rmsd_vs_dft: [0.01] * len(material_ids),
            Key.spg_num_diff: [0] * len(material_ids),
            Key.n_sym_ops_diff: [0] * len(material_ids),
        },
        index=pd.Index(material_ids, name="material_id"),
    )


PUBLISHED_ANALYSIS = {
    "name": f"{ARTIFACT_DIR}/{ANALYSIS_CSV}",
    "url": "https://figshare.com/files/1",
    "size": 1,
    "md5": "0" * 32,  # a download or verification would fail on this
}


@pytest.mark.parametrize(
    ("debug_mode", "cached", "geo_opt_metrics", "geo_opt_rewritten"),
    [
        (0, True, {}, False),
        # a null symprec entry in the model YAML reads as no published analysis
        (0, True, {"symprec=1e-2": None}, False),
        (
            0,
            False,
            {"symprec=1e-2": STALE_REF},
            False,
        ),
        (3, False, {}, False),
        (3, True, {}, False),
        # geo-opt file rewritten after the CSV (e.g. a discovery merge): recompute
        (0, True, {}, True),
        (3, True, {}, True),
        # published analysis but the geo-opt ref lost its md5 (rewritten): recompute
        # without downloading or verifying the old analysis
        (0, True, {"symprec=1e-2": {"analysis_file": PUBLISHED_ANALYSIS}}, False),
    ],
    ids=[
        "cached-full",
        "cached-full-null-yaml",
        "stale-moyo-version",
        "debug-fresh",
        "debug-cached",
        "cached-full-geo-opt-rewritten",
        "debug-cached-geo-opt-rewritten",
        "published-analysis-geo-opt-rewritten",
    ],
)
def test_analyze_model_symprec_metrics_and_debug_paths(
    debug_mode: int,
    cached: bool,
    geo_opt_metrics: dict[str, object],
    geo_opt_rewritten: bool,
    artifact_cache: Path,
) -> None:
    """Cached CSVs skip geo-opt files unless changed since; debug spares real output."""
    material_ids = [f"wbm-1-{idx}" for idx in range(5)]
    model_dir = artifact_cache / ARTIFACT_DIR
    geo_opt_path = write_geo_opt_file(model_dir, material_ids)
    old_path = model_dir / STALE_CSV
    fake_analysis(material_ids[:1]).to_csv(old_path)
    historical_bytes = old_path.read_bytes()
    full_csv_path = model_dir / ANALYSIS_CSV
    debug_csv_path = model_dir / "debug" / str(debug_mode) / ANALYSIS_CSV
    expected_csv_path = debug_csv_path if debug_mode else full_csv_path
    n_analyzed = debug_mode or len(material_ids)
    if cached:
        expected_csv_path.parent.mkdir(parents=True, exist_ok=True)
        fake_analysis(material_ids[:n_analyzed]).to_csv(expected_csv_path)
        csv_mtime = os.path.getmtime(expected_csv_path)
        geo_opt_mtime = csv_mtime + (10 if geo_opt_rewritten else -10)
        os.utime(geo_opt_path, (geo_opt_mtime, geo_opt_mtime))
    published = "md5" in str(geo_opt_metrics)
    recomputed = not cached or geo_opt_rewritten or published
    if debug_mode:
        # a cached CSV from a different subset size must not be picked up
        other_debug_csv = model_dir / "debug" / "10" / ANALYSIS_CSV
        other_debug_csv.parent.mkdir(parents=True)
        fake_analysis(material_ids[:4]).to_csv(other_debug_csv)

    def fake_pred_vs_ref(
        df_model_analysis: pd.DataFrame, *_args: object, **_kwargs: object
    ) -> pd.DataFrame:
        return fake_analysis(list(df_model_analysis.index))

    def fake_sym_info(structs: dict[str, Structure], **_kwargs: object) -> pd.DataFrame:
        return pd.DataFrame(index=pd.Index(structs, name="material_id"))

    pred_file = {"name": f"{ARTIFACT_DIR}/{geo_opt_path.name}"}
    metrics = {"geo_opt": {"pred_file": pred_file, **geo_opt_metrics}}
    with (
        patch.object(
            Model,
            "geo_opt_path",
            new_callable=PropertyMock,
            return_value=str(geo_opt_path),
        ) as mock_geo_opt_path,
        patch.object(Model, "metrics", new_callable=PropertyMock, return_value=metrics),
        patch.object(
            eval_geo_opt.symmetry,
            "analyze_symmetry",
            side_effect=fake_sym_info,
        ) as mock_sym_info,
        patch.object(
            eval_geo_opt.symmetry,
            "pred_vs_ref_struct_symmetry",
            side_effect=fake_pred_vs_ref,
        ),
        patch.object(eval_geo_opt.geo_opt, "write_metrics_to_yaml") as mock_write,
        patch.object(
            eval_geo_opt, "load_dft_structs", return_value={}
        ) as mock_dft_structs,
    ):
        df_metrics = eval_geo_opt.analyze_model_symprec(
            Model["alignn"],
            SYMPREC,
            MOYO_VERSION,
            df_dft_analysis=pd.DataFrame(index=pd.Index(material_ids)),
            debug_mode=debug_mode,
        )

    assert df_metrics is not None
    assert old_path.read_bytes() == historical_bytes
    # metrics are derived from the (cached or fresh) analysis in every mode
    assert df_metrics["n_structures"].iloc[0] == n_analyzed
    # full runs score the whole test set, debug runs only their subset: 1 - 0.01/0.05
    assert df_metrics["rmsd_auc"].iloc[0] == pytest.approx(0.8, rel=1e-12)
    assert mock_sym_info.call_count == recomputed
    # a cached analysis must not resolve (download) or parse the multi-GB file
    assert mock_geo_opt_path.call_count == recomputed
    # nor load DFT structures, and a recompute only those of the analyzed IDs
    dft_requests = [call.args for call in mock_dft_structs.call_args_list]
    assert dft_requests == [(set(material_ids[:n_analyzed]),)] * recomputed
    assert os.path.isfile(expected_csv_path)
    if debug_mode:
        # debug subsets land in debug/ and are never written to the model YAML
        assert not os.path.isfile(full_csv_path)
        mock_write.assert_not_called()
    else:
        mock_write.assert_called_once()
        assert mock_write.call_args.args[0] is Model["alignn"]
        assert mock_write.call_args.kwargs["regenerated"] is recomputed
        assert mock_write.call_args.kwargs["symprec"] == SYMPREC
        # script joins with "/", so normalize before comparing (Windows uses "\")
        written_csv_path = os.path.normpath(mock_write.call_args.args[2])
        assert written_csv_path == os.path.normpath(full_csv_path)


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
        patch.object(eval_geo_opt, "analyze_model_symprec") as mock_analyze,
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
    assert mock_path.call_count == (ran and not write_reference)
    assert mock_load.call_count == mock_write.call_count == (ran and write_reference)
    # threads finish in any order
    analyzed = sorted(call.kwargs["model"].name for call in mock_analyze.call_args_list)
    expected = sorted(model.name for model in eval_models(parse_cli_args([])))
    assert analyzed == (expected if ran else [])
    if ran:  # model analyses load the DFT structures they need themselves
        assert "dft_structs" not in mock_analyze.call_args.kwargs
