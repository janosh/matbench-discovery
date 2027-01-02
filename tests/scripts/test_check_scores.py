"""Tests for scripts/evals/check_scores.py, which CI runs on changed scores."""

import json
import subprocess
from pathlib import Path

import pytest
from pymatgen.core import Lattice, Structure

from matbench_discovery import symmetry
from matbench_discovery.enums import Key, Model
from matbench_discovery.model_yaml import symprec_key
from matbench_discovery.symmetry_files import SYMPRECS, write_symmetry_file
from scripts.evals import check_scores
from tests.scripts.test_eval_geo_opt import analysis_ref, write_geo_opt_file
from tests.utils import patch_model_metadata

SALT = Structure(Lattice.cubic(3.0), ["Na", "Cl"], [[0] * 3, [0.5] * 3])
IDS = [f"wbm-1-{idx}" for idx in range(1, 6)]


@pytest.mark.parametrize(
    ("declared", "atol", "expected"),
    [
        ({"F1": 0.913, "TP": 30082, "nested": {"err": 18.02}}, 5.1e-4, []),
        # undeclared scores, metadata and nulls
        ({"cost": {"n_shards": 2}, "pred_file": {"size": 7}, "MAE": None}, 1e-9, []),
        ({"harmonic": {}, "reproducibility": {}, "status": "partial"}, 1e-9, []),
        ({"analysis_input_md5": "a", "format_version": 2, "reason": "no Xe"}, 1e-9, []),
        ({"excluded_formula_reasons": {"Xe": "no PBE curve"}}, 1e-9, []),
        ({"elements": ["Ba", "Co"]}, 5.1e-4, []),
        ({"elements": ["Ba"]}, 5.1e-4, ["elements is ['Ba', 'Co'], not ['Ba']"]),
        ({"elements": 2}, 5.1e-4, ["elements is ['Ba', 'Co'], not 2"]),
        ({"nested": 0.9}, 5.1e-4, ["nested is {'err': 18.0189}, not 0.9"]),
        ({"F1": [0.913]}, 5.1e-4, ["F1 is 0.91343, not [0.913]"]),
        (
            {"pressure_score": 0.9, "nested": {"extra": 1}, "subset": {"F1": 1}},
            5.1e-4,
            [
                f"{key} can't be recomputed from the submitted files"
                for key in ("pressure_score", "nested.extra", "subset")
            ],
        ),
        ({"F1": 0.913}, 5.1e-5, ["F1 is 0.91343, not 0.913"]),
        ({"F1": None}, 5.1e-4, ["F1 is 0.91343, not None"]),
        # equal at 4 significant digits, but counts are exact
        ({"TP": 30080}, 5.1e-4, ["TP is 30082, not 30080"]),
        ({"TP": 30080.0}, 5.1e-4, ["TP is 30082, not 30080.0"]),
        ({"nested": {"err": 18.0}}, 5.1e-4, ["nested.err is 18.019, not 18.0"]),
        ({"recovery": None}, 5.1e-4, []),  # both undefined
    ],
)
def test_find_mismatches(
    declared: dict[str, object], atol: float, expected: list[str]
) -> None:
    """Rounding passes, anything else declared but different is reported."""
    scores = {
        "F1": 0.91343, "TP": 30082, "nested": {"err": 18.0189},
        "recovery": float("nan"), "elements": ["Ba", "Co"],
    }  # fmt: skip
    assert check_scores.find_mismatches(declared, scores, atol) == expected


@pytest.mark.parametrize(
    ("tamper", "error"),
    [
        (None, None),
        (Key.structure_rmsd_vs_dft, "disagrees with the relaxed structures of 1 out"),
        (Key.spg_num_diff, "disagrees with the relaxed structures of 1 out of 5"),
        ("drop row", "1 are in only one of them, e.g. ..wbm-1-5"),
    ],
)
def test_score_geo_opt(
    tamper: str | None,
    error: str | None,
    artifact_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A forged or dropped analysis row fails, honest rows give the file's scores."""
    model = Model["alignn"]
    model_dir = artifact_cache / model.artifact_dir
    relaxed = SALT.copy().translate_sites([1], [0.01, 0, 0])
    geo_path = write_geo_opt_file(model_dir, IDS, relaxed)
    preds, refs = dict.fromkeys(IDS, relaxed), dict.fromkeys(IDS, SALT)
    distances = symmetry.structure_distances(preds, refs, pbar=False)
    references, analyses = {}, {}
    for prec in SYMPRECS:
        df_pred, df_ref = (
            symmetry.analyze_symmetry(structs, symprec=prec, pbar=False)
            for structs in (preds, refs)
        )
        references[prec] = df_ref.assign(**{Key.init_spg_num: df_ref[Key.spg_num]})
        analyses[prec] = symmetry.pred_vs_ref_struct_symmetry(
            df_pred, df_ref, distances
        )
        if tamper == "drop row":
            analyses[prec] = analyses[prec].iloc[:-1]
        elif tamper:
            analyses[prec].loc[IDS[2], tamper] = 7
    path = model_dir / "analysis.parquet"
    write_symmetry_file(analyses, str(path))

    section: dict[str, object] = {
        "pred_file": {"name": f"{model.artifact_dir}/{geo_path.name}"}
    }
    metadata = {"model_name": "ALIGNN", "metrics": {"geo_opt": section}}
    patch_model_metadata(monkeypatch, model, metadata)
    monkeypatch.setattr(check_scores.wbm_symmetry, "load_reference", lambda: references)
    monkeypatch.setattr(check_scores, "load_dft_structs", lambda _ids: refs)
    assert check_scores.score_geo_opt(model) == {}  # no analysis_file yet
    for prec in SYMPRECS:
        section[symprec_key(prec)] = {"analysis_file": analysis_ref(path)}
    if error:
        with pytest.raises(ValueError, match=error):
            check_scores.score_geo_opt(model)
        return
    scores = check_scores.score_geo_opt(model)
    rmsd = distances[Key.structure_rmsd_vs_dft].iloc[0]
    assert 0 < rmsd < 0.05
    assert scores["rmsd_auc"] == pytest.approx(1 - rmsd / 0.05, rel=1e-12)
    assert scores[symprec_key(1e-5)][Key.symmetry_decrease] == 1


def test_score_diatomics_checks_coverage(monkeypatch: pytest.MonkeyPatch) -> None:
    """The declared count of vibrational frequency fits is recomputed, too."""
    scores = {"metrics": {}, "vib_freq_coverage": {"n_valid": 3}}
    monkeypatch.setattr(check_scores.diatomics, "score", lambda _model: scores)
    recomputed = check_scores.score_diatomics(Model["alignn"])
    declared = {"pbe_vib_freq_coverage": {"n_valid": 4}}
    assert check_scores.find_mismatches(declared, recomputed, 1e-9) == [
        "pbe_vib_freq_coverage.n_valid is 3, not 4"
    ]


def test_main_scores_changed_tasks(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Only sections that differ from the base commit are scored, of new files all
    with predictions, and a wrong score fails the run.
    """

    def git(*args: str) -> None:
        cmd = ("git", "-c", "user.name=test", "-c", "user.email=test@test", *args)
        subprocess.run(cmd, cwd=tmp_path, check=True, capture_output=True)

    model = Model["alignn"]
    yaml_path = tmp_path / "model.yml"
    pred: dict[str, object] = {"pred_file": {"name": "preds"}}
    metrics: dict[str, dict[str, object]] = {
        "discovery": pred | {"F1": 0.5},
        "phonons": {"kappa_103": pred | {"κ_SRME": 0.5}},
        "md": {"status": "not_available"},
        "geo_opt": {"rmsd_auc": 0.5},  # its files are missing, which must not hide it
        "diatomics": pred | {"status": "partial", "reason": "no Xe", "tortuosity": 1},
    }

    def write(metrics: dict[str, dict[str, object]]) -> None:
        text = json.dumps(
            {"model_name": "ALIGNN", "metrics": metrics}, ensure_ascii=False
        )
        yaml_path.write_text(text, encoding="utf-8")
        patch_model_metadata(monkeypatch, model, yaml_path=str(yaml_path))

    monkeypatch.setattr(check_scores, "ROOT", str(tmp_path))
    scores = {
        "discovery": {"F1": 0.5},
        "geo_opt": {"rmsd_auc": 0.5},
        "phonons": {"kappa_103": {"κ_SRME": 0.5}},
        "diatomics": {"tortuosity": 1.0},
    }
    for task in check_scores.SCORERS:
        monkeypatch.setitem(
            check_scores.SCORERS, task, lambda _model, task=task: scores[task]
        )
    git("init")
    git("commit", "--allow-empty", "--no-verify", "-m", "empty")
    write(metrics)
    git("add", "model.yml")
    assert check_scores.changed_tasks("HEAD") == {model: list(scores)}
    assert check_scores.main(["HEAD"]) == 0
    git("commit", "--no-verify", "-m", "model")
    assert check_scores.changed_tasks("HEAD") == {}

    metrics["phonons"] = {"kappa_103": pred | {"κ_SRME": 0.4}}
    write(metrics)
    assert check_scores.changed_tasks("HEAD") == {model: ["phonons"]}
    capsys.readouterr()
    assert check_scores.main(["HEAD"]) == 1
    assert "kappa_103.κ_SRME is 0.5, not 0.4" in capsys.readouterr().out
