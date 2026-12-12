"""Tests for the per-model sweep shared by scripts/evals."""

from importlib import import_module

import pytest

from matbench_discovery import cli
from matbench_discovery.enums import Model
from scripts.evals import evaluate_models

MODEL_A, MODEL_B = Model["mace_mp_0"], Model["chgnet_0_3_0"]
Outcome = str | Exception | None  # skip reason, raised error, or success


@pytest.mark.parametrize(
    ("outcomes", "expected_code", "expected_tally"),
    [
        ({}, 0, "0 skipped, 0 failed"),  # selecting nothing is not a failure
        ({MODEL_A: None}, 0, "0 skipped, 0 failed"),
        # all-skipped is not a failure (e.g. phonons evals for a force model with
        # no phonon predictions must not fail ingestion)
        ({MODEL_A: "no artifact"}, 0, "1 skipped, 0 failed"),
        ({MODEL_A: "no artifact", MODEL_B: "no artifact"}, 0, "2 skipped, 0 failed"),
        ({MODEL_A: ValueError("boom")}, 1, "0 skipped, 1 failed"),
        ({MODEL_A: None, MODEL_B: "no artifact"}, 0, "1 skipped, 0 failed"),
        ({MODEL_A: None, MODEL_B: OSError("boom")}, 1, "0 skipped, 1 failed"),
        ({MODEL_A: "no artifact", MODEL_B: KeyError("boom")}, 1, "1 skipped, 1 failed"),
    ],
    ids=[
        "empty",
        "ok",
        "skip",
        "all-skip",
        "error",
        "ok-skip",
        "ok-error",
        "skip-error",
    ],
)
def test_evaluate_models_exit_code(
    outcomes: dict[Model, Outcome],
    expected_code: int,
    expected_tally: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Exit codes and summaries distinguish successful, skipped, and failed models."""

    def evaluate_one(model: Model) -> str | None:
        outcome = outcomes[model]
        if isinstance(outcome, Exception):
            raise outcome
        return outcome

    assert evaluate_models("test", list(outcomes), evaluate_one) == expected_code
    assert expected_tally in capsys.readouterr().out


@pytest.mark.parametrize(
    ("task", "path_attr"),
    [("phonons", "kappa_103_path"), ("md", "md_path"), ("diatomics", "diatomics_path")],
)
def test_score_requires_declared_predictions(
    monkeypatch: pytest.MonkeyPatch, task: str, path_attr: str
) -> None:
    """The write-free scorers shared with ingest's --check fail without predictions."""
    monkeypatch.setattr(Model, path_attr, property(lambda _self: None))
    with pytest.raises(ValueError, match=f"{MODEL_A.name} declares no .* pred_file"):
        import_module(f"scripts.evals.{task}").score(MODEL_A)


@pytest.mark.parametrize("task", ["phonons", "md", "diatomics"])
def test_evals_default_to_eval_models(
    monkeypatch: pytest.MonkeyPatch, task: str
) -> None:
    """With no --models, evals sweep every non-pending model, superseded included."""
    module = import_module(f"scripts.evals.{task}")
    swept: list[list[Model]] = []
    monkeypatch.setattr(
        module, "evaluate_models", lambda _task, models, _fn: swept.append(models) or 0
    )
    assert module.main([]) == 0
    assert swept == [cli.eval_models(cli.parse_cli_args([]))]
    assert Model["alignn"] in swept[0]  # superseded
