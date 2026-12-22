"""Model-specific exclusions for diatomic metric aggregation."""

from collections.abc import Collection

from matbench_discovery.calculators import CalcModel
from matbench_discovery.metrics.diatomics import NON_MP_ELEMENTS


def is_non_mp_formula(formula: str) -> bool:
    """Whether a diatomic formula involves an element outside the MP element set."""
    return any(element in NON_MP_ELEMENTS for element in formula.split("-"))


def get_excluded_formula_reasons(
    model: CalcModel,
    invalid_formulas: Collection[str] = (),
    curves: Collection[str] = (),
) -> dict[str, str]:
    """Combine YAML-curated and run-discovered exclusions for one model.

    Curated reasons take precedence, but no formula with a curve is excluded: a rerun
    may succeed where the registered one failed. Formulas with elements outside the
    Materials Project set are omitted because metrics skip them globally.
    """
    # the emt debug calculator has no Model YAML to curate exclusions in
    diatomics_metrics = {} if model == "emt" else (model.metrics.get("diatomics") or {})
    curated_reasons = diatomics_metrics.get("excluded_formula_reasons", {})
    reasons = dict.fromkeys(invalid_formulas, "invalid or unsupported curve")
    reasons |= curated_reasons
    return {
        formula: reasons[formula]
        for formula in sorted(reasons)
        if formula not in curves and not is_non_mp_formula(formula)
    }
