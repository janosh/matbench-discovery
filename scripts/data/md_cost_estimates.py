"""Reproduce the nine December 2026 shared-GPU MD time estimates.

Run `uv run --no-project scripts/data/md_cost_estimates.py`. The adjacent CSV
records steps/s. See md-metrics-design.md for the sampling and exclusions.
"""

import csv
import os
from collections import defaultdict
from decimal import ROUND_HALF_UP, Decimal
from statistics import mean


def estimate_times() -> dict[tuple[str, str], float]:
    """Return idle-equivalent seconds per (model, system) and print calibration."""
    ratios = defaultdict(list)
    idle, shared = {}, {}
    with open(f"{os.path.splitext(__file__)[0]}.csv", encoding="utf-8") as file:
        rows = csv.reader(file)
        next(rows)
        for model, system, idle_rate, *repeats in rows:
            key = model, system
            if key in idle or key in shared:
                raise ValueError(f"Duplicate measurement for {key}")
            if not idle_rate:
                shared[key] = 20_000 / float(repeats[0])
                continue
            idle[key] = 20_000 / float(idle_rate)
            # Only the two controls have three shared repeats. The first GRACE
            # window includes XLA compilation, invalidating all three CsSnI3 rates.
            if not any(repeats) or model == "grace-3l-oam-l":
                continue
            if key != ("grace-2l-oam-l", "CsSnI3_500K_Ivor_VASP"):
                ratios[model].extend(float(idle_rate) / float(rate) for rate in repeats)

    # Reconstruct the applied 1.75 from the two displayed control means.
    means = []
    for model, values in ratios.items():
        print(f"{model}: {mean(values):.6f} ({min(values):.4f}-{max(values):.4f})")
        means.append(Decimal(f"{mean(values):.2f}"))
    factor = float(mean(means).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    raw_mean = mean(mean(values) for values in ratios.values())
    print(f"Mean before rounding: {raw_mean:.6f}, applied factor: {factor}")
    return idle | {key: seconds / factor for key, seconds in shared.items()}


if __name__ == "__main__":
    totals = defaultdict(float)
    for (model, _system), seconds in estimate_times().items():
        totals[model] += seconds
    for model, seconds in totals.items():
        print(f"{model}: {seconds:.0f} s")
