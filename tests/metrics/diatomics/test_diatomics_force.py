"""Test force-based metrics for diatomic curves."""

from collections.abc import Callable

import numpy as np
import pytest

from matbench_discovery.metrics import diatomics


def x_forces(first_atom_x: list[float] | np.ndarray) -> np.ndarray:
    """Equal and opposite (n_distances, 2, 3) forces with the given x on atom 0."""
    forces = np.zeros((len(first_atom_x), 2, 3))
    forces[:, 0, 0] = first_atom_x
    forces[:, 1, 0] = -forces[:, 0, 0]
    return forces


OSCILLATING = [1.0, 2.0, -1.0, 3.0, -2.0]  # diffs [1, -3, 4, -5]
STEP = [1.0] * 20 + [-1.0] * 20


@pytest.mark.parametrize(
    ("metric_fn", "first_atom_x", "expected"),
    [
        (diatomics.calc_force_flips, OSCILLATING, 3),
        (diatomics.calc_force_flips, STEP, 1),
        # forces below 0.01 eV/Å count as zero
        (diatomics.calc_force_flips, [0.005, -0.005, 1, -1], 1),
        (diatomics.calc_force_flips, [0.01, -0.01, 1, -1], 3),
        # |1| + |-3| + |4| + |-5|
        (diatomics.calc_force_total_variation, OSCILLATING, 13),
        (diatomics.calc_force_total_variation, np.linspace(-1, 1, 40), 2),
        # all 3 diffs flip: (|1|+|3|) + (|3|+|4|) + (|4|+|5|)
        (diatomics.calc_force_jump, OSCILLATING, 20),
        (diatomics.calc_force_jump, [1.0, 2.0, 3.0, 4.0, 5.0], 0),
    ],
)
def test_force_smoothness_metrics(
    metric_fn: Callable[..., float],
    first_atom_x: list[float] | np.ndarray,
    expected: float,
) -> None:
    """Force flips, total variation and jump on hand-computed curves."""
    seps = np.linspace(5, 1, len(first_atom_x))
    assert metric_fn(seps, x_forces(first_atom_x)) == pytest.approx(expected, abs=1e-12)


def test_force_mae_components() -> None:
    """A 1 eV/Å along-bond error scores 1, not 1/3, and off-axis forces add to it."""
    # different grids compare the linear forces on the distances both cover
    seps_ref, seps_pred = np.linspace(1, 5, 7), np.linspace(1.5, 6, 11)
    f_ref, f_pred = x_forces(3 - seps_ref), x_forces(4 - seps_pred)

    def mae() -> float:
        return diatomics.calc_force_mae(seps_ref, f_ref, seps_pred, f_pred)

    assert mae() == pytest.approx(1, rel=1e-14)
    f_ref[..., 1:] = 8  # off-axis forces of the reference are noise
    assert mae() == pytest.approx(1, rel=1e-14)
    f_pred[..., 1:] = [0.25, -0.5]  # symmetry-breaking non-equivariant model forces
    assert mae() == pytest.approx(1.75, rel=1e-14)
    # both atoms count, and errors of opposite sign don't cancel
    f_ref, f_pred = np.zeros((7, 2, 3)), np.zeros((11, 2, 3))
    f_pred[:, 0, 0], f_pred[:, 1, 0] = seps_pred - 3, 2
    expected = (np.abs(np.linspace(1.5, 5, 200) - 3).mean() + 2) / 2
    assert mae() == pytest.approx(expected, rel=1e-14)


@pytest.mark.parametrize("shape", [(3,), (1, 3), (2, 1), (2, 4)])
def test_force_mae_rejects_malformed_dimers(shape: tuple[int, ...]) -> None:
    """Interpolation must not broadcast one atom's forces over both atoms."""
    seps = np.arange(1, 4)
    with pytest.raises(ValueError, match=r"need shape \(n_distances, 2, 3\)"):
        diatomics.calc_force_mae(seps, x_forces(seps), seps, np.zeros((3, *shape)))


def test_force_energy_mismatch() -> None:
    """Only forces that aren't the negative energy slope count, as do energy jumps."""
    seps = np.linspace(1, 5, 41)
    energies = np.exp(-seps) - 3
    force = np.exp(-seps)  # on the second atom, -dE/dr

    def mismatch(energies: np.ndarray, force: np.ndarray) -> float:
        shuffled = np.random.default_rng(seed=0).permutation(len(seps))
        return diatomics.calc_force_energy_mismatch(
            seps[shuffled], energies[shuffled], x_forces(-force)[shuffled]
        )

    # spline error of exp(-r) on a 0.1 Å grid
    assert mismatch(energies, force) == pytest.approx(0, abs=1e-6)
    assert mismatch(energies, force - 0.3) == pytest.approx(0.3, abs=1e-6)
    # errors of opposite sign don't cancel
    tilted = force + 0.5 * (seps - 3)
    assert mismatch(energies, tilted) == pytest.approx(0.5, abs=1e-6)
    # a 2 eV jump spread over the 4 Å range
    jump = energies + 2 * (seps > 4.95)
    assert mismatch(jump, force) == pytest.approx(0.5, abs=1e-2)


@pytest.mark.parametrize(
    "x_pred",
    [np.array([4.0, 5.0, 6.0]), np.array([3.0, 4.0, 5.0])],
    ids=["disjoint", "single_shared_point"],
)
def test_force_mae_interpolation_rejects_unusable_overlap(x_pred: np.ndarray) -> None:
    """Force MAE interpolation rejects disjoint or single-point-overlap curves."""
    x_ref = np.array([1.0, 2.0, 3.0])
    forces = np.zeros((3, 2, 3))

    with pytest.raises(ValueError, match="no overlap"):
        diatomics.calc_force_mae(x_ref, forces, x_pred, forces)
