import math

import numpy as np
import pytest

from pypka.mc.exact import exact_mc
from pypka.mc.mc import prepare_mc


def binary_site(energies):
    return prepare_mc([2], [energies], [[1, 0]], np.zeros((2, 2)), [[0, 1]], 1)


def test_single_site_protonation():
    prepared = binary_site([-4 * math.log(10), 0])
    for pH in (2, 4, 6):
        result = exact_mc(prepared, pH, max_configurations=2)
        protonated = 1 / (1 + 10 ** (pH - 4))
        np.testing.assert_allclose(result.mean_occupancy, [protonated], rtol=1e-6)
        np.testing.assert_allclose(
            result.probabilities, [protonated, 1 - protonated], rtol=1e-6
        )


@pytest.mark.parametrize("couple_min", [0, 100])
def test_permuted_lookup_padding_and_all_pairs(couple_min):
    matrix = np.full((6, 6), 99.0)
    for row, col, energy in [
        (4, 1, 1),
        (4, 5, 2),
        (4, 2, 3),
        (0, 1, -1),
        (0, 5, -2),
        (0, 2, -3),
        (4, 3, 4),
        (0, 3, 5),
        (1, 3, -2),
        (5, 3, -1),
        (2, 3, 0),
    ]:
        matrix[row, col] = matrix[col, row] = energy
    prepared = prepare_mc(
        [2, 3, 1],
        [[1, 0, None], [0, 1, 2], [0, None, None]],
        [[1, 0, -500], [0, 0, 1], [0, -500, -500]],
        matrix,
        [[4, 0, -500], [1, 5, 2], [3, -500, -500]],
        couple_min,
    )
    result = exact_mc(prepared, 1)
    np.testing.assert_array_equal(
        result.configurations,
        [[0, 0, 0], [0, 1, 0], [0, 2, 0], [1, 0, 0], [1, 1, 0], [1, 2, 0]],
    )
    weights = np.exp(-np.array([4, 7, 10, 2, 3, 4])) / [10, 10, 100, 1, 1, 10]
    np.testing.assert_allclose(result.log_weights, np.log(weights))
    assert result.log_partition == pytest.approx(math.log(sum(weights)))
    joint = (weights / sum(weights)).reshape(2, 3)
    np.testing.assert_allclose(result.probabilities, joint.ravel())
    np.testing.assert_allclose(
        result.state_probabilities,
        [[*joint.sum(axis=1), 0], joint.sum(axis=0), [1, 0, 0]],
    )
    np.testing.assert_allclose(
        result.mean_occupancy, [joint[0].sum(), joint[:, 2].sum(), 0]
    )


@pytest.mark.parametrize("offset", [-10000, 10000])
def test_extreme_log_weights(offset):
    result = exact_mc(binary_site([offset, offset]), 1)
    np.testing.assert_allclose(result.probabilities, [1 / 11, 10 / 11])
    assert result.log_partition == pytest.approx(math.log(1.1) - offset)


@pytest.mark.parametrize("limit", [0, -1, True, 2.0, None])
def test_invalid_configuration_cap(limit):
    with pytest.raises(ValueError, match="max_configurations"):
        exact_mc(binary_site([0, 0]), 0, max_configurations=limit)


def test_configuration_count_does_not_overflow():
    prepared = prepare_mc(
        [2] * 64,
        [[0, 0]] * 64,
        [[1, 0]] * 64,
        np.zeros((128, 128)),
        np.arange(128).reshape(64, 2),
        1,
    )
    with pytest.raises(ValueError, match=str(2**64)):
        exact_mc(prepared, 7)
