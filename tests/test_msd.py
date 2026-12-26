
import numpy as np
import pytest

from atomistic_simulation_toolkit.analysis.msd import (
    calculate_msd,
    calculate_time_averaged_msd
)

def test_time_averaged_msd():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 0, 0]],
        [[2, 0, 0]],
        [[3, 0, 0]]
    ])

    result = calculate_time_averaged_msd(positions)

    np.testing.assert_allclose(result, [0, 1, 4, 9])


def test_time_averaged_msd_max_lag():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 0, 0]],
        [[2, 0, 0]],
        [[3, 0, 0]]
    ])

    result = calculate_time_averaged_msd(
        positions, max_lag=2
    )

    np.testing.assert_allclose(result, [0, 1, 4])


def test_invalid_max_lag():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 0, 0]]
    ])

    with pytest.raises(ValueError):
        calculate_time_averaged_msd(positions, max_lag=5)
