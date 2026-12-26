
import numpy as np
import pytest

from atomistic_simulation_toolkit.analysis.msd import calculate_msd


def test_basic_msd():
    positions = np.array([
        [[0, 0, 0], [0, 0, 0]],
        [[1, 0, 0], [0, 2, 0]],
        [[2, 0, 0], [0, 4, 0]]
    ])

    result = calculate_msd(positions)

    expected = np.array([0.0, 2.5, 10.0])

    np.testing.assert_allclose(result, expected)


def test_single_atom():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 0, 0]],
        [[2, 0, 0]]
    ])

    result = calculate_msd(positions)

    np.testing.assert_allclose(result, [0, 1, 4])


def test_invalid_shape():
    positions = np.array([[0, 0, 0], [1, 1, 1]])

    with pytest.raises(ValueError):
        calculate_msd(positions)


def test_non_finite_values():
    positions = np.array([
        [[0, 0, 0]],
        [[np.nan, 0, 0]]
    ])

    with pytest.raises(ValueError):
        calculate_msd(positions)


def test_insufficient_frames():
    positions = np.array([[[0, 0, 0]]])

    with pytest.raises(ValueError):
        calculate_msd(positions)
