
import numpy as np
import pytest

from atomistic_simulation_toolkit.io import unwrap_positions


def test_unwrap_single_boundary_crossing():
    positions = np.array([
        [[9.8, 5.0, 5.0]],
        [[0.2, 5.0, 5.0]],
        [[0.6, 5.0, 5.0]],
    ])

    result = unwrap_positions(
        positions,
        box_lengths=[10, 10, 10]
    )

    expected = np.array([
        [[9.8, 5.0, 5.0]],
        [[10.2, 5.0, 5.0]],
        [[10.6, 5.0, 5.0]],
    ])

    np.testing.assert_allclose(result, expected)


def test_unwrap_multiple_atoms():
    positions = np.array([
        [
            [9.8, 1.0, 1.0],
            [2.0, 2.0, 2.0],
        ],
        [
            [0.2, 1.0, 1.0],
            [2.5, 2.0, 2.0],
        ],
    ])

    result = unwrap_positions(
        positions,
        box_lengths=[10, 10, 10]
    )

    expected = np.array([
        [
            [9.8, 1.0, 1.0],
            [2.0, 2.0, 2.0],
        ],
        [
            [10.2, 1.0, 1.0],
            [2.5, 2.0, 2.0],
        ],
    ])

    np.testing.assert_allclose(result, expected)


def test_unwrap_no_boundary_crossing():
    positions = np.array([
        [[1.0, 2.0, 3.0]],
        [[1.5, 2.5, 3.5]],
        [[2.0, 3.0, 4.0]],
    ])

    result = unwrap_positions(
        positions,
        box_lengths=[10, 10, 10]
    )

    np.testing.assert_allclose(result, positions)


def test_invalid_position_shape():
    positions = np.array([
        [1.0, 2.0, 3.0],
        [2.0, 3.0, 4.0],
    ])

    with pytest.raises(ValueError):
        unwrap_positions(
            positions,
            box_lengths=[10, 10, 10]
        )


def test_invalid_box_lengths():
    positions = np.array([
        [[1.0, 2.0, 3.0]],
        [[2.0, 3.0, 4.0]],
    ])

    with pytest.raises(ValueError):
        unwrap_positions(
            positions,
            box_lengths=[10, 0, 10]
        )


def test_non_finite_positions():
    positions = np.array([
        [[1.0, 2.0, 3.0]],
        [[np.nan, 3.0, 4.0]],
    ])

    with pytest.raises(ValueError):
        unwrap_positions(
            positions,
            box_lengths=[10, 10, 10]
        )
