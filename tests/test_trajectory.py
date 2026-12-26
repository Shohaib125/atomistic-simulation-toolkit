
import numpy as np
import pytest

from atomistic_simulation_toolkit.io import unwrap_positions


# ============================================================
# Basic trajectory unwrapping tests
# ============================================================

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


# ============================================================
# Periodic boundary crossing tests
# ============================================================

def test_unwrap_crossing_multiple_directions():
    positions = np.array([
        [[9.8, 0.2, 9.7]],
        [[0.2, 9.8, 0.1]],
    ])

    result = unwrap_positions(
        positions,
        box_lengths=[10, 10, 10]
    )

    expected = np.array([
        [[9.8, 0.2, 9.7]],
        [[10.2, -0.2, 10.1]],
    ])

    np.testing.assert_allclose(result, expected)


def test_unwrap_multiple_boundary_crossings():
    positions = np.array([
        [[9.5, 5.0, 5.0]],
        [[0.5, 5.0, 5.0]],
        [[1.5, 5.0, 5.0]],
        [[2.5, 5.0, 5.0]],
    ])

    result = unwrap_positions(
        positions,
        box_lengths=[10, 10, 10]
    )

    expected = np.array([
        [[9.5, 5.0, 5.0]],
        [[10.5, 5.0, 5.0]],
        [[11.5, 5.0, 5.0]],
        [[12.5, 5.0, 5.0]],
    ])

    np.testing.assert_allclose(result, expected)


def test_unwrap_anisotropic_box():
    positions = np.array([
        [[9.8, 19.8, 29.8]],
        [[0.2, 0.2, 0.2]],
    ])

    result = unwrap_positions(
        positions,
        box_lengths=[10, 20, 30]
    )

    expected = np.array([
        [[9.8, 19.8, 29.8]],
        [[10.2, 20.2, 30.2]],
    ])

    np.testing.assert_allclose(result, expected)


# ============================================================
# Single-frame and stationary trajectory tests
# ============================================================

def test_unwrap_single_frame():
    positions = np.array([
        [
            [1.0, 2.0, 3.0],
            [4.0, 5.0, 6.0],
        ]
    ])

    result = unwrap_positions(
        positions,
        box_lengths=[10, 10, 10]
    )

    np.testing.assert_allclose(result, positions)


def test_unwrap_stationary_atoms():
    positions = np.array([
        [[3.0, 4.0, 5.0]],
        [[3.0, 4.0, 5.0]],
        [[3.0, 4.0, 5.0]],
    ])

    result = unwrap_positions(
        positions,
        box_lengths=[10, 10, 10]
    )

    np.testing.assert_allclose(result, positions)


# ============================================================
# Input validation tests
# ============================================================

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


@pytest.mark.parametrize(
    "invalid_positions",
    [
        np.empty((0, 1, 3)),
        np.empty((2, 0, 3)),
        np.empty((2, 1, 2)),
        np.empty((2, 1, 4)),
    ]
)
def test_invalid_position_dimensions(invalid_positions):
    with pytest.raises(ValueError):
        unwrap_positions(
            invalid_positions,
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


@pytest.mark.parametrize(
    "invalid_box",
    [
        [10, 10],
        [10, 10, 10, 10],
        [10, -10, 10],
        [10, np.nan, 10],
        [10, np.inf, 10],
    ]
)
def test_invalid_box_variants(invalid_box):
    positions = np.array([
        [[1.0, 2.0, 3.0]],
        [[2.0, 3.0, 4.0]],
    ])

    with pytest.raises(ValueError):
        unwrap_positions(
            positions,
            box_lengths=invalid_box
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


@pytest.mark.parametrize(
    "invalid_value",
    [
        np.nan,
        np.inf,
        -np.inf,
    ]
)
def test_non_finite_position_values(invalid_value):
    positions = np.array([
        [[1.0, 2.0, 3.0]],
        [[2.0, 3.0, 4.0]],
    ])

    positions[1, 0, 1] = invalid_value

    with pytest.raises(ValueError):
        unwrap_positions(
            positions,
            box_lengths=[10, 10, 10]
        )


def test_non_numeric_positions_rejected():
    positions = [
        [[1.0, 2.0, 3.0]],
        [["invalid", 3.0, 4.0]],
    ]

    with pytest.raises(ValueError, match="numerical"):
        unwrap_positions(
            positions,
            box_lengths=[10, 10, 10]
        )


def test_non_numeric_box_rejected():
    positions = np.array([
        [[1.0, 2.0, 3.0]],
        [[2.0, 3.0, 4.0]],
    ])

    with pytest.raises(ValueError, match="numerical"):
        unwrap_positions(
            positions,
            box_lengths=[10, "invalid", 10]
        )
