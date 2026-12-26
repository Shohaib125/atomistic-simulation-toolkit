
import numpy as np
import pytest

from atomistic_simulation_toolkit.analysis.msd import (
    calculate_msd,
    calculate_time_averaged_msd
)


# ============================================================
# Initial-frame MSD tests
# ============================================================

def test_initial_frame_msd_single_atom():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 0, 0]],
        [[2, 0, 0]],
        [[3, 0, 0]]
    ])

    result = calculate_msd(positions)

    np.testing.assert_allclose(
        result,
        [0, 1, 4, 9]
    )


def test_initial_frame_msd_multiple_atoms():
    positions = np.array([
        [
            [0, 0, 0],
            [0, 0, 0]
        ],
        [
            [1, 0, 0],
            [2, 0, 0]
        ],
        [
            [2, 0, 0],
            [4, 0, 0]
        ]
    ])

    result = calculate_msd(positions)

    # Frame 0: (0 + 0) / 2 = 0
    # Frame 1: (1 + 4) / 2 = 2.5
    # Frame 2: (4 + 16) / 2 = 10

    np.testing.assert_allclose(
        result,
        [0, 2.5, 10]
    )


def test_initial_frame_msd_three_dimensional_displacement():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 2, 2]]
    ])

    result = calculate_msd(positions)

    # Squared displacement = 1^2 + 2^2 + 2^2 = 9

    np.testing.assert_allclose(
        result,
        [0, 9]
    )


def test_initial_frame_msd_zero_displacement():
    positions = np.zeros((4, 2, 3))

    result = calculate_msd(positions)

    np.testing.assert_allclose(
        result,
        [0, 0, 0, 0]
    )


# ============================================================
# Time-origin-averaged MSD tests
# ============================================================

def test_time_averaged_msd():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 0, 0]],
        [[2, 0, 0]],
        [[3, 0, 0]]
    ])

    result = calculate_time_averaged_msd(positions)

    np.testing.assert_allclose(
        result,
        [0, 1, 4, 9]
    )


def test_time_averaged_msd_max_lag():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 0, 0]],
        [[2, 0, 0]],
        [[3, 0, 0]]
    ])

    result = calculate_time_averaged_msd(
        positions,
        max_lag=2
    )

    np.testing.assert_allclose(
        result,
        [0, 1, 4]
    )


def test_time_averaged_msd_multiple_atoms():
    positions = np.array([
        [
            [0, 0, 0],
            [0, 0, 0]
        ],
        [
            [1, 0, 0],
            [2, 0, 0]
        ],
        [
            [2, 0, 0],
            [4, 0, 0]
        ]
    ])

    result = calculate_time_averaged_msd(positions)

    # Lag 1:
    # Atom 1: 1 and 1
    # Atom 2: 4 and 4
    # Average = 2.5
    #
    # Lag 2:
    # Atom 1: 4
    # Atom 2: 16
    # Average = 10

    np.testing.assert_allclose(
        result,
        [0, 2.5, 10]
    )


def test_time_averaged_msd_zero_lag():
    positions = np.array([
        [[1, 2, 3]],
        [[2, 3, 4]],
        [[3, 4, 5]]
    ])

    result = calculate_time_averaged_msd(positions)

    assert result[0] == 0


def test_time_averaged_msd_zero_displacement():
    positions = np.zeros((5, 3, 3))

    result = calculate_time_averaged_msd(positions)

    np.testing.assert_allclose(
        result,
        np.zeros(5)
    )


def test_time_averaged_msd_translation_invariance():
    positions = np.array([
        [[0, 0, 0]],
        [[1, 2, 0]],
        [[2, 4, 0]],
        [[3, 6, 0]]
    ])

    translated_positions = positions + np.array(
        [10, -5, 20]
    )

    original = calculate_time_averaged_msd(positions)

    translated = calculate_time_averaged_msd(
        translated_positions
    )

    np.testing.assert_allclose(
        original,
        translated
    )


# ============================================================
# Input validation tests
# ============================================================

@pytest.mark.parametrize(
    "invalid_positions",
    [
        np.array([0, 1, 2]),
        np.zeros((3, 3)),
        np.zeros((3, 2, 2)),
        np.zeros((3, 2, 3, 1))
    ]
)
def test_invalid_position_shapes(invalid_positions):
    with pytest.raises(ValueError):
        calculate_msd(invalid_positions)


def test_single_frame_rejected():
    positions = np.zeros((1, 2, 3))

    with pytest.raises(ValueError, match="two frames"):
        calculate_msd(positions)


def test_zero_atoms_rejected():
    positions = np.zeros((3, 0, 3))

    with pytest.raises(ValueError, match="one atom"):
        calculate_msd(positions)


@pytest.mark.parametrize(
    "invalid_value",
    [
        np.nan,
        np.inf,
        -np.inf
    ]
)
def test_non_finite_positions_rejected(invalid_value):
    positions = np.zeros((3, 2, 3))
    positions[1, 0, 0] = invalid_value

    with pytest.raises(ValueError, match="finite"):
        calculate_msd(positions)


def test_non_numeric_positions_rejected():
    positions = [
        [["invalid", 0, 0]],
        [[1, 0, 0]]
    ]

    with pytest.raises(ValueError, match="numerical"):
        calculate_msd(positions)


# ============================================================
# Maximum lag validation tests
# ============================================================

@pytest.mark.parametrize(
    "invalid_max_lag",
    [
        0,
        -1,
        5
    ]
)
def test_invalid_max_lag_range(invalid_max_lag):
    positions = np.zeros((4, 1, 3))

    with pytest.raises(ValueError):
        calculate_time_averaged_msd(
            positions,
            max_lag=invalid_max_lag
        )


@pytest.mark.parametrize(
    "invalid_max_lag",
    [
        1.5,
        2.0,
        "2",
        True,
        None
    ]
)
def test_invalid_max_lag_type(invalid_max_lag):
    positions = np.zeros((4, 1, 3))

    if invalid_max_lag is None:
        # None is valid and means use the maximum possible lag.
        result = calculate_time_averaged_msd(
            positions,
            max_lag=None
        )

        assert len(result) == 4

    else:
        with pytest.raises(ValueError):
            calculate_time_averaged_msd(
                positions,
                max_lag=invalid_max_lag
            )


def test_invalid_positions_rejected_by_time_averaged_msd():
    positions = np.zeros((1, 2, 3))

    with pytest.raises(ValueError):
        calculate_time_averaged_msd(positions)
