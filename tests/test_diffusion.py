
import numpy as np
import pytest

from atomistic_simulation_toolkit.analysis.diffusion import (
    calculate_diffusion_coefficient
)


# ============================================================
# Analytical diffusion coefficient tests
# ============================================================

def test_diffusion_coefficient_3d():
    # MSD = 6 * D * t, with D = 0.25
    msd = np.array([0, 1.5, 3, 4.5, 6])

    result = calculate_diffusion_coefficient(
        msd,
        time_step=1,
        dimension=3
    )

    assert result == pytest.approx(0.25)


def test_diffusion_coefficient_2d():
    # MSD = 4 * D * t, with D = 0.5
    msd = np.array([0, 2, 4, 6, 8])

    result = calculate_diffusion_coefficient(
        msd,
        time_step=1,
        dimension=2
    )

    assert result == pytest.approx(0.5)


def test_diffusion_coefficient_1d():
    # MSD = 2 * D * t, with D = 0.75
    msd = np.array([0, 1.5, 3, 4.5, 6])

    result = calculate_diffusion_coefficient(
        msd,
        time_step=1,
        dimension=1
    )

    assert result == pytest.approx(0.75)


# ============================================================
# Physical time interval tests
# ============================================================

def test_diffusion_coefficient_non_unit_time_step():
    # MSD increases by 0.75 per frame.
    # Physical time between frames = 0.5.
    #
    # MSD slope = 0.75 / 0.5 = 1.5
    # In 1D: D = 1.5 / 2 = 0.75

    msd = np.array([0, 0.75, 1.5, 2.25, 3.0])

    result = calculate_diffusion_coefficient(
        msd,
        time_step=0.5,
        dimension=1
    )

    assert result == pytest.approx(0.75)


def test_diffusion_coefficient_scales_with_time_step():
    msd = np.array([0, 1, 2, 3, 4])

    result_fast = calculate_diffusion_coefficient(
        msd,
        time_step=1,
        dimension=1
    )

    result_slow = calculate_diffusion_coefficient(
        msd,
        time_step=2,
        dimension=1
    )

    assert result_fast == pytest.approx(0.5)
    assert result_slow == pytest.approx(0.25)


# ============================================================
# Fitting interval tests
# ============================================================

def test_diffusion_coefficient_custom_start():
    # Initial points are outside the selected fitting interval.
    # Selected region has slope = 2.
    #
    # D = 2 / (2 * 2) = 0.5

    msd = np.array([0, 100, 4, 6, 8, 10])

    result = calculate_diffusion_coefficient(
        msd,
        time_step=1,
        dimension=2,
        start=2
    )

    assert result == pytest.approx(0.5)


def test_diffusion_coefficient_custom_start_and_end():
    msd = np.array([0, 100, 2, 4, 6, 100])

    result = calculate_diffusion_coefficient(
        msd,
        time_step=1,
        dimension=1,
        start=2,
        end=5
    )

    assert result == pytest.approx(1.0)


def test_diffusion_coefficient_linear_regression_with_noise():
    # Underlying MSD slope = 1.5.
    # The added noise is symmetric and does not change
    # the fitted linear slope.
    #
    # D = 1.5 / (2 * 3) = 0.25

    msd = np.array([
        0.1,
        1.4,
        3.2,
        4.4,
        6.1
    ])

    result = calculate_diffusion_coefficient(
        msd,
        time_step=1,
        dimension=3
    )

    assert result == pytest.approx(0.25)


# ============================================================
# Invalid MSD input tests
# ============================================================

@pytest.mark.parametrize(
    "invalid_msd",
    [
        [0, 1],
        [[0, 1], [2, 3]],
        [],
        [0, 1, 2, 3, 4][:2]
    ]
)
def test_invalid_msd_shape_or_length(invalid_msd):
    with pytest.raises(ValueError):
        calculate_diffusion_coefficient(
            invalid_msd,
            time_step=1
        )


@pytest.mark.parametrize(
    "invalid_value",
    [
        np.nan,
        np.inf,
        -np.inf
    ]
)
def test_non_finite_msd_rejected(invalid_value):
    msd = np.array([0, 1, 2, 3], dtype=float)
    msd[2] = invalid_value

    with pytest.raises(ValueError, match="finite"):
        calculate_diffusion_coefficient(
            msd,
            time_step=1
        )


def test_non_numeric_msd_rejected():
    msd = [0, 1, "invalid", 3]

    with pytest.raises(ValueError, match="numerical"):
        calculate_diffusion_coefficient(
            msd,
            time_step=1
        )


# ============================================================
# Invalid time interval tests
# ============================================================

@pytest.mark.parametrize(
    "invalid_time_step",
    [
        0,
        -1,
        np.nan,
        np.inf,
        -np.inf,
        True,
        "invalid"
    ]
)
def test_invalid_time_step(invalid_time_step):
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError):
        calculate_diffusion_coefficient(
            msd,
            time_step=invalid_time_step
        )


def test_non_scalar_time_step_rejected():
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError, match="scalar"):
        calculate_diffusion_coefficient(
            msd,
            time_step=[1, 2]
        )


# ============================================================
# Invalid dimensionality tests
# ============================================================

@pytest.mark.parametrize(
    "invalid_dimension",
    [
        0,
        4,
        -1,
        1.5,
        "3",
        True
    ]
)
def test_invalid_dimension(invalid_dimension):
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError):
        calculate_diffusion_coefficient(
            msd,
            time_step=1,
            dimension=invalid_dimension
        )


# ============================================================
# Invalid fitting window tests
# ============================================================

@pytest.mark.parametrize(
    "invalid_start",
    [
        -1,
        1.5,
        "1",
        True
    ]
)
def test_invalid_start(invalid_start):
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError):
        calculate_diffusion_coefficient(
            msd,
            time_step=1,
            start=invalid_start
        )


@pytest.mark.parametrize(
    "invalid_end",
    [
        -1,
        1.5,
        "3",
        True,
        5
    ]
)
def test_invalid_end(invalid_end):
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError):
        calculate_diffusion_coefficient(
            msd,
            time_step=1,
            end=invalid_end
        )


def test_start_outside_msd_range():
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError, match="start"):
        calculate_diffusion_coefficient(
            msd,
            time_step=1,
            start=4
        )


def test_insufficient_fitting_points():
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError, match="two fitting points"):
        calculate_diffusion_coefficient(
            msd,
            time_step=1,
            start=2,
            end=3
        )
