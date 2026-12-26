
import numpy as np
import pytest

from atomistic_simulation_toolkit.analysis.diffusion import (
    calculate_diffusion_coefficient
)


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


def test_invalid_time_step():
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError):
        calculate_diffusion_coefficient(
            msd,
            time_step=0
        )


def test_invalid_dimension():
    msd = np.array([0, 1, 2, 3])

    with pytest.raises(ValueError):
        calculate_diffusion_coefficient(
            msd,
            time_step=1,
            dimension=4
        )
