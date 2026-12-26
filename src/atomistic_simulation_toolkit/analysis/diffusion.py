
"""Diffusion coefficient analysis."""

import numpy as np


def calculate_diffusion_coefficient(
    msd,
    time_step,
    dimension=3,
    start=1,
    end=None
):
    """
    Calculate diffusion coefficient from the linear MSD region.

    Einstein relation:
        D = slope(MSD) / (2 * dimension)

    Parameters
    ----------
    msd : array-like
        MSD values.
    time_step : float
        Time between consecutive trajectory frames.
    dimension : int
        Number of spatial dimensions (1, 2 or 3).
    start : int
        First MSD index included in the linear fit.
    end : int, optional
        Last index boundary (exclusive).

    Returns
    -------
    float
        Diffusion coefficient in position_unit**2 / time_unit.
    """
    msd = np.asarray(msd, dtype=float)

    if msd.ndim != 1 or len(msd) < 3:
        raise ValueError("MSD must be a 1D array with at least 3 values.")

    if not np.all(np.isfinite(msd)):
        raise ValueError("MSD must contain finite values.")

    if not np.isfinite(time_step) or time_step <= 0:
        raise ValueError("time_step must be positive and finite.")

    if dimension not in (1, 2, 3):
        raise ValueError("dimension must be 1, 2, or 3.")

    if not isinstance(start, (int, np.integer)) or start < 0:
        raise ValueError("start must be a non-negative integer.")

    if end is None:
        end = len(msd)

    if not isinstance(end, (int, np.integer)):
        raise ValueError("end must be an integer.")

    if end > len(msd) or end - start < 2:
        raise ValueError("At least two fitting points are required.")

    time = np.arange(len(msd)) * time_step

    slope, _ = np.polyfit(
        time[start:end],
        msd[start:end],
        1
    )

    return slope / (2 * dimension)
