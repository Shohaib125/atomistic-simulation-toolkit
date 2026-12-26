
"""Mean Squared Displacement analysis."""

import numpy as np


def _validate_positions(positions):
    """Validate atomic trajectory coordinates."""
    positions = np.asarray(positions, dtype=float)

    if positions.ndim != 3 or positions.shape[2] != 3:
        raise ValueError(
            "Expected positions with shape (frames, atoms, 3)."
        )

    if positions.shape[0] < 2 or positions.shape[1] < 1:
        raise ValueError(
            "At least two frames and one atom are required."
        )

    if not np.all(np.isfinite(positions)):
        raise ValueError("Positions must contain only finite values.")

    return positions


def calculate_msd(positions):
    """
    Calculate MSD relative to the initial frame.

    Parameters
    ----------
    positions : array-like
        Shape (frames, atoms, 3).

    Returns
    -------
    numpy.ndarray
        MSD values for each frame.
    """
    positions = _validate_positions(positions)

    displacement = positions - positions[0]

    squared_displacement = np.sum(displacement**2, axis=2)

    return np.mean(squared_displacement, axis=1)


def calculate_time_averaged_msd(positions, max_lag=None):
    """
    Calculate MSD averaged over time origins and atoms.

    Parameters
    ----------
    positions : array-like
        Unwrapped atomic positions with shape
        (frames, atoms, 3).
    max_lag : int, optional
        Maximum time lag in frames.

    Returns
    -------
    numpy.ndarray
        Time-origin-averaged MSD for each lag.
    """
    positions = _validate_positions(positions)

    n_frames = positions.shape[0]

    if max_lag is None:
        max_lag = n_frames - 1

    if not isinstance(max_lag, (int, np.integer)):
        raise ValueError("max_lag must be an integer.")

    if max_lag < 1 or max_lag >= n_frames:
        raise ValueError(
            "max_lag must be between 1 and frames - 1."
        )

    msd = np.zeros(max_lag + 1)

    for lag in range(1, max_lag + 1):
        displacement = (
            positions[lag:] - positions[:-lag]
        )

        squared_displacement = np.sum(
            displacement**2, axis=2
        )

        msd[lag] = np.mean(squared_displacement)

    return msd
