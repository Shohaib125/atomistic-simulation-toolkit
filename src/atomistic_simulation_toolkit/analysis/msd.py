
"""Mean Squared Displacement analysis."""

import numpy as np


def calculate_msd(positions):
    """
    Calculate MSD relative to the initial frame.

    Parameters
    ----------
    positions : array-like
        Atomic positions with shape (frames, atoms, 3).

    Returns
    -------
    numpy.ndarray
        MSD values for each frame.
    """
    positions = np.asarray(positions, dtype=float)

    if positions.ndim != 3 or positions.shape[2] != 3:
        raise ValueError("Expected positions with shape (frames, atoms, 3).")

    if positions.shape[0] < 2 or positions.shape[1] < 1:
        raise ValueError("At least two frames and one atom are required.")

    if not np.all(np.isfinite(positions)):
        raise ValueError("Positions must contain only finite values.")

    displacement = positions - positions[0]

    squared_displacement = np.sum(displacement**2, axis=2)

    return np.mean(squared_displacement, axis=1)
