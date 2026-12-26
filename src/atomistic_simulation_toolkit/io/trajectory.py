
"""Trajectory processing utilities."""

import numpy as np


def unwrap_positions(positions, box_lengths):
    """
    Reconstruct unwrapped atomic trajectories from wrapped positions.

    Uses the minimum-image convention to identify the displacement
    between consecutive trajectory frames.

    Parameters
    ----------
    positions : array-like
        Wrapped atomic positions with shape (frames, atoms, 3).
    box_lengths : array-like
        Orthorhombic box lengths [Lx, Ly, Lz].

    Returns
    -------
    numpy.ndarray
        Unwrapped atomic positions with shape (frames, atoms, 3).

    Notes
    -----
    This method assumes a fixed orthorhombic simulation box.

    The displacement of each atom between consecutive saved
    frames must be less than half the box length in every
    coordinate direction. Otherwise, the true displacement
    cannot be uniquely reconstructed from wrapped positions.
    """
    positions = np.asarray(positions, dtype=float)
    box = np.asarray(box_lengths, dtype=float)

    if positions.ndim != 3 or positions.shape[2] != 3:
        raise ValueError(
            "positions must have shape (frames, atoms, 3)."
        )

    if positions.shape[0] < 1 or positions.shape[1] < 1:
        raise ValueError(
            "At least one frame and one atom are required."
        )

    if not np.all(np.isfinite(positions)):
        raise ValueError("Positions must contain finite values.")

    if box.shape != (3,) or not np.all(np.isfinite(box)):
        raise ValueError(
            "box_lengths must contain three finite values."
        )

    if np.any(box <= 0):
        raise ValueError("Box lengths must be positive.")

    unwrapped = np.empty_like(positions)

    # The first frame establishes the reference positions.
    unwrapped[0] = positions[0]

    for frame in range(1, positions.shape[0]):

        displacement = (
            positions[frame] - positions[frame - 1]
        )

        # Apply minimum-image convention.
        displacement -= box * np.round(displacement / box)

        # Accumulate corrected displacements.
        unwrapped[frame] = (
            unwrapped[frame - 1] + displacement
        )

    return unwrapped
