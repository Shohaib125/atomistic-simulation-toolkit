
"""Trajectory processing utilities for atomistic simulations."""

import numpy as np


def unwrap_positions(positions, box_lengths):
    """Reconstruct unwrapped atomic trajectories from wrapped positions.

    Consecutive-frame displacements are corrected using the
    minimum-image convention and accumulated over time.

    Parameters
    ----------
    positions : array-like
        Wrapped atomic positions with shape (frames, atoms, 3).

    box_lengths : array-like
        Positive orthorhombic box lengths [Lx, Ly, Lz].

    Returns
    -------
    numpy.ndarray
        Unwrapped atomic positions with shape (frames, atoms, 3).

    Raises
    ------
    ValueError
        If positions or box lengths have invalid shapes, contain
        non-finite values, or cannot be converted to numerical data.

    Notes
    -----
    This method assumes a fixed orthorhombic simulation box.

    The displacement of each atom between consecutive saved
    frames must be strictly less than half the box length in
    every coordinate direction. Otherwise, the true displacement
    cannot be uniquely reconstructed from wrapped positions.

    The first frame is used as the reference configuration.
    Therefore, its absolute image information cannot be recovered
    without additional information.

    This function does not account for changing box dimensions,
    triclinic cells, or non-periodic boundary directions.
    """

    # --------------------------------------------------------
    # 1. Validate and convert atomic positions
    # --------------------------------------------------------

    try:
        positions = np.asarray(positions, dtype=float)

    except (TypeError, ValueError) as exc:
        raise ValueError(
            "positions must contain numerical values."
        ) from exc

    if positions.ndim != 3 or positions.shape[2] != 3:
        raise ValueError(
            "positions must have shape (frames, atoms, 3)."
        )

    if positions.shape[0] < 1 or positions.shape[1] < 1:
        raise ValueError(
            "At least one frame and one atom are required."
        )

    if not np.all(np.isfinite(positions)):
        raise ValueError(
            "Positions must contain finite values."
        )

    # --------------------------------------------------------
    # 2. Validate and convert box dimensions
    # --------------------------------------------------------

    try:
        box = np.asarray(box_lengths, dtype=float)

    except (TypeError, ValueError) as exc:
        raise ValueError(
            "box_lengths must contain numerical values."
        ) from exc

    if box.shape != (3,):
        raise ValueError(
            "box_lengths must contain exactly three values."
        )

    if not np.all(np.isfinite(box)):
        raise ValueError(
            "Box lengths must contain finite values."
        )

    if np.any(box <= 0):
        raise ValueError(
            "Box lengths must be positive."
        )

    # --------------------------------------------------------
    # 3. Initialize unwrapped trajectory
    # --------------------------------------------------------

    unwrapped = np.empty_like(positions)

    # The first frame establishes the reference positions.
    unwrapped[0] = positions[0]

    # --------------------------------------------------------
    # 4. Apply minimum-image convention
    # --------------------------------------------------------

    for frame in range(1, positions.shape[0]):

        # Wrapped displacement between consecutive frames.
        displacement = (
            positions[frame] - positions[frame - 1]
        )

        # Correct periodic boundary crossings.
        displacement -= (
            box * np.round(displacement / box)
        )

        # Accumulate corrected displacement.
        unwrapped[frame] = (
            unwrapped[frame - 1] + displacement
        )

    return unwrapped
