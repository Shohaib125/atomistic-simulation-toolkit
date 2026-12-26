
"""Mean Squared Displacement (MSD) analysis.

Provides initial-frame and time-origin-averaged MSD calculations
for three-dimensional atomic trajectories.

Input trajectories should contain continuous, unwrapped Cartesian
coordinates when periodic boundary conditions are used.
"""

import numpy as np


def _validate_positions(positions):
    """Validate atomic trajectory coordinates.

    Parameters
    ----------
    positions : array-like
        Atomic coordinates with shape (frames, atoms, 3).

    Returns
    -------
    numpy.ndarray
        Validated floating-point coordinate array.

    Raises
    ------
    ValueError
        If the input has an invalid shape, insufficient frames,
        no atoms, or contains non-finite values.
    """
    try:
        positions = np.asarray(positions, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Positions must be convertible to a numerical array."
        ) from exc

    if positions.ndim != 3 or positions.shape[2] != 3:
        raise ValueError(
            "Expected positions with shape (frames, atoms, 3)."
        )

    n_frames, n_atoms, _ = positions.shape

    if n_frames < 2:
        raise ValueError(
            "At least two frames are required."
        )

    if n_atoms < 1:
        raise ValueError(
            "At least one atom is required."
        )

    if not np.all(np.isfinite(positions)):
        raise ValueError(
            "Positions must contain only finite values."
        )

    return positions


def calculate_msd(positions):
    """Calculate MSD relative to the initial simulation frame.

    The calculation averages squared atomic displacements over
    all atoms at each frame.

    Mathematically:

        MSD(t) = < |r_i(t) - r_i(0)|^2 >_i

    Parameters
    ----------
    positions : array-like
        Atomic trajectory coordinates with shape
        (frames, atoms, 3).

        Coordinates must be continuous and unwrapped if
        periodic boundary conditions are used.

    Returns
    -------
    numpy.ndarray
        One-dimensional MSD array with one value per frame.

        The first value is always zero because the displacement
        relative to the initial frame is zero.

    Notes
    -----
    The output is expressed in squared coordinate units.

    This function does not perform periodic boundary correction
    or convert frame indices into physical time.
    """
    positions = _validate_positions(positions)

    # Displacement of each atom relative to its initial position.
    displacement = positions - positions[0:1]

    # Squared Euclidean displacement for each atom and frame.
    squared_displacement = np.sum(
        displacement * displacement,
        axis=2
    )

    # Average over all atoms.
    msd = np.mean(
        squared_displacement,
        axis=1
    )

    return msd


def calculate_time_averaged_msd(positions, max_lag=None):
    """Calculate MSD averaged over time origins and atoms.

    For a time lag k, the calculation is:

        MSD(k) = < |r_i(j+k) - r_i(j)|^2 >_(i,j)

    where the average is taken over all atoms and valid
    time origins.

    Parameters
    ----------
    positions : array-like
        Continuous, unwrapped atomic coordinates with shape
        (frames, atoms, 3).

    max_lag : int, optional
        Maximum time lag measured in saved trajectory frames.

        If None, the maximum possible lag (n_frames - 1)
        is used.

    Returns
    -------
    numpy.ndarray
        Time-origin-averaged MSD array with length max_lag + 1.

        Index zero corresponds to zero time lag and therefore
        has an MSD value of zero.

    Raises
    ------
    ValueError
        If max_lag is not a valid positive integer smaller
        than the total number of frames.

    Notes
    -----
    - The output is expressed in squared coordinate units.
    - The lag index represents saved trajectory frames,
      not physical simulation time.
    - Periodic boundary correction must be performed before
      passing wrapped trajectories to this function.
    - The calculation averages over all available time origins
      for each lag.
    """
    positions = _validate_positions(positions)

    n_frames = positions.shape[0]

    if max_lag is None:
        max_lag = n_frames - 1

    if (
        isinstance(max_lag, (bool, np.bool_))
        or not isinstance(max_lag, (int, np.integer))
    ):
        raise ValueError(
            "max_lag must be an integer."
        )

    if max_lag < 1 or max_lag >= n_frames:
        raise ValueError(
            "max_lag must be between 1 and frames - 1."
        )

    # Initialise the MSD array.
    # MSD at zero lag is always zero.
    msd = np.zeros(max_lag + 1, dtype=float)

    for lag in range(1, max_lag + 1):

        # Calculate displacements for all valid time origins.
        displacement = (
            positions[lag:] - positions[:-lag]
        )

        # Squared Euclidean displacement for every atom
        # and every available time origin.
        squared_displacement = np.sum(
            displacement * displacement,
            axis=2
        )

        # Average over both time origins and atoms.
        msd[lag] = np.mean(
            squared_displacement
        )

    return msd
