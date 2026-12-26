
"""Diffusion coefficient analysis.

Estimates diffusion coefficients from the linear region of
Mean Squared Displacement (MSD) data using the Einstein relation.

The resulting diffusion coefficient is expressed in
position_unit**2 / time_unit.
"""

import numpy as np


def calculate_diffusion_coefficient(
    msd,
    time_step,
    dimension=3,
    start=1,
    end=None
):
    """Calculate the diffusion coefficient from MSD data.

    The diffusion coefficient is estimated by fitting a straight
    line to the selected MSD-time interval.

    Einstein relation:

        D = slope(MSD) / (2 * dimension)

    Parameters
    ----------
    msd : array-like
        One-dimensional MSD values.

        The values must be expressed in squared position units.

    time_step : float
        Physical time interval between consecutive saved
        trajectory frames.

        This is not necessarily the timestep used by the
        molecular dynamics integrator.

    dimension : int, optional
        Number of spatial dimensions.

        Supported values are 1, 2, and 3.
        Default is 3.

    start : int, optional
        First MSD index included in the linear fit.
        Default is 1.

    end : int, optional
        Last MSD index boundary (exclusive).

        If None, the end of the MSD array is used.

    Returns
    -------
    float
        Estimated diffusion coefficient in
        position_unit**2 / time_unit.

    Raises
    ------
    ValueError
        If MSD data, time interval, dimensionality, or fitting
        boundaries are invalid.

    Notes
    -----
    - Linear regression is performed using numpy.polyfit.
    - The selected fitting interval should represent the
      physically appropriate long-time linear regime.
    - The MSD must be calculated from continuous, unwrapped
      trajectories when periodic boundary conditions are used.
    - The function does not perform unit conversion.
    """

    # --------------------------------------------------------
    # 1. Validate MSD input
    # --------------------------------------------------------

    try:
        msd = np.asarray(msd, dtype=float)

    except (TypeError, ValueError) as exc:
        raise ValueError(
            "MSD must contain numerical values."
        ) from exc

    if msd.ndim != 1 or len(msd) < 3:
        raise ValueError(
            "MSD must be a 1D array with at least 3 values."
        )

    if not np.all(np.isfinite(msd)):
        raise ValueError(
            "MSD must contain finite values."
        )

    # --------------------------------------------------------
    # 2. Validate physical time interval
    # --------------------------------------------------------

    if isinstance(time_step, (bool, np.bool_)):
        raise ValueError(
            "time_step must be a positive finite scalar."
        )

    try:
        time_step = np.asarray(
            time_step,
            dtype=float
        )

    except (TypeError, ValueError) as exc:
        raise ValueError(
            "time_step must be a positive finite scalar."
        ) from exc

    if time_step.ndim != 0:
        raise ValueError(
            "time_step must be a scalar."
        )

    time_step = float(time_step)

    if not np.isfinite(time_step) or time_step <= 0:
        raise ValueError(
            "time_step must be positive and finite."
        )

    # --------------------------------------------------------
    # 3. Validate dimensionality
    # --------------------------------------------------------

    if (
        isinstance(dimension, (bool, np.bool_))
        or not isinstance(dimension, (int, np.integer))
        or dimension not in (1, 2, 3)
    ):
        raise ValueError(
            "dimension must be 1, 2, or 3."
        )

    # --------------------------------------------------------
    # 4. Validate fitting boundaries
    # --------------------------------------------------------

    if (
        isinstance(start, (bool, np.bool_))
        or not isinstance(start, (int, np.integer))
        or start < 0
    ):
        raise ValueError(
            "start must be a non-negative integer."
        )

    if end is None:
        end = len(msd)

    elif (
        isinstance(end, (bool, np.bool_))
        or not isinstance(end, (int, np.integer))
    ):
        raise ValueError(
            "end must be an integer."
        )

    if end > len(msd):
        raise ValueError(
            "end cannot exceed the number of MSD values."
        )

    if start >= len(msd):
        raise ValueError(
            "start must be smaller than the number of MSD values."
        )

    if end - start < 2:
        raise ValueError(
            "At least two fitting points are required."
        )

    # --------------------------------------------------------
    # 5. Construct physical time array
    # --------------------------------------------------------

    # Time is measured relative to the beginning of the
    # selected fitting interval.
    #
    # Shifting the time origin does not change the fitted slope.

    time = (
        np.arange(start, end, dtype=float) - start
    ) * time_step

    selected_msd = msd[start:end]

    # --------------------------------------------------------
    # 6. Perform linear regression
    # --------------------------------------------------------

    slope, intercept = np.polyfit(
        time,
        selected_msd,
        1
    )

    # --------------------------------------------------------
    # 7. Calculate diffusion coefficient
    # --------------------------------------------------------

    diffusion_coefficient = slope / (2 * dimension)

    return float(diffusion_coefficient)
