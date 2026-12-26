
"""Radial Distribution Function (RDF) analysis.

Calculates the three-dimensional radial distribution function
for atomic configurations in an orthorhombic periodic box.

The implementation uses the minimum-image convention and
normalizes pair counts against an ideal homogeneous system.
"""

import numpy as np


def calculate_rdf(
    positions,
    box_lengths,
    r_max,
    bins=100
):
    """Calculate the radial distribution function for a 3D system.

    The RDF describes the relative probability of finding
    another atom at a distance r from a reference atom,
    compared with an ideal homogeneous system at the same
    number density.

    Parameters
    ----------
    positions : array-like
        Atomic coordinates with shape (atoms, 3).

        Coordinates must use consistent length units with
        box_lengths and r_max.

    box_lengths : array-like
        Orthorhombic simulation box lengths [Lx, Ly, Lz].

        All box lengths must be positive and finite.

    r_max : float
        Maximum radial distance included in the RDF.

        Must not exceed half the shortest box length.

    bins : int, optional
        Number of radial histogram bins.
        Default is 100.

    Returns
    -------
    tuple
        radii : numpy.ndarray
            Radial bin-centre coordinates.

        rdf : numpy.ndarray
            Normalized radial distribution function.

    Raises
    ------
    ValueError
        If coordinates, box dimensions, radial range,
        or histogram settings are invalid.

    Notes
    -----
    - Only three-dimensional systems are supported.
    - The simulation box must be orthorhombic.
    - Periodic distances are calculated using the
      minimum-image convention.
    - Each unique atom pair is counted once.
    - The normalization assumes a homogeneous reference
      density and a sufficiently large system.
    - The calculation does not perform finite-size,
      structure-factor, or statistical uncertainty corrections.
    """

    # --------------------------------------------------------
    # 1. Validate atomic coordinates
    # --------------------------------------------------------

    try:
        positions = np.asarray(
            positions,
            dtype=float
        )

    except (TypeError, ValueError) as exc:
        raise ValueError(
            "positions must contain numerical coordinates."
        ) from exc

    if positions.ndim != 2 or positions.shape[1] != 3:
        raise ValueError(
            "positions must have shape (atoms, 3)."
        )

    n_atoms = positions.shape[0]

    if n_atoms < 2:
        raise ValueError(
            "At least two atoms are required."
        )

    if not np.all(np.isfinite(positions)):
        raise ValueError(
            "Positions must contain only finite values."
        )

    # --------------------------------------------------------
    # 2. Validate simulation box
    # --------------------------------------------------------

    try:
        box = np.asarray(
            box_lengths,
            dtype=float
        )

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
            "box_lengths must contain three finite values."
        )

    if np.any(box <= 0):
        raise ValueError(
            "Box lengths must be positive."
        )

    # --------------------------------------------------------
    # 3. Validate radial range
    # --------------------------------------------------------

    if isinstance(r_max, (bool, np.bool_)):
        raise ValueError(
            "r_max must be a positive finite scalar."
        )

    try:
        r_max = np.asarray(
            r_max,
            dtype=float
        )

    except (TypeError, ValueError) as exc:
        raise ValueError(
            "r_max must be a positive finite scalar."
        ) from exc

    if r_max.ndim != 0:
        raise ValueError(
            "r_max must be a scalar."
        )

    r_max = float(r_max)

    if not np.isfinite(r_max) or r_max <= 0:
        raise ValueError(
            "r_max must be positive and finite."
        )

    # For an orthorhombic periodic box, spherical shells
    # remain fully contained within the minimum-image region
    # only up to half the shortest box dimension.

    if r_max > np.min(box) / 2.0:
        raise ValueError(
            "r_max cannot exceed half the shortest box length."
        )

    # --------------------------------------------------------
    # 4. Validate histogram settings
    # --------------------------------------------------------

    if (
        isinstance(bins, (bool, np.bool_))
        or not isinstance(bins, (int, np.integer))
        or bins < 1
    ):
        raise ValueError(
            "bins must be a positive integer."
        )

    # --------------------------------------------------------
    # 5. Calculate unique pair distances
    # --------------------------------------------------------

    pair_distances = []

    for i in range(n_atoms - 1):

        # Displacement from atom i to all subsequent atoms.
        delta = positions[i + 1:] - positions[i]

        # Apply the minimum-image convention.
        delta -= box * np.round(delta / box)

        # Calculate Euclidean pair distances.
        distances = np.linalg.norm(
            delta,
            axis=1
        )

        pair_distances.append(distances)

    distances = np.concatenate(pair_distances)

    # --------------------------------------------------------
    # 6. Construct radial histogram
    # --------------------------------------------------------

    edges = np.linspace(
        0.0,
        r_max,
        bins + 1
    )

    counts, _ = np.histogram(
        distances,
        bins=edges
    )

    radii = 0.5 * (
        edges[:-1] + edges[1:]
    )

    # --------------------------------------------------------
    # 7. Calculate spherical shell volumes
    # --------------------------------------------------------

    shell_volumes = (
        (4.0 * np.pi / 3.0)
        * (
            edges[1:]**3
            - edges[:-1]**3
        )
    )

    # --------------------------------------------------------
    # 8. Normalize RDF
    # --------------------------------------------------------

    volume = float(np.prod(box))

    # Number of unique atom pairs:
    # N * (N - 1) / 2
    #
    # Expected ideal-gas pair count in each spherical shell:
    #
    # N * (N - 1) / (2 * V) * shell_volume

    ideal_pairs = (
        n_atoms
        * (n_atoms - 1)
        * shell_volumes
        / (2.0 * volume)
    )

    rdf = counts.astype(float) / ideal_pairs

    return radii, rdf
