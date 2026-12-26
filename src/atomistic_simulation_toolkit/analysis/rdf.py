
"""Radial Distribution Function analysis."""

import numpy as np


def calculate_rdf(
    positions,
    box_lengths,
    r_max,
    bins=100
):
    """
    Calculate the radial distribution function for a 3D system.

    Parameters
    ----------
    positions : array-like
        Atomic coordinates with shape (atoms, 3).
    box_lengths : array-like
        Orthorhombic box lengths [Lx, Ly, Lz].
    r_max : float
        Maximum distance, in coordinate units.
    bins : int
        Number of radial histogram bins.

    Returns
    -------
    tuple
        Radius array and normalized RDF array.

    Notes
    -----
    Uses minimum-image periodic distances and assumes
    a homogeneous system with an orthorhombic box.
    """
    positions = np.asarray(positions, dtype=float)
    box = np.asarray(box_lengths, dtype=float)

    if positions.ndim != 2 or positions.shape[1] != 3:
        raise ValueError("positions must have shape (atoms, 3).")

    if len(positions) < 2:
        raise ValueError("At least two atoms are required.")

    if box.shape != (3,) or not np.all(np.isfinite(box)):
        raise ValueError("box_lengths must contain three finite values.")

    if np.any(box <= 0):
        raise ValueError("Box lengths must be positive.")

    if not np.all(np.isfinite(positions)):
        raise ValueError("Positions must be finite.")

    if not np.isfinite(r_max) or r_max <= 0:
        raise ValueError("r_max must be positive and finite.")

    if r_max > np.min(box) / 2:
        raise ValueError("r_max cannot exceed half the shortest box length.")

    if not isinstance(bins, (int, np.integer)) or bins < 1:
        raise ValueError("bins must be a positive integer.")

    n_atoms = len(positions)
    volume = np.prod(box)
    density = n_atoms / volume

    distances = []

    for i in range(n_atoms - 1):
        delta = positions[i + 1:] - positions[i]

        delta -= box * np.round(delta / box)

        pair_distances = np.linalg.norm(delta, axis=1)
        distances.extend(pair_distances)

    distances = np.asarray(distances)

    edges = np.linspace(0, r_max, bins + 1)
    counts, _ = np.histogram(distances, bins=edges)

    radii = 0.5 * (edges[:-1] + edges[1:])

    shell_volumes = (
        4.0 * np.pi / 3.0
        * (edges[1:]**3 - edges[:-1]**3)
    )

    ideal_pairs = (
    n_atoms * (n_atoms - 1) * shell_volumes
    / (2.0 * volume)
    )

    rdf = counts / ideal_pairs

    return radii, rdf
