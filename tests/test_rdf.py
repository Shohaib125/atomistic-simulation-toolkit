
import numpy as np
import pytest

from atomistic_simulation_toolkit.analysis.rdf import calculate_rdf


def test_rdf_output_shape():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1],
        [1, 2, 1],
        [2, 2, 1]
    ])

    radii, rdf = calculate_rdf(
        positions,
        box_lengths=[10, 10, 10],
        r_max=4,
        bins=20
    )

    assert len(radii) == 20
    assert len(rdf) == 20


def test_rdf_invalid_box():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[0, 10, 10],
            r_max=4
        )


def test_rdf_invalid_cutoff():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, 10, 10],
            r_max=6
        )


def test_rdf_periodic_boundary_distance():
    positions = np.array([
        [0.2, 5.0, 5.0],
        [9.75, 5.0, 5.0]
    ])

    radii, rdf = calculate_rdf(
        positions,
        box_lengths=[10, 10, 10],
        r_max=4,
        bins=40
    )

    # Minimum-image distance is approximately 0.45,
    # rather than the direct distance of 9.55.
    expected_bin = np.argmin(
        np.abs(radii - 0.45)
    )

    assert rdf[expected_bin] > 0
