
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


def test_rdf_returns_bin_centres():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1],
        [3, 1, 1]
    ])

    radii, rdf = calculate_rdf(
        positions,
        box_lengths=[10, 10, 10],
        r_max=5,
        bins=5
    )

    expected_radii = np.array([0.5, 1.5, 2.5, 3.5, 4.5])

    np.testing.assert_allclose(radii, expected_radii)
    assert np.all(np.isfinite(rdf))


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
    expected_bin = np.argmin(np.abs(radii - 0.45))

    assert rdf[expected_bin] > 0


def test_rdf_counts_each_pair_once():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    radii, rdf = calculate_rdf(
        positions,
        box_lengths=[10, 10, 10],
        r_max=4,
        bins=40
    )

    # Exactly one unique pair should contribute.
    assert np.count_nonzero(rdf) == 1
    assert rdf[np.argmax(rdf)] > 0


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


def test_rdf_rejects_negative_box_length():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, -10, 10],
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


def test_rdf_rejects_zero_cutoff():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, 10, 10],
            r_max=0
        )


def test_rdf_rejects_invalid_bins():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, 10, 10],
            r_max=4,
            bins=0
        )


def test_rdf_rejects_non_integer_bins():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, 10, 10],
            r_max=4,
            bins=10.5
        )


def test_rdf_rejects_invalid_position_shape():
    positions = np.array([
        [1, 1],
        [2, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, 10, 10],
            r_max=4
        )


def test_rdf_rejects_non_finite_positions():
    positions = np.array([
        [1, 1, 1],
        [np.nan, 2, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, 10, 10],
            r_max=4
        )


def test_rdf_rejects_too_few_atoms():
    positions = np.array([
        [1, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, 10, 10],
            r_max=4
        )


def test_rdf_rejects_non_finite_box_lengths():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, np.inf, 10],
            r_max=4
        )


def test_rdf_rejects_non_finite_cutoff():
    positions = np.array([
        [1, 1, 1],
        [2, 1, 1]
    ])

    with pytest.raises(ValueError):
        calculate_rdf(
            positions,
            box_lengths=[10, 10, 10],
            r_max=np.inf
        )
