
"""Demonstrate periodic boundary trajectory unwrapping."""

import numpy as np

from atomistic_simulation_toolkit.io import unwrap_positions
from atomistic_simulation_toolkit.analysis import calculate_msd


def main():
    # Example wrapped trajectory of one atom.
    positions = np.array([
        [[9.8, 5.0, 5.0]],
        [[0.2, 5.0, 5.0]],
        [[0.6, 5.0, 5.0]],
        [[1.0, 5.0, 5.0]],
    ])

    box_lengths = [10, 10, 10]

    unwrapped = unwrap_positions(
        positions,
        box_lengths
    )

    msd = calculate_msd(unwrapped)

    print("Wrapped positions:")
    print(positions[:, 0, :])

    print("\nUnwrapped positions:")
    print(unwrapped[:, 0, :])

    print("\nMSD:")
    print(msd)


if __name__ == "__main__":
    main()
