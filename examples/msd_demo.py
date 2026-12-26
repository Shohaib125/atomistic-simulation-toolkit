
"""Demonstration of MSD calculation."""

import numpy as np

from atomistic_simulation_toolkit.analysis.msd import calculate_msd


# Example trajectory: 2 atoms over 5 frames
positions = np.array([
    [[0, 0, 0], [0, 0, 0]],
    [[1, 0, 0], [0, 1, 0]],
    [[2, 0, 0], [0, 2, 0]],
    [[3, 0, 0], [0, 3, 0]],
    [[4, 0, 0], [0, 4, 0]]
], dtype=float)

msd = calculate_msd(positions)

print("Frame\tMSD")
for frame, value in enumerate(msd):
    print(f"{frame}\t{value:.4f}")
