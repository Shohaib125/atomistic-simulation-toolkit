
"""Calculate MSD and diffusion from a LAMMPS trajectory."""

from pathlib import Path

import numpy as np

from atomistic_simulation_toolkit.io import read_lammps_dump

from atomistic_simulation_toolkit.analysis import (
    calculate_time_averaged_msd,
    calculate_diffusion_coefficient,
)


def main():
    dump_file = Path("trajectory.dump")

    if not dump_file.exists():
        raise FileNotFoundError(
            "Place a LAMMPS trajectory named trajectory.dump "
            "in the project root."
        )

    frames = read_lammps_dump(dump_file)

    if len(frames) < 3:
        raise ValueError(
            "At least three trajectory frames are required."
        )

    positions = np.stack([
        frame["positions"] for frame in frames
    ])

    # Set this to the physical time between consecutive
    # saved frames, using your LAMMPS timestep and dump interval.
    time_step = 0.001

    msd = calculate_time_averaged_msd(positions)

    diffusion = calculate_diffusion_coefficient(
        msd,
        time_step=time_step,
        dimension=3,
        start=1,
    )

    print("Number of frames:", len(frames))
    print("Number of atoms:", positions.shape[1])
    print("Final MSD:", msd[-1])
    print("Estimated diffusion coefficient:", diffusion)


if __name__ == "__main__":
    main()
