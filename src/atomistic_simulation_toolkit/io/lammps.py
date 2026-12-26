
"""Reader for basic LAMMPS custom dump files."""

import numpy as np


def read_lammps_dump(filename):
    """
    Read a LAMMPS custom dump containing atom IDs and coordinates.

    Supports coordinate columns:
    x, y, z
    xu, yu, zu
    xs, ys, zs
    xsu, ysu, zsu

    Returns
    -------
    list of dict
        Frame dictionaries containing timestep, box and positions.
    """
    frames = []

    with open(filename, "r", encoding="utf-8") as file:
        while True:
            line = file.readline()

            if not line:
                break

            if line.strip() != "ITEM: TIMESTEP":
                raise ValueError("Invalid LAMMPS dump format.")

            timestep = int(file.readline().strip())

            if file.readline().strip() != "ITEM: NUMBER OF ATOMS":
                raise ValueError("Missing atom count.")

            n_atoms = int(file.readline().strip())

            box_header = file.readline().strip()

            if not box_header.startswith("ITEM: BOX BOUNDS"):
                raise ValueError("Missing box bounds.")

            bounds = [
                [float(x) for x in file.readline().split()]
                for _ in range(3)
            ]

            if any(len(bound) != 2 for bound in bounds):
                raise ValueError(
                    "Only orthogonal box bounds are supported."
                )

            box = np.array([
                bound[1] - bound[0] for bound in bounds
            ])

            atom_header = file.readline().strip().split()[2:]

            if not atom_header or len(atom_header) < 4:
                raise ValueError("Invalid atom column header.")

            coordinate_options = [
                ("x", "y", "z"),
                ("xu", "yu", "zu"),
                ("xs", "ys", "zs"),
                ("xsu", "ysu", "zsu"),
            ]

            coordinate_columns = None

            for option in coordinate_options:
                if all(col in atom_header for col in option):
                    coordinate_columns = option
                    break

            if coordinate_columns is None:
                raise ValueError("No supported coordinate columns found.")

            indices = [atom_header.index(col) for col in coordinate_columns]
            id_index = atom_header.index("id") if "id" in atom_header else None

            atoms = []

            for _ in range(n_atoms):
                values = file.readline().split()

                if len(values) != len(atom_header):
                    raise ValueError("Invalid atom data row.")

                atoms.append([float(value) for value in values])

            atoms = np.asarray(atoms)

            positions = atoms[:, indices]

            if coordinate_columns in [
                ("xs", "ys", "zs"),
                ("xsu", "ysu", "zsu")
            ]:
                positions = positions * box

            if id_index is not None:
                order = np.argsort(atoms[:, id_index])
                positions = positions[order]

            frames.append({
                "timestep": timestep,
                "box": box,
                "positions": positions,
            })

    return frames
