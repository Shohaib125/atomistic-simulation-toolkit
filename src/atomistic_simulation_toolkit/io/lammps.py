
"""Reader for orthogonal LAMMPS custom dump trajectories."""

import numpy as np


def read_lammps_dump(filename):
    """
    Read an orthogonal LAMMPS custom dump file.

    Supported coordinate formats:
        x, y, z       Cartesian coordinates
        xu, yu, zu    Unwrapped Cartesian coordinates
        xs, ys, zs    Scaled coordinates
        xsu, ysu, zsu Unwrapped scaled coordinates

    Returns
    -------
    list of dict
        Each frame contains:
        - timestep: simulation timestep
        - box: box lengths [Lx, Ly, Lz]
        - box_bounds: [[xlo, xhi], [ylo, yhi], [zlo, zhi]]
        - positions: atomic coordinates sorted by atom ID if IDs exist

    Notes
    -----
    Only orthogonal simulation boxes are supported.
    Scaled coordinates are converted using the box origin.
    """
    frames = []

    coordinate_options = [
        ("x", "y", "z"),
        ("xu", "yu", "zu"),
        ("xs", "ys", "zs"),
        ("xsu", "ysu", "zsu"),
    ]

    with open(filename, "r", encoding="utf-8") as file:

        while True:
            line = file.readline()

            if not line:
                break

            if line.strip() != "ITEM: TIMESTEP":
                raise ValueError("Invalid LAMMPS dump: expected TIMESTEP.")

            timestep_line = file.readline()

            if not timestep_line:
                raise ValueError("Missing timestep value.")

            try:
                timestep = int(timestep_line.strip())
            except ValueError as exc:
                raise ValueError("Invalid timestep value.") from exc

            if file.readline().strip() != "ITEM: NUMBER OF ATOMS":
                raise ValueError("Missing NUMBER OF ATOMS section.")

            try:
                n_atoms = int(file.readline().strip())
            except ValueError as exc:
                raise ValueError("Invalid atom count.") from exc

            if n_atoms < 1:
                raise ValueError("Atom count must be positive.")

            box_header = file.readline().strip()

            if not box_header.startswith("ITEM: BOX BOUNDS"):
                raise ValueError("Missing BOX BOUNDS section.")

            if any(
                keyword in box_header.split()
                for keyword in ("xy", "xz", "yz")
            ):
                raise ValueError(
                    "Triclinic boxes are not supported."
                )

            bounds = []

            for _ in range(3):
                bound_line = file.readline()

                if not bound_line:
                    raise ValueError("Incomplete box bounds.")

                try:
                    values = [float(value) for value in bound_line.split()]
                except ValueError as exc:
                    raise ValueError("Invalid box bounds.") from exc

                if len(values) != 2:
                    raise ValueError(
                        "Only orthogonal two-value box bounds are supported."
                    )

                bounds.append(values)

            bounds = np.asarray(bounds, dtype=float)

            if not np.all(np.isfinite(bounds)):
                raise ValueError("Box bounds must be finite.")

            box_lengths = bounds[:, 1] - bounds[:, 0]

            if np.any(box_lengths <= 0):
                raise ValueError("Box lengths must be positive.")

            atom_header_line = file.readline().strip()

            if not atom_header_line.startswith("ITEM: ATOMS "):
                raise ValueError("Missing ATOMS section.")

            atom_columns = atom_header_line.split()[2:]

            coordinate_columns = None

            for option in coordinate_options:
                if all(column in atom_columns for column in option):
                    coordinate_columns = option
                    break

            if coordinate_columns is None:
                raise ValueError(
                    "No supported coordinate columns found."
                )

            coordinate_indices = [
                atom_columns.index(column)
                for column in coordinate_columns
            ]

            id_index = (
                atom_columns.index("id")
                if "id" in atom_columns
                else None
            )

            atom_rows = []

            for _ in range(n_atoms):
                row = file.readline()

                if not row:
                    raise ValueError("Incomplete atom data section.")

                values = row.split()

                if len(values) != len(atom_columns):
                    raise ValueError("Invalid atom data row.")

                try:
                    atom_rows.append([float(value) for value in values])
                except ValueError as exc:
                    raise ValueError("Non-numeric atom data.") from exc

            atom_data = np.asarray(atom_rows, dtype=float)

            if not np.all(np.isfinite(atom_data)):
                raise ValueError("Atom data must contain finite values.")

            positions = atom_data[:, coordinate_indices]

            # Scaled coordinates must be converted using both
            # the box lengths and the lower box boundaries.
            if coordinate_columns in (
                ("xs", "ys", "zs"),
                ("xsu", "ysu", "zsu"),
            ):
                positions = bounds[:, 0] + positions * box_lengths

            if id_index is not None:
                atom_ids = atom_data[:, id_index]

                if (
                    np.any(atom_ids != np.floor(atom_ids))
                    or len(np.unique(atom_ids)) != n_atoms
                ):
                    raise ValueError(
                        "Atom IDs must be unique integers."
                    )

                order = np.argsort(atom_ids)
                positions = positions[order]

            frames.append({
                "timestep": timestep,
                "box": box_lengths.copy(),
                "box_bounds": bounds.copy(),
                "positions": positions.copy(),
            })

    return frames
