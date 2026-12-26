
"""Reader for orthogonal LAMMPS custom dump trajectories.

Supported coordinate formats:
    xu, yu, zu       Unwrapped Cartesian coordinates
    xsu, ysu, zsu    Unwrapped scaled coordinates
    x, y, z          Wrapped Cartesian coordinates
    xs, ys, zs       Wrapped scaled coordinates

When unwrapped coordinates are unavailable, image flags (ix, iy, iz)
are used to reconstruct continuous coordinates when available.

Only orthogonal simulation boxes are supported.
"""

import numpy as np


def read_lammps_dump(filename):
    """Read an orthogonal LAMMPS custom dump trajectory.

    Parameters
    ----------
    filename : str or path-like
        Path to the LAMMPS custom dump file.

    Returns
    -------
    list of dict
        Each frame contains:

        - timestep: simulation timestep (integer)
        - box: box lengths [Lx, Ly, Lz]
        - box_bounds: [[xlo, xhi], [ylo, yhi], [zlo, zhi]]
        - positions: atomic coordinates, sorted by atom ID if IDs exist

        Unwrapped coordinates are preferred when available.
        Otherwise, image flags are used to reconstruct unwrapped
        coordinates when available.

    Notes
    -----
    - Only orthogonal simulation boxes are supported.
    - Scaled coordinates are converted using the box origin and lengths.
    - Image flags are interpreted as integer periodic image counts.
    - Wrapped-coordinate reconstruction assumes the supplied image flags
      correspond to the same coordinate representation.
    """

    frames = []

    unwrapped_cartesian = ("xu", "yu", "zu")
    unwrapped_scaled = ("xsu", "ysu", "zsu")
    wrapped_cartesian = ("x", "y", "z")
    wrapped_scaled = ("xs", "ys", "zs")
    image_columns = ("ix", "iy", "iz")

    def read_required_line(file, message):
        line = file.readline()

        if not line:
            raise ValueError(message)

        return line.strip()

    def parse_integer(value, message):
        try:
            number = float(value)
        except (ValueError, TypeError) as exc:
            raise ValueError(message) from exc

        if not np.isfinite(number) or number != np.floor(number):
            raise ValueError(message)

        return int(number)

    def parse_float(value, message):
        try:
            number = float(value)
        except (ValueError, TypeError) as exc:
            raise ValueError(message) from exc

        if not np.isfinite(number):
            raise ValueError(message)

        return number

    with open(filename, "r", encoding="utf-8") as file:

        while True:

            line = file.readline()

            if not line:
                break

            # Allow blank lines between trajectory frames.
            if not line.strip():
                continue

            if line.strip() != "ITEM: TIMESTEP":
                raise ValueError(
                    "Invalid LAMMPS dump: expected TIMESTEP."
                )

            timestep = parse_integer(
                read_required_line(file, "Missing timestep value."),
                "Invalid timestep value."
            )

            number_header = read_required_line(
                file,
                "Missing NUMBER OF ATOMS section."
            )

            if number_header != "ITEM: NUMBER OF ATOMS":
                raise ValueError(
                    "Missing NUMBER OF ATOMS section."
                )

            n_atoms = parse_integer(
                read_required_line(file, "Missing atom count."),
                "Invalid atom count."
            )

            if n_atoms < 1:
                raise ValueError("Atom count must be positive.")

            box_header = read_required_line(
                file,
                "Missing BOX BOUNDS section."
            )

            if not box_header.startswith("ITEM: BOX BOUNDS"):
                raise ValueError("Missing BOX BOUNDS section.")

            box_header_columns = box_header.split()[3:]

            if any(
                keyword in box_header_columns
                for keyword in ("xy", "xz", "yz", "abc", "origin")
            ):
                raise ValueError(
                    "Triclinic and general triclinic boxes "
                    "are not supported."
                )

            bounds = []

            for _ in range(3):

                bound_line = file.readline()

                if not bound_line:
                    raise ValueError("Incomplete box bounds.")

                try:
                    values = [
                        float(value)
                        for value in bound_line.split()
                    ]
                except ValueError as exc:
                    raise ValueError(
                        "Invalid box bounds."
                    ) from exc

                if len(values) != 2:
                    raise ValueError(
                        "Only orthogonal two-value box bounds "
                        "are supported."
                    )

                bounds.append(values)

            bounds = np.asarray(bounds, dtype=float)

            if not np.all(np.isfinite(bounds)):
                raise ValueError("Box bounds must be finite.")

            box_lengths = bounds[:, 1] - bounds[:, 0]

            if np.any(box_lengths <= 0):
                raise ValueError("Box lengths must be positive.")

            atom_header = read_required_line(
                file,
                "Missing ATOMS section."
            )

            if not atom_header.startswith("ITEM: ATOMS "):
                raise ValueError("Missing ATOMS section.")

            atom_columns = atom_header.split()[2:]

            if not atom_columns:
                raise ValueError("No atom columns found.")

            if len(set(atom_columns)) != len(atom_columns):
                raise ValueError("Duplicate atom column names found.")

            column_indices = {
                name: index
                for index, name in enumerate(atom_columns)
            }

            # Prefer explicitly unwrapped coordinates.
            if all(
                column in column_indices
                for column in unwrapped_cartesian
            ):
                coordinate_columns = unwrapped_cartesian
                coordinate_mode = "unwrapped_cartesian"

            elif all(
                column in column_indices
                for column in unwrapped_scaled
            ):
                coordinate_columns = unwrapped_scaled
                coordinate_mode = "unwrapped_scaled"

            elif all(
                column in column_indices
                for column in wrapped_cartesian
            ):
                coordinate_columns = wrapped_cartesian

                if all(
                    column in column_indices
                    for column in image_columns
                ):
                    coordinate_mode = "cartesian_with_images"
                else:
                    coordinate_mode = "wrapped_cartesian"

            elif all(
                column in column_indices
                for column in wrapped_scaled
            ):
                coordinate_columns = wrapped_scaled

                if all(
                    column in column_indices
                    for column in image_columns
                ):
                    coordinate_mode = "scaled_with_images"
                else:
                    coordinate_mode = "wrapped_scaled"

            else:
                raise ValueError(
                    "No supported coordinate columns found."
                )

            coordinate_indices = [
                column_indices[column]
                for column in coordinate_columns
            ]

            id_index = column_indices.get("id")

            image_indices = None

            if coordinate_mode in (
                "cartesian_with_images",
                "scaled_with_images"
            ):
                image_indices = [
                    column_indices[column]
                    for column in image_columns
                ]

            atom_ids = []
            positions = []
            image_flags = []

            for _ in range(n_atoms):

                row = file.readline()

                if not row:
                    raise ValueError(
                        "Incomplete atom data section."
                    )

                values = row.split()

                if len(values) != len(atom_columns):
                    raise ValueError(
                        "Invalid atom data row: "
                        "column count does not match ATOMS header."
                    )

                coordinates = [
                    parse_float(
                        values[index],
                        "Invalid or non-finite atomic coordinates."
                    )
                    for index in coordinate_indices
                ]

                positions.append(coordinates)

                if id_index is not None:

                    atom_id = parse_integer(
                        values[id_index],
                        "Atom IDs must be unique integers."
                    )

                    atom_ids.append(atom_id)

                if image_indices is not None:

                    flags = [
                        parse_integer(
                            values[index],
                            "Image flags must be integers."
                        )
                        for index in image_indices
                    ]

                    image_flags.append(flags)

            positions = np.asarray(positions, dtype=float)

            if image_indices is not None:
                image_flags = np.asarray(
                    image_flags,
                    dtype=float
                )

            # Convert scaled coordinates to Cartesian coordinates.
            if coordinate_mode in (
                "unwrapped_scaled",
                "wrapped_scaled",
                "scaled_with_images"
            ):

                positions = (
                    bounds[:, 0]
                    + positions * box_lengths
                )

            # Reconstruct continuous coordinates using image flags.
            if coordinate_mode in (
                "cartesian_with_images",
                "scaled_with_images"
            ):

                positions = (
                    positions
                    + image_flags * box_lengths
                )

            # Sort coordinates according to atom ID.
            if id_index is not None:

                atom_ids = np.asarray(atom_ids, dtype=np.int64)

                if len(np.unique(atom_ids)) != n_atoms:
                    raise ValueError(
                        "Atom IDs must be unique."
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
