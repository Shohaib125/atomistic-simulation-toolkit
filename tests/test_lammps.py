
import numpy as np
import pytest

from atomistic_simulation_toolkit.io.lammps import (
    read_lammps_dump
)


def create_dump(tmp_path, content):
    path = tmp_path / "test.dump"
    path.write_text(content, encoding="utf-8")
    return path


def test_read_basic_lammps_dump(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id type x y z
2 1 2.0 0.0 0.0
1 1 1.0 0.0 0.0
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    assert len(frames) == 1
    assert frames[0]["timestep"] == 0

    np.testing.assert_allclose(
        frames[0]["box"],
        [10, 10, 10]
    )

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[1, 0, 0], [2, 0, 0]]
    )


def test_read_multiple_frames(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z
1 1 2 3
ITEM: TIMESTEP
100
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z
1 2 3 4
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    assert len(frames) == 2
    assert frames[0]["timestep"] == 0
    assert frames[1]["timestep"] == 100

    np.testing.assert_allclose(
        frames[1]["positions"],
        [[2, 3, 4]]
    )


def test_scaled_coordinates_with_nonzero_box_origin(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
5 15
-10 10
20 50
ITEM: ATOMS id xs ys zs
1 0.5 0.5 0.5
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[10, 0, 35]]
    )

    np.testing.assert_allclose(
        frames[0]["box_bounds"],
        [[5, 15], [-10, 10], [20, 50]]
    )


def test_unwrapped_cartesian_coordinates(tmp_path):
    content = """ITEM: TIMESTEP
10
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id xu yu zu
1 12.5 -1.0 3.0
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[12.5, -1.0, 3.0]]
    )


def test_unwrapped_cartesian_coordinates_take_priority(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z xu yu zu
1 2 3 4 12 13 14
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[12, 13, 14]]
    )


def test_unwrapped_scaled_coordinates(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
5 15
-10 10
20 50
ITEM: ATOMS id xsu ysu zsu
1 1.5 -0.5 2.0
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[20, -20, 80]]
    )


def test_cartesian_image_flags_reconstruct_unwrapped_positions(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z ix iy iz
1 2.0 3.0 4.0 1 -1 2
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[12, -7, 24]]
    )


def test_scaled_image_flags_with_nonzero_box_origin(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
5 15
-10 10
20 50
ITEM: ATOMS id xs ys zs ix iy iz
1 0.25 0.5 0.75 1 -1 2
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[17.5, -20, 102.5]]
    )


def test_atom_ids_are_sorted(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
3
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z
30 3 0 0
10 1 0 0
20 2 0 0
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[1, 0, 0], [2, 0, 0], [3, 0, 0]]
    )


def test_invalid_dump_header(tmp_path):
    path = create_dump(
        tmp_path,
        "INVALID HEADER\n"
    )

    with pytest.raises(ValueError):
        read_lammps_dump(path)


def test_missing_file():
    with pytest.raises(FileNotFoundError):
        read_lammps_dump("nonexistent.dump")


def test_triclinic_box_is_rejected(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS xy xz yz pp pp pp
0 10 1
0 10 1
0 10 1
ITEM: ATOMS id x y z
1 1 2 3
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="Triclinic"):
        read_lammps_dump(path)


def test_invalid_atom_data_row(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z
1 1 2 3
2 4 5
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="Invalid atom data row"):
        read_lammps_dump(path)


def test_duplicate_atom_ids_rejected(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z
1 1 2 3
1 4 5 6
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="unique"):
        read_lammps_dump(path)


def test_non_integer_image_flags_rejected(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z ix iy iz
1 1 2 3 0.5 0 0
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="Image flags must be integers"):
        read_lammps_dump(path)


def test_non_finite_coordinates_rejected(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z
1 nan 2 3
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="non-finite"):
        read_lammps_dump(path)


def test_invalid_box_length_rejected(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
5 5
ITEM: ATOMS id x y z
1 1 2 3
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="Box lengths must be positive"):
        read_lammps_dump(path)


def test_non_integer_timestep_rejected(tmp_path):
    content = """ITEM: TIMESTEP
1.5
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z
1 1 2 3
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="Invalid timestep"):
        read_lammps_dump(path)


def test_non_integer_atom_id_rejected(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id x y z
1.5 1 2 3
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="Atom IDs must be unique integers"):
        read_lammps_dump(path)


def test_missing_coordinate_columns_rejected(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id type
1 1
"""

    path = create_dump(tmp_path, content)

    with pytest.raises(ValueError, match="No supported coordinate columns"):
        read_lammps_dump(path)
