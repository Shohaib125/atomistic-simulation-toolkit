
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
        frames[0]["box"], [10, 10, 10]
    )

    # Coordinates should be sorted by atom ID.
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
    assert frames[1]["timestep"] == 100

    np.testing.assert_allclose(
        frames[1]["positions"],
        [[2, 3, 4]]
    )


def test_read_scaled_coordinates(tmp_path):
    content = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 10
0 20
0 30
ITEM: ATOMS id xs ys zs
1 0.5 0.5 0.5
"""

    path = create_dump(tmp_path, content)
    frames = read_lammps_dump(path)

    np.testing.assert_allclose(
        frames[0]["positions"],
        [[5, 10, 15]]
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
