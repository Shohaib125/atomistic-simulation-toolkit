
"""
Atomistic Simulation Toolkit.

Python tools for atomistic simulation analysis
and computational materials science.
"""

from .analysis import (
    calculate_msd,
    calculate_time_averaged_msd,
    calculate_diffusion_coefficient,
    calculate_rdf,
)

from .io import (
    read_lammps_dump,
    unwrap_positions,
)

__version__ = "0.1.0"

__all__ = [
    "__version__",
    "calculate_msd",
    "calculate_time_averaged_msd",
    "calculate_diffusion_coefficient",
    "calculate_rdf",
    "read_lammps_dump",
    "unwrap_positions",
]
