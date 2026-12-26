# Atomistic Simulation Toolkit

**An open-source Python toolkit for atomistic simulation analysis and computational materials science.**

[![Python Tests](https://github.com/Shohaib125/atomistic-simulation-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/Shohaib125/atomistic-simulation-toolkit/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## Overview

Atomistic Simulation Toolkit is an open-source Python project designed to provide practical and reusable tools for analysing atomistic simulations and investigating materials properties.

The project aims to connect the physical principles of computational materials science with reproducible scientific programming workflows.

It is intended for students, researchers and computational materials scientists working with molecular dynamics simulations, atomistic modelling and materials analysis.

## Current Features

### 1. Mean Squared Displacement (MSD)

- Initial-frame MSD calculation.
- Time-origin-averaged MSD calculation.
- Support for multi-atom trajectories.
- Input validation and numerical array processing.

### 2. Diffusion Analysis

- Estimation of diffusion coefficients from MSD data.
- Linear regression of the MSD-time relationship.
- Support for one-, two- and three-dimensional systems.

### 3. Radial Distribution Function (RDF)

- Calculation of the radial distribution function for three-dimensional atomic configurations.
- Minimum-image distance calculation.
- Orthorhombic periodic simulation box support.
- Configurable radial histogram bins.

### 4. LAMMPS Integration

- Basic LAMMPS custom dump-file reader.
- Extraction of atomic coordinates and simulation timesteps.
- Support for multiple trajectory frames.
- Support for common Cartesian and scaled coordinate formats.

### LAMMPS trajectory analysis example

A demonstration script is available at:

`examples/lammps_msd.py`

The example reads an unwrapped LAMMPS trajectory,
calculates time-origin-averaged MSD and estimates
the diffusion coefficient.

The physical time interval between saved frames
must be configured according to the simulation settings.


## Periodic Boundary Conditions

The toolkit includes a trajectory unwrapping utility
for reconstructing continuous atomic trajectories from
wrapped coordinates.

Example:

```python
from atomistic_simulation_toolkit.io import unwrap_positions

unwrapped = unwrap_positions(
    positions,
    box_lengths=[10, 10, 10]
)
```

The implementation uses the minimum-image convention
and currently assumes a fixed orthorhombic simulation box.

The displacement between consecutive saved frames must
be sufficiently small to reconstruct the correct trajectory.
For highly mobile atoms or infrequent trajectory output,
unwrapping from wrapped coordinates may become ambiguous.

## Project Structure

```text
atomistic-simulation-toolkit/
│
├── src/
│   └── atomistic_simulation_toolkit/
│       ├── __init__.py
│       ├── analysis/
│       │   ├── __init__.py
│       │   ├── msd.py
│       │   ├── diffusion.py
│       │   └── rdf.py
│       │
│       └── io/
│           ├── __init__.py
│           └── lammps.py
│
├── tests/
│   ├── test_msd.py
│   ├── test_diffusion.py
│   ├── test_rdf.py
│   └── test_lammps.py
│
├── examples/
│   └── msd_demo.py
│
├── docs/
│   └── usage.md
│
├── .github/
│   └── workflows/
│       └── tests.yml
│
├── CITATION.cff
├── CONTRIBUTING.md
├── CODE_OF_CONDUCT.md
├── CHANGELOG.md
├── LICENSE
├── README.md
└── pyproject.toml
```

## Installation

Clone the repository:

```bash
git clone https://github.com/Shohaib125/atomistic-simulation-toolkit.git

cd atomistic-simulation-toolkit
```

Install the package in editable mode:

```bash
pip install -e ".[dev]"
```

