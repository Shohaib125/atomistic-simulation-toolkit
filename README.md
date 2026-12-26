# Atomistic Simulation Toolkit

**An open-source Python toolkit for atomistic simulation analysis and computational materials science.**

[![Python Tests](https://github.com/Shohaib125/atomistic-simulation-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/Shohaib125/atomistic-simulation-toolkit/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## Overview

Atomistic Simulation Toolkit is an open-source Python project providing reusable tools for analysing atomistic simulations and investigating materials properties.

The project aims to bridge the physical principles of computational materials science with reproducible scientific programming workflows.

It is intended for students, researchers, and computational materials scientists working with molecular dynamics simulations, atomistic modelling, and materials analysis.

## Current Features

### 1. Mean Squared Displacement (MSD)

- Initial-frame MSD calculation.
- Time-origin-averaged MSD calculation.
- Support for multi-atom trajectories.
- Input validation and numerical array processing.

### 2. Diffusion Analysis

- Estimation of diffusion coefficients using the Einstein relation.
- Linear regression of the MSD–time relationship.
- Support for one-, two-, and three-dimensional systems.

### 3. Radial Distribution Function (RDF)

- Calculation of the radial distribution function for three-dimensional atomic configurations.
- Minimum-image distance calculation.
- Orthorhombic periodic simulation box support.
- Configurable radial histogram bins.

### 4. LAMMPS Integration

- LAMMPS custom dump-file reader.
- Extraction of atomic coordinates and simulation timesteps.
- Support for multiple trajectory frames.
- Support for common Cartesian and scaled coordinate formats.

### 5. Periodic Boundary Conditions

- Trajectory unwrapping from wrapped atomic coordinates.
- Minimum-image displacement handling.
- Support for fixed orthorhombic simulation boxes.
- Utilities for reconstructing continuous atomic trajectories.

**Current limitation:** Unwrapping based on consecutive wrapped frames assumes that atomic displacements between saved frames are sufficiently small to identify the correct periodic image. Highly mobile atoms or infrequent trajectory output can make this reconstruction ambiguous.

The current implementation does not claim general support for triclinic or time-dependent simulation boxes.

## Installation

### Requirements

- Python 3.9 or newer.
- NumPy 1.23 or newer.

### Install from GitHub

Clone the repository:

```bash
git clone https://github.com/Shohaib125/atomistic-simulation-toolkit.git

cd atomistic-simulation-toolkit
```

Install the package in editable mode:

```bash
pip install -e .
```

For development, including testing and plotting dependencies:

```bash
pip install -e ".[dev]"
```

The development dependencies include:

- pytest
- matplotlib

## Usage

### Periodic Boundary Trajectory Unwrapping

The toolkit provides a utility for reconstructing continuous trajectories from wrapped atomic coordinates.

```python
from atomistic_simulation_toolkit.io import unwrap_positions

unwrapped = unwrap_positions(
    positions,
    box_lengths=[10, 10, 10]
)
```

Here:

- `positions` represents the wrapped atomic trajectory.
- `box_lengths` specifies the orthorhombic simulation box dimensions.
- Input coordinates and box lengths must use consistent units.

The unwrapping procedure uses the minimum-image convention to reconstruct continuous atomic displacements.

### LAMMPS Trajectory Analysis

An example workflow is provided in:

`examples/lammps_msd.py`

The example demonstrates processing LAMMPS trajectory data to calculate time-origin-averaged MSD and estimate diffusion coefficients.

The physical time interval between saved trajectory frames must be determined from the simulation timestep and trajectory output frequency.

### Additional Examples

The `examples/` directory contains demonstrations covering:

- `msd_demo.py` — Mean Squared Displacement analysis.
- `lammps_msd.py` — LAMMPS trajectory analysis and diffusion estimation.
- `pbc_unwrapping_demo.py` — Periodic boundary trajectory unwrapping.

## Scientific Background

### Mean Squared Displacement

The mean squared displacement characterises the average squared displacement of atoms over a given time interval.

\[
MSD(t)=\left\langle|\mathbf r_i(t)-\mathbf r_i(0)|^2\right\rangle
\]

### Diffusion Coefficient

The Einstein relation connects the long-time linear regime of MSD with the diffusion coefficient:

\[
D=\frac{1}{2d}\frac{d}{dt}MSD(t)
\]

where:

- \(D\) is the diffusion coefficient.
- \(d\) is the dimensionality of the system.
- \(t\) is the physical simulation time.

### Radial Distribution Function

The radial distribution function, \(g(r)\), describes the relative probability of finding another particle at a distance \(r\) from a reference particle compared with an ideal uniform distribution at the same density.

It provides information about local atomic structure, coordination, and spatial ordering.

## Project Structure

```text
atomistic-simulation-toolkit/
│
├── .github/
│   └── workflows/
│       └── tests.yml
│
├── docs/
│   └── usage.md
│
├── examples/
│   ├── lammps_msd.py
│   ├── msd_demo.py
│   └── pbc_unwrapping_demo.py
│
├── src/
│   └── atomistic_simulation_toolkit/
│       ├── analysis/
│       │   ├── __init__.py
│       │   ├── diffusion.py
│       │   ├── msd.py
│       │   └── rdf.py
│       │
│       ├── io/
│       │   ├── __init__.py
│       │   ├── lammps.py
│       │   └── trajectory.py
│       │
│       └── __init__.py
│
├── tests/
│   ├── test_diffusion.py
│   ├── test_lammps.py
│   ├── test_msd.py
│   ├── test_rdf.py
│   └── test_trajectory.py
│
├── .gitignore
├── CHANGELOG.md
├── CITATION.cff
├── CODE_OF_CONDUCT.md
├── CONTRIBUTING.md
├── LICENSE
├── README.md
└── pyproject.toml
```

## Testing

The project uses pytest for automated testing.

Run the test suite from the repository root:

```bash
pytest
```

Automated testing is also configured through GitHub Actions.

The test suite includes checks for the implemented analysis methods, LAMMPS trajectory processing, and periodic boundary handling.

## Limitations and Future Development

Atomistic Simulation Toolkit is under active development.

Planned development areas include:

- Expanded trajectory format support.
- Improved periodic boundary handling.
- Additional structural and dynamical analysis methods.
- More comprehensive scientific validation and benchmarking.
- Improved documentation and reproducible simulation examples.
- Expanded automated testing and continuous integration.

The long-term objective is to develop a modular and reliable toolkit connecting physical materials science principles with practical computational workflows.

## Contributing

Contributions, suggestions, bug reports, and feature requests are welcome.

Please read [CONTRIBUTING.md](CONTRIBUTING.md) and follow the project's [Code of Conduct](CODE_OF_CONDUCT.md) before participating.

## Citation

If you use this project in academic work, please refer to [CITATION.cff](CITATION.cff) for citation information.

## License

This project is distributed under the MIT License. See the [LICENSE](LICENSE) file for details.
