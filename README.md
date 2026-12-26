# Atomistic Simulation Toolkit

**An open-source Python toolkit for atomistic simulation analysis and computational materials science.**

[![Python Tests](https://github.com/Shohaib125/atomistic-simulation-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/Shohaib125/atomistic-simulation-toolkit/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## Overview

Atomistic Simulation Toolkit is an open-source Python project providing reusable computational tools for analysing atomistic simulations and investigating materials properties.

The project connects fundamental concepts in computational materials science with practical scientific programming workflows. It focuses on developing modular, validated, and reproducible tools for processing molecular dynamics trajectories and extracting structural and dynamical information.

The toolkit is intended for students, researchers, and computational materials scientists working with molecular dynamics, atomistic modelling, and materials analysis.

## Current Features

### 1. Mean Squared Displacement (MSD)

- Initial-frame MSD calculation.
- Time-origin-averaged MSD calculation.
- Support for multi-atom trajectories.
- Numerical input validation and array processing.

### 2. Diffusion Analysis

- Estimation of diffusion coefficients using the Einstein relation.
- Linear regression of the MSD–time relationship.
- Support for one-, two-, and three-dimensional systems.
- Configurable fitting intervals.

### 3. Radial Distribution Function (RDF)

- Calculation of the three-dimensional radial distribution function.
- Minimum-image distance calculation.
- Orthorhombic periodic simulation box support.
- Configurable radial histogram bins.
- Normalisation using the ideal-gas reference pair count.

### 4. LAMMPS Integration

- LAMMPS custom dump-file reader.
- Extraction of atomic coordinates and simulation timesteps.
- Support for multiple trajectory frames.
- Support for common Cartesian and scaled coordinate formats.
- Handling of unwrapped coordinates and periodic image flags where supported by the dump format.

### 5. Periodic Boundary Conditions

- Trajectory unwrapping from wrapped atomic coordinates.
- Minimum-image displacement handling.
- Support for fixed orthorhombic simulation boxes.
- Reconstruction of continuous atomic trajectories from consecutive saved frames.

**Important limitation:** Unwrapping based on consecutive wrapped frames assumes that atomic displacements between saved frames are smaller than half the box length in every coordinate direction. Otherwise, the correct periodic image cannot be uniquely identified.

The current implementation does not provide general support for triclinic or time-dependent simulation boxes.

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
python -m pip install -e .
```

For development, including testing and plotting dependencies:

```bash
python -m pip install -e ".[dev]"
```

Development dependencies include:

- pytest
- matplotlib

## Quick Start

The toolkit exposes its main analysis and I/O functions directly through the top-level package.

```python
from atomistic_simulation_toolkit import (
    calculate_msd,
    calculate_time_averaged_msd,
    calculate_diffusion_coefficient,
    calculate_rdf,
    read_lammps_dump,
    unwrap_positions,
)
```

Individual functions can also be imported from their respective subpackages.

## Usage Examples

### Periodic Boundary Trajectory Unwrapping

The toolkit provides a utility for reconstructing continuous trajectories from wrapped atomic coordinates.

```python
from atomistic_simulation_toolkit import unwrap_positions

unwrapped = unwrap_positions(
    positions,
    box_lengths=[10, 10, 10]
)
```

Here:

- `positions` represents the wrapped atomic trajectory with shape `(frames, atoms, 3)`.
- `box_lengths` specifies the orthorhombic simulation box dimensions.
- Input coordinates and box lengths must use consistent units.

The unwrapping procedure applies the minimum-image convention to consecutive-frame displacements and accumulates the corrected displacements over time.

### LAMMPS Trajectory Analysis

An example workflow is provided in:

`examples/lammps_msd.py`

The example demonstrates processing LAMMPS trajectory data to calculate time-origin-averaged MSD and estimate diffusion coefficients.

The physical time interval between saved trajectory frames must be determined from the molecular dynamics integration timestep and the trajectory output frequency.

### Additional Examples

The `examples/` directory contains demonstrations covering:

- `msd_demo.py` — Mean Squared Displacement analysis.
- `lammps_msd.py` — LAMMPS trajectory analysis and diffusion estimation.
- `pbc_unwrapping_demo.py` — Periodic boundary trajectory unwrapping.

## Scientific Background

### Mean Squared Displacement

The mean squared displacement characterises the average squared displacement of atoms over a given time interval.

For an ensemble of \(N\) atoms, the initial-frame MSD can be expressed as:

\[
MSD(t)=\frac{1}{N}\sum_{i=1}^{N}
\left|\mathbf r_i(t)-\mathbf r_i(0)\right|^2
\]

where:

- \(N\) is the number of atoms.
- \(\mathbf r_i(t)\) is the position of atom \(i\) at time \(t\).
- \(\mathbf r_i(0)\) is its initial position.

Time-origin averaging can additionally improve statistical sampling by evaluating displacements over multiple available time origins.

### Diffusion Coefficient

The Einstein relation connects the long-time linear regime of MSD with the diffusion coefficient:

\[
D=\frac{1}{2d}\frac{d}{dt}MSD(t)
\]

where:

- \(D\) is the diffusion coefficient.
- \(d\) is the spatial dimensionality.
- \(t\) is the physical simulation time.

In practical calculations, the derivative is estimated through linear regression over a selected MSD–time interval.

Selecting an appropriate fitting interval is important because short-time ballistic motion and other transient regimes may not represent long-time diffusive behaviour.

### Radial Distribution Function

The radial distribution function, \(g(r)\), describes the relative probability of finding another particle at a distance \(r\) from a reference particle compared with an ideal uniform distribution at the same density.

It provides information about:

- Local atomic structure.
- Coordination environments.
- Short-range and medium-range ordering.
- Characteristic interatomic distances.

The current implementation calculates the RDF from a three-dimensional atomic configuration using minimum-image distances and an orthorhombic periodic simulation box.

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

Run the complete test suite from the repository root:

```bash
python -m pytest
```

Automated testing is configured through GitHub Actions.

The continuous integration workflow tests the package across Python 3.9, 3.10, 3.11, 3.12, and 3.13.

The test suite includes checks for:

- MSD calculations and numerical validation.
- Diffusion coefficient estimation and regression.
- RDF calculations and periodic distance handling.
- LAMMPS trajectory parsing.
- Periodic boundary trajectory unwrapping.
- Invalid inputs and numerical edge cases.

## Limitations and Future Development

Atomistic Simulation Toolkit is under active development.

Potential development directions include:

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
