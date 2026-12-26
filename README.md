# Atomistic Simulation Toolkit

**Open-source Python tools and educational workflows for atomistic simulation analysis and computational materials science.**

## Overview

Atomistic Simulation Toolkit is an open-source project aimed at developing practical Python-based tools for analysing atomistic simulations and exploring materials properties.

The project focuses on bridging the gap between the physical principles of computational materials science and their practical implementation through scientific programming.

It is intended to support students, researchers, and computational materials scientists working with molecular dynamics simulations and atomistic modelling.

## Project Objectives

- Develop reusable Python tools for atomistic simulation analysis.
- Simplify the extraction and interpretation of physical properties from simulation data.
- Provide reproducible examples and workflows for computational materials research.
- Connect theoretical concepts with practical computational implementations.
- Encourage open-source collaboration and knowledge sharing.

## Available Features

- Initial-frame Mean Squared Displacement (MSD).
- Time-origin-averaged MSD.
- Diffusion coefficient estimation from MSD.
- Radial Distribution Function (RDF).
- Basic LAMMPS custom dump-file reader.
- Automated unit testing with pytest.
- GitHub Actions continuous integration.

## Limitations

- RDF currently supports single-component 3D systems.
- RDF assumes orthorhombic periodic simulation boxes.
- LAMMPS reader does not yet support triclinic cells.
- Trajectory unwrapping and advanced atom-selection features
  are not yet implemented.

## Technology Stack

- Python
- NumPy
- SciPy
- Matplotlib
- Pandas
- LAMMPS
- OVITO

## Development Status

**Early development — foundational structure and initial analysis modules are being established.**

The project will evolve through small, documented, and tested contributions. Each analytical module will aim to include its underlying physical principles, computational methodology, and practical examples.

## Intended Audience

- Materials science and engineering students
- Computational materials researchers
- Molecular dynamics practitioners
- Researchers interested in scientific Python workflows

## Contributing

Contributions, suggestions, bug reports, and discussions are welcome.

As the project develops, contribution guidelines and testing procedures will be added to support collaboration.

## License

This project is distributed under the MIT License. See [LICENSE](LICENSE) for details.
