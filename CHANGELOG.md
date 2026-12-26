# Changelog

All notable project changes are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project follows Semantic Versioning.

## [0.1.0] - Initial Development

### Added

- Initial Python package structure using a `src/` layout.
- Initial-frame Mean Squared Displacement (MSD) calculation.
- Time-origin-averaged MSD calculation.
- Diffusion coefficient estimation using the Einstein relation.
- Configurable MSD fitting intervals for diffusion analysis.
- Three-dimensional Radial Distribution Function (RDF) calculation.
- Minimum-image distance handling for orthorhombic periodic boxes.
- LAMMPS custom dump-file reader.
- Support for common Cartesian and scaled coordinate formats in LAMMPS trajectory processing.
- Periodic boundary trajectory unwrapping for fixed orthorhombic simulation boxes.
- Demonstration scripts for MSD, LAMMPS trajectory analysis, and trajectory unwrapping.
- Automated tests using pytest.
- GitHub Actions continuous integration across Python 3.9–3.13.
- Installation, usage, and scientific background documentation.
- Contribution guidelines and Code of Conduct.
- Software citation metadata through `CITATION.cff`.
- MIT License.

### Notes

- The project is under active development.
- Triclinic and time-dependent simulation box handling are not generally supported.
- Scientific validation, benchmarking, and additional analysis methods remain ongoing development areas.

[0.1.0]: https://github.com/Shohaib125/atomistic-simulation-toolkit
