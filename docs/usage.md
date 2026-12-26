# Usage Guide

This guide introduces the installation and available functionality of Atomistic Simulation Toolkit, including atomistic trajectory analysis, structural characterisation, and molecular dynamics data processing.

## 1. Installation

### Requirements

- Python 3.9 or newer.
- NumPy 1.23 or newer.

### Clone the repository

```bash
git clone https://github.com/Shohaib125/atomistic-simulation-toolkit.git
cd atomistic-simulation-toolkit
```

### Install the package

For standard installation:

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

## 2. Mean Squared Displacement (MSD)

Mean Squared Displacement describes the average squared displacement of atoms over a given time interval.

The toolkit provides:

- Initial-frame MSD calculation.
- Time-origin-averaged MSD calculation.
- Support for multi-atom trajectories.
- Input validation and numerical array processing.

### Input format

Atomic positions are represented as a NumPy array with the following shape:

```text
(number_of_frames, number_of_atoms, 3)
```

The three coordinate components represent the Cartesian coordinates \(x\), \(y\), and \(z\).

### Initial-frame MSD example

```python
import numpy as np

from atomistic_simulation_toolkit.analysis.msd import calculate_msd

positions = np.array([
    [[0, 0, 0]],
    [[1, 0, 0]],
    [[2, 0, 0]]
])

msd = calculate_msd(positions)

print(msd)
```

Expected output:

```text
[0. 1. 4.]
```

The result represents the mean squared displacement at each frame relative to the initial configuration.

**Note:** This example uses a single atom moving along the x-direction. The coordinates and resulting MSD are expressed in consistent squared length units.

### Time-origin-averaged MSD

The toolkit also provides `calculate_time_averaged_msd` for calculating MSD using multiple available time origins.

This approach can provide additional statistical sampling compared with calculating displacement only relative to the first frame.

## 3. Diffusion Analysis

The toolkit estimates diffusion coefficients from Mean Squared Displacement data using the Einstein relation.

For a system with dimensionality \(d\):

\[
D = \frac{1}{2d}\frac{d}{dt}MSD(t)
\]

where:

- \(D\) is the diffusion coefficient.
- \(d\) is the dimensionality of the system.
- \(MSD(t)\) is the mean squared displacement.
- \(t\) is the physical simulation time.

The implementation supports:

- Linear regression of the MSD–time relationship.
- Diffusion coefficient estimation.
- One-dimensional, two-dimensional, and three-dimensional systems.
- Selection of a fitting interval using `start` and `end`.

### Example

```python
import numpy as np

from atomistic_simulation_toolkit.analysis.diffusion import (
    calculate_diffusion_coefficient
)

msd = np.array([0, 1.5, 3, 4.5, 6])

diffusion_coefficient = calculate_diffusion_coefficient(
    msd,
    time_step=1.0,
    dimension=3
)

print(diffusion_coefficient)
```

Expected output:

```text
0.25
```

The `time_step` argument represents the physical time interval between consecutive saved MSD values, not necessarily the integration timestep used by the molecular dynamics simulation.

The default fitting interval starts at index 1. The `start` and `end` parameters can be adjusted to select an appropriate fitting region.

For physically meaningful diffusion coefficients, the selected region should correspond to the appropriate long-time linear regime of the MSD curve.

## 4. Radial Distribution Function (RDF)

The Radial Distribution Function characterises the spatial distribution of atoms relative to a reference atom.

The RDF, \(g(r)\), describes how atomic density varies as a function of distance from a reference particle compared with an ideal uniform distribution.

The toolkit provides:

- Three-dimensional RDF calculation.
- Minimum-image distance handling.
- Orthorhombic periodic simulation box support.
- Configurable radial histogram bins.

It is useful for investigating:

- Local atomic structure.
- Short-range and long-range ordering.
- Coordination environments.
- Structural differences between simulated materials.

The current implementation is intended for three-dimensional configurations with orthorhombic periodic simulation boxes.

## 5. LAMMPS Trajectory Analysis

The toolkit includes a LAMMPS custom dump-file reader for processing molecular dynamics trajectories.

Supported functionality includes:

- Reading multiple trajectory frames.
- Extracting atomic coordinates and simulation timesteps.
- Processing common Cartesian and scaled coordinate formats.
- Handling supported unwrapped coordinate and periodic image flag formats.

An example workflow is available in:

```text
examples/lammps_msd.py
```

The example demonstrates the use of LAMMPS trajectory data for MSD analysis and diffusion coefficient estimation.

### Time interval between saved frames

The physical time interval between consecutive saved trajectory frames must be determined from the simulation settings.

For example, if the LAMMPS simulation uses:

```text
timestep = 0.001
```

and trajectory data are written every 100 simulation steps:

\[
\Delta t = 100 \times 0.001 = 0.1
\]

The resulting time interval is expressed in the corresponding LAMMPS time units.

The actual timestep and output frequency must be taken from the simulation configuration.

## 6. Periodic Boundary Conditions

Molecular dynamics simulations commonly employ periodic boundary conditions to represent bulk materials while limiting finite-size effects.

When an atom crosses a periodic simulation boundary, its wrapped coordinate may jump to the opposite side of the simulation box.

Using these wrapped coordinates directly for displacement-based analysis can produce incorrect displacement values.

The toolkit includes a trajectory unwrapping utility to reconstruct continuous atomic trajectories from wrapped coordinates.

### Trajectory unwrapping example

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
- The coordinate and box-length units must be consistent.

### Current implementation assumptions

The current unwrapping implementation:

- Uses the minimum-image convention.
- Assumes a fixed orthorhombic simulation box.
- Requires sufficiently frequent trajectory output to identify the correct periodic image.

If an atom moves more than half the box length along a periodic direction between consecutive saved frames, the actual displacement may become ambiguous when reconstructing the trajectory from wrapped coordinates alone.

For highly mobile atoms or infrequent trajectory output, this limitation should be considered when interpreting MSD and diffusion results.

## 7. Examples

The `examples/` directory contains demonstration scripts covering different analysis workflows.

| Example | Description |
|---|---|
| `msd_demo.py` | Mean Squared Displacement calculation |
| `lammps_msd.py` | LAMMPS trajectory analysis and diffusion estimation |
| `pbc_unwrapping_demo.py` | Periodic boundary trajectory unwrapping |

These examples provide starting points for applying the toolkit to atomistic simulation data.

## 8. Running Tests

The project uses pytest for automated testing.

Run the complete test suite from the repository root:

```bash
python -m pytest
```

The test suite includes modules covering:

- MSD calculations.
- Diffusion coefficient estimation.
- RDF calculations.
- LAMMPS trajectory reading.
- Trajectory processing and periodic boundary handling.

Automated testing is also configured through GitHub Actions, with a Python version matrix covering Python 3.9 through 3.13.

## 9. Current Limitations

Atomistic Simulation Toolkit is under active development.

Current implementation limitations include:

- Trajectory unwrapping assumes a fixed orthorhombic simulation box.
- Reconstruction from wrapped coordinates can become ambiguous when atomic displacements between saved frames are too large.
- General triclinic and time-dependent simulation box handling is not currently supported.
- Additional trajectory formats and scientific analysis methods remain under development.
- Scientific validation and benchmarking will continue to expand as the toolkit develops.

## 10. Future Development

Planned development areas include:

- Expanded molecular dynamics trajectory format support.
- Improved periodic boundary and coordinate handling.
- Additional structural and dynamical analysis methods.
- More comprehensive scientific validation and benchmarking.
- Improved documentation and reproducible simulation examples.
- Expanded automated testing and continuous integration.

The long-term objective is to provide a modular, reliable, and accessible toolkit connecting physical materials science principles with practical computational workflows.

## 11. Contributing

Contributions, suggestions, bug reports, and feature requests are welcome.

Please refer to the project's [CONTRIBUTING.md](../CONTRIBUTING.md) and [CODE_OF_CONDUCT.md](../CODE_OF_CONDUCT.md) before participating.

## 12. License

This project is distributed under the MIT License. See the [LICENSE](../LICENSE) file for details.
