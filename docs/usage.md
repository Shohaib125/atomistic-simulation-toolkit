
# Usage Guide

## Installation

Clone the repository:

```bash
git clone https://github.com/Shohaib125/atomistic-simulation-toolkit.git

cd atomistic-simulation-toolkit
```

Install the package:

```bash
pip install -e ".[dev]"
```

## Mean Squared Displacement (MSD)

The toolkit currently provides an MSD calculation module.

Import the function:

```python
import numpy as np

from atomistic_simulation_toolkit.analysis.msd import calculate_msd
```

Input data must have the shape:

```text
(number_of_frames, number_of_atoms, 3)
```

Example:

```python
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

## Running tests

```bash
pytest
```

## Current limitations

- MSD is currently calculated relative to the initial frame.
- Periodic boundary crossings are not yet unwrapped.
- Time-origin averaging is not yet implemented.
- Diffusion coefficients are not yet calculated.

These features are planned for future development.
