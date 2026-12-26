# Contributing

Contributions to Atomistic Simulation Toolkit are welcome.

The project aims to develop modular, reliable, and reproducible tools for atomistic simulation analysis and computational materials science.

Contributions may include bug fixes, new analysis methods, documentation improvements, examples, scientific validation, and performance improvements.

## How to Contribute

1. Fork the repository.
2. Create a feature branch for your changes.
3. Implement your changes following the project's coding conventions.
4. Add or update relevant tests.
5. Update documentation where necessary.
6. Ensure the test suite passes.
7. Submit a pull request describing your changes and their motivation.

## Code Quality

Please follow these guidelines when contributing:

- Follow PEP 8 conventions.
- Use clear and descriptive function and variable names.
- Write modular code with clearly defined responsibilities.
- Include docstrings for public functions.
- Document scientific assumptions, limitations, and units.
- Avoid introducing unnecessary dependencies.
- Handle invalid inputs and numerical edge cases appropriately.
- Maintain compatibility with the Python versions supported by the project.

## Scientific and Numerical Correctness

Scientific correctness is an important part of this project.

Contributions involving physical quantities or numerical methods should:

- Clearly define the physical meaning of calculated quantities.
- Maintain consistent units throughout calculations.
- State the assumptions under which an algorithm is valid.
- Consider relevant boundary conditions and coordinate conventions.
- Include analytical or physically motivated test cases where possible.
- Avoid presenting numerical results as physically meaningful without appropriate assumptions.

For example, diffusion coefficient calculations should account for the physical time interval between saved trajectory frames and the selected MSD fitting region.

Trajectory-processing methods should clearly document their periodic boundary assumptions.

## Testing

New functionality should include relevant automated tests.

Tests should cover, where applicable:

- Expected numerical behaviour.
- Analytical or known reference cases.
- Input validation.
- Numerical edge cases.
- Relevant boundary conditions.

The project uses pytest for automated testing.

Run the complete test suite from the repository root:

```bash
python -m pytest
```

The GitHub Actions workflow automatically tests the project across supported Python versions.

Please check that your changes do not introduce failures in the existing test suite before submitting a pull request.

## Documentation and Examples

Contributions that introduce new functionality should include appropriate documentation.

Where relevant:

- Update the usage guide.
- Add an example demonstrating the new functionality.
- Explain required input formats.
- Document units and scientific assumptions.
- Describe known limitations.

Examples should be understandable and reproducible.

## Reporting Issues

When reporting a bug or suggesting an improvement, please include:

- A clear description of the problem.
- Steps to reproduce it.
- Expected and actual results.
- Relevant input data or error messages.
- Python version and relevant package information.
- Additional context that may help identify the cause.

For numerical or scientific issues, include the relevant physical assumptions and units whenever possible.

## Pull Requests

Pull requests should:

- Have a clear and descriptive title.
- Explain the purpose of the proposed changes.
- Include relevant tests.
- Update documentation where necessary.
- Avoid unrelated modifications.

All contributions should follow the project's [Code of Conduct](CODE_OF_CONDUCT.md).

Thank you for helping improve Atomistic Simulation Toolkit.
