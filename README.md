# iMAT-Extended

**An extended standalone application for transcriptomics-driven metabolic network analysis.**

iMAT-Extended is a community-developed extension of the original iMAT application developed by Burak Keskin ([Bioinformatikci](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects)).

This project focuses on improving computational reliability, solver compatibility, resource management, and usability while preserving the original TROPPO iMAT mathematical formulation.

## Key Extensions

- Native SCIP, HiGHS, and COIN-OR CBC solver integration, alongside existing solver options.
- Solver compatibility and optimal-solution validation.
- Symbolic cache compatibility improvements.
- Adaptive CPU and memory management.
- Per-sample worker recycling to release memory between dense MILP solves.
- Checkpoint-based recovery and reuse.
- Extended metabolic model selection and validation.
- Cross-platform preservation of Human-GEM model integrity.
- Extended graphical interface and regression testing.

## Scientific Methodology

The original dense TROPPO iMAT formulation is retained. Solver adapters transfer the original MILP constraints, variable bounds, integrality requirements, and objective coefficients without introducing an alternative mathematical formulation.

## Development Status

**Active development — v0.1.0-dev**

Small-scale native solver tests, scheduler regression tests, and model integrity checks have been completed. Full-scale multi-sample validation and performance benchmarking remain ongoing.

## Project Structure

- `imat-tool/` — Application source code.
- `imat-tool/tests/` — Validation and regression tests.
- `imat-tool/model/` — Human-GEM metabolic model.
- `imat-tool/packaging/` — Packaging resources.
- `imat-tool/docs/` — Technical documentation.

## Attribution and Licensing

The original application, upstream authorship, and Git history are preserved. The iMAT application retains its upstream GNU GPL v3 license. Human-GEM and other third-party components retain their respective licenses.

## Development History

iMAT-Extended is under active development, with ongoing improvements in scientific functionality, computational performance, numerical reliability, usability, and reproducibility.

For a detailed record of implemented features, methodological improvements, bug fixes, dependency changes, and validation results, see the [CHANGELOG](CHANGELOG.md).

Development updates are distinguished from formally validated releases. Experimental features and known limitations are documented separately.
