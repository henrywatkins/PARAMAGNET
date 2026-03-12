# pmagnet

`pmagnet` is the modernized successor to the original PARAMAGNET laser-plasma solver. The project uses a C++17, CMake-based application workflow with:

- a config-driven command-line interface
- structured HDF5 output for restart and analysis
- third-party dependencies managed through standard CMake discovery
- unit and integration testing with Catch2

## Overview

The target project structure is:

```text
.
|-- cmake/              # CMake helpers and dependency logic
|-- docs/               # Markdown documentation for users and contributors
|-- examples/           # Example configuration files and sample runs
|-- src/
|   |-- app/            # CLI entry points and argument parsing
|   |-- core/           # Shared data structures and utilities
|   |-- io/             # HDF5 readers/writers and serialization
|   |-- physics/        # Material models and transport
|   `-- solver/         # Time integration and numerics
`-- tests/
    |-- unit/
    `-- integration/
```

## Requirements

Core build requirements:

- C++17-capable compiler
- CMake 3.24 or newer
- HDF5 development package
- Boost development package with `program_options`
- Eigen 3

Test dependency:

- Catch2 3.x

Typical Linux package names:

```bash
sudo apt install build-essential cmake ninja-build libhdf5-dev libboost-program-options-dev libeigen3-dev catch2
```

Optional visualization helpers used by example plotting scripts:

```bash
sudo apt install h5utils gnuplot
```

If your platform packages HDF5 or Catch2 differently, point CMake at those installations with `CMAKE_PREFIX_PATH` or package-specific variables.

## Build

Use an out-of-source CMake build:

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

The main executable is expected at:

```text
build/pmagnet
```

Preferred presets when Clang is available:

```bash
cmake --preset debug
cmake --build --preset debug
```

Useful explicit CMake options during development:

```bash
cmake -S . -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Debug \
  -DPMAGNET_BUILD_TESTS=ON \
  -DPMAGNET_ENABLE_VIZ_HELPERS=ON \
  -DCMAKE_CXX_COMPILER=clang++
```

## Test

Build tests and run them through CTest:

```bash
cmake -S . -B build -G Ninja -DPMAGNET_BUILD_TESTS=ON -DCMAKE_CXX_COMPILER=clang++
cmake --build build
ctest --test-dir build --output-on-failure
```

Expected test layers:

- `tests/unit`: small, deterministic tests for math, parsing, and model components
- `tests/integration`: end-to-end runs that validate config loading, solver execution, and output generation

## Quickstart

The new workflow is configuration-first: simulation setup belongs in an input file, not in compiled source.

Example run:

```bash
./build/pmagnet examples/input.config
```

Typical command pattern:

```bash
./build/pmagnet --threads 8 --output-dir output path/to/case.config
```

Recommended case layout:

```text
case/
|-- input.config
|-- output/
`-- notes.txt
```

What a config usually controls:

- mesh size and domain extents
- physical constants and normalization
- initial and boundary conditions
- laser or source terms
- timestep controls and stopping criteria
- output cadence, variables, and file naming

See [`docs/configuration.md`](./docs/configuration.md) for the implemented INI schema.

## Output Overview

The modernized codebase writes analysis-friendly HDF5 output instead of ad hoc ASCII dumps. A run typically produces:

- one metadata-rich HDF5 file per run
- console progress for timestep diagnostics
- time-series field datasets inside the HDF5 file

Suggested output layout:

```text
output/
`-- pmagnet.h5
```

The HDF5 file contains:

- run metadata and serialized config
- mesh coordinates
- time-series datasets
- field datasets such as density, temperature, velocity, magnetic field, current, heat flow, and laser intensity
- solver diagnostics such as residual norms and iteration counts

See [`docs/output-format.md`](./docs/output-format.md) for naming and dataset guidance.

## Quick Visualization

The repository includes helper scripts in `examples/viz/` that read HDF5 output with `h5totxt` and generate plots via `gnuplot`.

Examples:

```bash
examples/viz/plot_density_slice.sh --input output/pmagnet.h5 --step 0 --plane 0
examples/viz/plot_residual_vs_time.sh --input output/pmagnet.h5 --logy
examples/viz/plot_velocity_component_slice.sh --input output/pmagnet.h5 --step 0 --plane 0 --component 2
examples/viz/animate_density_over_time.sh --input output/pmagnet.h5 --plane 0
```

Generated images are written under `examples/viz/out/` by default.

## Development Workflow

Contributor expectations for the modernized project:

1. Configure with tests enabled.
2. Add or update tests before changing solver behavior.
3. Build and run `ctest`.
4. Exercise at least one config-driven smoke case.
5. Verify the generated HDF5 output and metadata.

Development notes and conventions live in [`docs/development.md`](./docs/development.md).
