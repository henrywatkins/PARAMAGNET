# Repository Guidelines

## Project Structure & Module Organization
- `src/app/` contains the `pmagnet` CLI entrypoint and argument parsing.
- `src/core/` contains runtime config loading, grid/state types, initial conditions, and the simulation runner.
- `src/physics/` contains transport and paraxial laser logic.
- `src/solver/` contains the nonlinear solve path and residual assembly.
- `src/io/` contains HDF5 output code.
- `tests/unit/` holds deterministic unit tests; `tests/integration/` covers CLI and end-to-end behavior.
- `examples/` contains runnable `.config` cases; `docs/` contains the current user and developer documentation.
- Legacy PETSc-era reference sources still exist in `src/` and `doc/`, but the active build targets the modern `pmagnet` code path defined by CMake.

## Build, Test, and Development Commands
- `cmake -S . -B build/debug-clang -G Ninja -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_COMPILER=clang++ -DPMAGNET_BUILD_TESTS=ON`: configure a local debug build.
- `cmake --build build/debug-clang -j`: compile the `pmagnet` executable and tests.
- `ctest --test-dir build/debug-clang --output-on-failure`: run the full automated test suite.
- `./build/debug-clang/pmagnet examples/input.config`: run the sample simulation.
- `./build/debug-clang/pmagnet --threads 4 examples/input.config`: run with OpenMP threads when the runtime is available.
- `./build/debug-clang/pmagnet --dry-run examples/input.config`: validate config and derived setup without writing simulation output.

## Coding Style & Naming Conventions
- Use C++17 and preserve the current style: 4-space indentation, braces on the same line, and minimal includes.
- Prefer small, typed interfaces over raw arrays or global state; keep ownership and data flow explicit.
- Keep headers paired with implementations and place new code in the appropriate subsystem directory.
- Add concise comments only where the numerical intent or file format behavior is not obvious from the code.

## Testing Guidelines
- Maintain the Catch2 + CTest workflow; new behavior should land with tests in the same change.
- Add unit tests for parsing, indexing, math utilities, transport logic, and HDF5 layout changes.
- Add or update integration tests when CLI behavior, config handling, or output semantics change.
- After solver or I/O changes, run `ctest` and at least one smoke case such as `./build/debug-clang/pmagnet examples/input.config`.
- When touching HDF5 output, verify the generated file in `output/pmagnet.h5` or the configured output path.

## Commit & Pull Request Guidelines
- Use short, action-focused commit messages in present tense, e.g. `Enable optional OpenMP detection with Clang`.
- Keep commits scoped to a coherent change set: build-system fix, solver change, test addition, or documentation update.
- PRs should include the purpose, the exact configure/build/test/run commands used, and any physics or output-format impact.
- If OpenMP, HDF5, or dependency discovery changed, note the relevant Ubuntu packages and any required CMake flags.
