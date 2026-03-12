# Development

This project follows a standard C++17, CMake, and test-driven workflow. The documentation here describes the expected contributor path for the current codebase.

## Configure and Build

Use an out-of-source build:

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug -DPMAGNET_BUILD_TESTS=ON -DCMAKE_CXX_COMPILER=clang++
cmake --build build
```

If dependencies are installed in non-standard locations, provide a prefix path:

```bash
cmake -S . -B build -G Ninja -DCMAKE_PREFIX_PATH=/path/to/prefix
```

## Testing

Run the full automated suite with:

```bash
ctest --test-dir build --output-on-failure
```

Expected testing split:

- unit tests for parsing, math helpers, state containers, and physics models
- integration tests for CLI execution, representative configs, and HDF5 output contracts

When changing physics or numerics, add or update:

- a focused unit test for the changed component
- an integration or regression case when behavior is user-visible

## TDD Expectations

Preferred loop:

1. Write or update a failing test.
2. Implement the minimal change.
3. Re-run tests.
4. Refactor while keeping behavior fixed.

This is especially important for:

- config parsing and validation
- numerical edge cases
- output schema stability
- restart compatibility

## Recommended Tooling

The exact tooling may evolve, but contributors should expect a workflow built around:

- `cmake` for configuration
- `ctest` for test execution
- `Catch2` for test authoring
- formatting and linting tools as configured by the project

Optional visualization tooling for HDF5 post-processing scripts:

- `h5totxt` (from `h5utils`)
- `gnuplot`

When both are installed and `PMAGNET_ENABLE_VIZ_HELPERS=ON`, CMake exposes:

- `viz-tools-info` target for tool/version reporting
- `viz-smoke` target for a lightweight availability check

If formatting or linting targets are added later, document them in this file and in the root README.

## Smoke Validation

After code changes, validate at least one end-to-end run:

```bash
./build/pmagnet examples/input.config
```

Check for:

- successful CLI parsing
- expected output file creation
- valid HDF5 groups and datasets
- stable metadata and diagnostics

## Repository Notes

- `README.md` is the primary entry point for users.
- `docs/` holds the current Markdown documentation.

When updating docs, prefer describing the target `pmagnet` interface rather than the historical compile-time configuration model.
