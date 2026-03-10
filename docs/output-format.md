# Output Format

The modernized `pmagnet` workflow uses HDF5 as the primary simulation output format. The objective is to support:

- restartable checkpoints
- efficient post-processing
- metadata-rich archival output
- stable consumption from Python, C++, or visualization pipelines

## Directory Layout

Implemented run output:

```text
output/
`-- pmagnet.h5
```

## HDF5 Structure

A consistent internal layout matters more than exact naming. The current writer uses:

```text
/
|-- metadata/
|   `-- schema
|-- config/
|   `-- input
|-- mesh/
|   |-- x
|   |-- y
|   `-- z
|-- time/
|   |-- steps
|   `-- values
|-- fields/
|   |-- density
|   |-- temperature
|   |-- velocity
|   |-- electric_field
|   |-- magnetic_field
|   |-- current
|   |-- heat_flow
|   `-- laser_intensity
|-- derived/
|   |-- nonlinear_iterations
|   `-- residual_norm
`-- provenance/
```

## Dataset Expectations

Recommended conventions:

- store multi-dimensional fields in a predictable axis order and document it once
- attach units as HDF5 attributes when values are dimensional
- keep scalar run parameters under metadata rather than duplicating them in every dataset name
- separate diagnostics from field data

Examples:

- `/fields/density`: cell-centered scalar field
- `/fields/velocity`: vector field with a leading or trailing component axis
- `/time/values`: simulated time value for each recorded step
- `/derived/residual_norm`: nonlinear residual per recorded step

## Naming and Cadence

The current implementation writes one append-only HDF5 file per run. Temporal ordering is handled by the leading time dimension on datasets rather than by filename sequences.

## Interoperability

The format should be easy to consume from:

- Python with `h5py` or `xarray`
- C++ post-processing tools using the HDF5 C or C++ APIs
- visualization adapters that convert HDF5 fields into VTK, XDMF, or custom plotting pipelines

If external converters are added later, they should preserve run metadata and original step numbers.

## Compatibility

Document format revisions explicitly. If the schema changes, increment a version field in `/metadata` and describe the migration path in release notes or contributor docs.
