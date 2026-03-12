# Configuration

`pmagnet` is configured at runtime through a single INI-style case file passed directly to the CLI:

```bash
./build/pmagnet path/to/input.config
```

## Goals

The configuration layer should make runs:

- reproducible
- reviewable in version control
- independent from source edits
- easy to parameter-sweep in CI or batch environments

## Recommended Sections

A practical top-level structure is:

```ini
[physical]
reference_density=1.0e26
reference_temperature=3.2e-18
ionization=1
flux_limiter=0.06

[physics]
enable_plasma_solver=true
enable_laser_solver=true
enable_dissipation=true

[mesh]
nx=64
ny=4
nz=128
x_length=1.0e-3
y_length=1.0e-5
z_length=2.0e-3

[time]
steps=5000
period=5.0e-10
output_cadence=50

[solver]
nonlinear_tolerance=1.0e-9
linear_tolerance=1.0e-10
max_nonlinear_iterations=50
max_linear_iterations=500
damping=1.0

[boundary]
x=periodic
y=periodic
z=outflow

[laser]
wavelength=1.0e-6
intensity=1.0e18
polarization_cosine=1.0
waist=1.702127659574468e-4

[output]
output_path=output/pmagnet.h5
write_laser_complex=false

[initial]
profile=uniform
density=1.0
temperature=1.0
vx=0.0
vy=0.0
vz=0.0
bx=0.0
by=0.0
bz=0.0
perturbation_amplitude=0.1
background_bx=1.0
phase=0.0
orszag_tang_density=0.22104853207207686
orszag_tang_pressure=0.13262911924324611
orszag_tang_b0=0.28209479177387814
```

An example file is provided at [`examples/input.config`](../examples/input.config).

## Section Guidance

`mesh`

- Cell counts per axis
- Physical extents
- Optional geometry, spacing mode, or coordinate system

`physical`

- Reference scales and normalization
- Material properties
- Transport model switches
- Equation-of-state or closure model selection

`physics`

- Runtime switches for model components
- `enable_plasma_solver` controls whether the Newton plasma solve advances fields
- `enable_laser_solver` controls whether the paraxial laser solve advances fields
- `enable_dissipation` gates collisional/dissipative source terms in coupled updates

`time`

- Number of timesteps
- Total simulated period
- Output cadence in timesteps

`solver`

- Timestep control
- Nonlinear or linear solver tolerances
- Stabilization or limiter options
- Seed values for deterministic tests when randomness is involved

`initial`

- `profile=uniform|circular_alfven|orszag_tang|gaussian_beam`
- `uniform`: constant density/temperature/velocity/magnetic field from scalar keys
- `circular_alfven`: exact circularly polarized Alfvén perturbation on a uniform background
- `orszag_tang`: canonical Orszag-Tang vortex fields with configurable constants
- `gaussian_beam`: uniform plasma plus Gaussian laser-envelope seed
- Shared optional parameters:
  - `perturbation_amplitude`, `background_bx`, `phase`
  - `orszag_tang_density`, `orszag_tang_pressure`, `orszag_tang_b0`

`boundary`

- Per-axis boundary condition type
- Supported values: `periodic`, `reflective`, `fixed`, `outflow`

`laser`

- Wavelength/intensity/beam parameters (laser runtime activation is controlled by `[physics].enable_laser_solver`)
- Wavelength, intensity, pulse timing, focal parameters
- Absorption or coupling options

`output`

- Which fields and diagnostics to persist
- Write cadence
- Restart/checkpoint frequency
- Compression settings if enabled

## Validation Expectations

At startup, the CLI fails early on:

- missing required sections
- unknown keys when strict parsing is enabled
- invalid physical ranges, such as negative density or non-positive timestep
- unsupported ionization values outside the tabulated transport range

Good error messages should point to the offending key and expected value type.

## Best Practices

- Keep one config file per physical case.
- Prefer explicit units in key names where ambiguity exists.
- Store example configs under `examples/`.
- Override runtime concerns such as thread count and output directory via CLI flags rather than rewriting the file.
- Record the exact config used for each production result alongside output data.
