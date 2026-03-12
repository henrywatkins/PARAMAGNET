# Visualization Scripts

This directory provides lightweight post-processing scripts that use:

- `h5totxt` from `h5utils` to extract datasets from HDF5
- `gnuplot` to generate plots

All scripts default to `output/pmagnet.h5` and write images under `examples/viz/out/`.

## Included scripts

- `plot_density_slice.sh`: 2D heatmap of `/fields/density`
- `plot_laser_intensity_slice.sh`: 2D heatmap of `/fields/laser_intensity`
- `plot_velocity_component_slice.sh`: 2D heatmap of one component of `/fields/velocity`
- `plot_residual_vs_time.sh`: line plot of `/derived/residual_norm` vs `/time/values`
- `animate_density_over_time.sh`: per-step density PNG frames and animated GIF

## Quick start

```bash
examples/viz/plot_density_slice.sh --input output/pmagnet.h5 --step 0 --plane 0
examples/viz/plot_residual_vs_time.sh --input output/pmagnet.h5 --logy
examples/viz/plot_velocity_component_slice.sh --input output/pmagnet.h5 --step 0 --plane 0 --component 2
examples/viz/plot_laser_intensity_slice.sh --input output/pmagnet.h5 --step 0 --plane 0
examples/viz/animate_density_over_time.sh --input output/pmagnet.h5 --plane 0
```

## Dataset assumptions

The scripts follow the current pmagnet HDF5 layout:

- scalar fields: `[time, z, y, x]`
- vector fields: `[time, z, y, x, component]`

and use `h5totxt` slicing as:

- `-x <step>` for time index
- `-y <plane>` for fixed y-plane
- `-t <component>` for vector component
