#include "core/grid.h"

namespace pmagnet {

Grid::Grid(const MeshConfig& config)
    : nx_(config.nx),
      ny_(config.ny),
      nz_(config.nz),
      dx_(config.x_length / static_cast<double>(config.nx - 1)),
      dy_(config.y_length / static_cast<double>(config.ny - 1)),
      dz_(config.z_length / static_cast<double>(config.nz - 1)),
      x_(config.nx),
      y_(config.ny),
      z_(config.nz) {
    for (std::size_t i = 0; i < nx_; ++i) {
        x_[i] = dx_ * static_cast<double>(i);
    }
    for (std::size_t j = 0; j < ny_; ++j) {
        y_[j] = dy_ * static_cast<double>(j);
    }
    for (std::size_t k = 0; k < nz_; ++k) {
        z_[k] = dz_ * static_cast<double>(k);
    }
}

std::size_t Grid::flatten(std::size_t i, std::size_t j, std::size_t k) const noexcept {
    return i + nx_ * j + nx_ * ny_ * k;
}

}  // namespace pmagnet
