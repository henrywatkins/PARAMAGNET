#pragma once

#include "core/config.h"

#include <cstddef>
#include <vector>

namespace pmagnet {

class Grid {
  public:
    explicit Grid(const MeshConfig& config);

    [[nodiscard]] std::size_t nx() const noexcept { return nx_; }
    [[nodiscard]] std::size_t ny() const noexcept { return ny_; }
    [[nodiscard]] std::size_t nz() const noexcept { return nz_; }
    [[nodiscard]] std::size_t cell_count() const noexcept { return nx_ * ny_ * nz_; }

    [[nodiscard]] double dx() const noexcept { return dx_; }
    [[nodiscard]] double dy() const noexcept { return dy_; }
    [[nodiscard]] double dz() const noexcept { return dz_; }

    [[nodiscard]] std::size_t flatten(std::size_t i, std::size_t j, std::size_t k) const noexcept;

    [[nodiscard]] const std::vector<double>& x_coordinates() const noexcept { return x_; }
    [[nodiscard]] const std::vector<double>& y_coordinates() const noexcept { return y_; }
    [[nodiscard]] const std::vector<double>& z_coordinates() const noexcept { return z_; }

  private:
    std::size_t nx_;
    std::size_t ny_;
    std::size_t nz_;
    double dx_;
    double dy_;
    double dz_;
    std::vector<double> x_;
    std::vector<double> y_;
    std::vector<double> z_;
};

}  // namespace pmagnet
