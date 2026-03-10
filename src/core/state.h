#pragma once

#include "core/grid.h"
#include "core/variables.h"

#include <Eigen/Core>

#include <complex>
#include <vector>

namespace pmagnet {

class State {
  public:
    explicit State(const Grid& grid);
    State(const State&) = default;
    State& operator=(const State&) = default;
    State(State&&) noexcept = default;
    State& operator=(State&&) noexcept = default;

    [[nodiscard]] double& at(Variable variable, std::size_t i, std::size_t j, std::size_t k);
    [[nodiscard]] double at(Variable variable, std::size_t i, std::size_t j, std::size_t k) const;

    [[nodiscard]] std::complex<double>& laser(std::size_t i, std::size_t j, std::size_t k);
    [[nodiscard]] const std::complex<double>& laser(std::size_t i, std::size_t j, std::size_t k) const;

    [[nodiscard]] Eigen::VectorXd& values() noexcept { return values_; }
    [[nodiscard]] const Eigen::VectorXd& values() const noexcept { return values_; }
    [[nodiscard]] Eigen::VectorXcd& laser_values() noexcept { return laser_; }
    [[nodiscard]] const Eigen::VectorXcd& laser_values() const noexcept { return laser_; }

    [[nodiscard]] const Grid& grid() const noexcept { return *grid_; }

    [[nodiscard]] std::vector<double> scalar_field(Variable variable) const;
    [[nodiscard]] std::vector<double> vector_field(Variable x, Variable y, Variable z) const;
    [[nodiscard]] std::vector<double> laser_intensity() const;

  private:
    [[nodiscard]] std::size_t linear_index(Variable variable, std::size_t i, std::size_t j, std::size_t k) const;

    const Grid* grid_;
    Eigen::VectorXd values_;
    Eigen::VectorXcd laser_;
};

}  // namespace pmagnet
