#include "core/state.h"

namespace pmagnet {

State::State(const Grid& grid)
    : grid_(&grid),
      values_(Eigen::VectorXd::Zero(static_cast<Eigen::Index>(grid.cell_count() * kVariableCount))),
      laser_(Eigen::VectorXcd::Zero(static_cast<Eigen::Index>(grid.cell_count()))) {}

std::size_t State::linear_index(Variable variable, std::size_t i, std::size_t j, std::size_t k) const {
    return static_cast<std::size_t>(kVariableCount) * grid_->flatten(i, j, k) +
           static_cast<std::size_t>(variable_index(variable));
}

double& State::at(Variable variable, std::size_t i, std::size_t j, std::size_t k) {
    return values_[static_cast<Eigen::Index>(linear_index(variable, i, j, k))];
}

double State::at(Variable variable, std::size_t i, std::size_t j, std::size_t k) const {
    return values_[static_cast<Eigen::Index>(linear_index(variable, i, j, k))];
}

std::complex<double>& State::laser(std::size_t i, std::size_t j, std::size_t k) {
    return laser_[static_cast<Eigen::Index>(grid_->flatten(i, j, k))];
}

const std::complex<double>& State::laser(std::size_t i, std::size_t j, std::size_t k) const {
    return laser_[static_cast<Eigen::Index>(grid_->flatten(i, j, k))];
}

std::vector<double> State::scalar_field(Variable variable) const {
    std::vector<double> field(grid_->cell_count());
    for (std::size_t k = 0; k < grid_->nz(); ++k) {
        for (std::size_t j = 0; j < grid_->ny(); ++j) {
            for (std::size_t i = 0; i < grid_->nx(); ++i) {
                field[grid_->flatten(i, j, k)] = at(variable, i, j, k);
            }
        }
    }
    return field;
}

std::vector<double> State::vector_field(Variable x, Variable y, Variable z) const {
    std::vector<double> field(grid_->cell_count() * 3);
    for (std::size_t k = 0; k < grid_->nz(); ++k) {
        for (std::size_t j = 0; j < grid_->ny(); ++j) {
            for (std::size_t i = 0; i < grid_->nx(); ++i) {
                const std::size_t index = grid_->flatten(i, j, k) * 3;
                field[index + 0] = at(x, i, j, k);
                field[index + 1] = at(y, i, j, k);
                field[index + 2] = at(z, i, j, k);
            }
        }
    }
    return field;
}

std::vector<double> State::laser_intensity() const {
    std::vector<double> intensity(grid_->cell_count());
    for (std::size_t index = 0; index < grid_->cell_count(); ++index) {
        intensity[index] = std::norm(laser_[static_cast<Eigen::Index>(index)]);
    }
    return intensity;
}

}  // namespace pmagnet
