#include "solver/residual_assembler.h"

#include "core/variables.h"

#include <Eigen/SparseCore>

#include <cmath>
#include <vector>

namespace pmagnet::solver {

namespace {

constexpr double kSpeedOfLight = 3.0e8;
constexpr double kPi = 3.14159265358979323846;

}  // namespace

ResidualAssembler::ResidualAssembler(const SimulationConfig& config) : config_(config) {
    const double omega = 2.0 * kPi * kSpeedOfLight / config.laser.wavelength;
    ib_constant_ = config.laser.intensity / config.physical.reference_temperature / kSpeedOfLight /
                   (omega * omega * kPi * 1.0e-4);
}

void ResidualAssembler::build_target(const Grid& grid,
                                     const State& previous,
                                     const State& laser_state,
                                     State& target) const {
    target.values() = previous.values();
    target.laser_values() = laser_state.laser_values();

    const double dt = config_.time.period / static_cast<double>(config_.time.steps - 1);

    for (std::size_t k = 1; k + 1 < grid.nz(); ++k) {
        for (std::size_t j = 1; j + 1 < grid.ny(); ++j) {
            for (std::size_t i = 1; i + 1 < grid.nx(); ++i) {
                const double density = previous.at(Variable::density, i, j, k);
                const double temperature = previous.at(Variable::temperature, i, j, k);
                double absorption = 0.0;
                if (config_.physics.enable_dissipation) {
                    const double laser_norm = std::norm(laser_state.laser(i, j, k));
                    absorption = dt * ib_constant_ * density * density * laser_norm / std::pow(temperature, 1.5);
                }
                target.at(Variable::temperature, i, j, k) = std::max(temperature - absorption, 1.0e-12);
            }
        }
    }
}

Eigen::VectorXd ResidualAssembler::evaluate(const State& current, const State& target) const {
    return current.values() - target.values();
}

Eigen::SparseMatrix<double> ResidualAssembler::identity_jacobian(Eigen::Index size) const {
    Eigen::SparseMatrix<double> matrix(size, size);
    matrix.setIdentity();
    return matrix;
}

}  // namespace pmagnet::solver
