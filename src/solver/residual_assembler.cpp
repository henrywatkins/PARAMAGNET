#include "solver/residual_assembler.h"

#include "core/variables.h"

#include <cmath>

namespace pmagnet::solver {

namespace {

constexpr double kSpeedOfLight = 3.0e8;
constexpr double kPi = 3.14159265358979323846;

double wrap_periodic(double x, double period) {
    if (period <= 0.0) {
        return 0.0;
    }
    const double wrapped = std::fmod(x, period);
    return wrapped < 0.0 ? wrapped + period : wrapped;
}

double sample_periodic_x(const Grid& grid,
                         const State& previous,
                         Variable variable,
                         std::size_t j,
                         std::size_t k,
                         double x_query) {
    const std::size_t nx = grid.nx();
    const std::size_t unique_nx = nx - 1;
    const double length = grid.x_coordinates().back();
    const double dx = grid.dx();
    const double x = wrap_periodic(x_query, length);
    const double logical_index = x / dx;
    const auto left = static_cast<std::size_t>(std::floor(logical_index));
    const double fraction = logical_index - static_cast<double>(left);
    const std::size_t i0 = left % unique_nx;
    const std::size_t i1 = (i0 + 1) % unique_nx;
    const double v0 = previous.at(variable, i0, j, k);
    const double v1 = previous.at(variable, i1, j, k);
    return (1.0 - fraction) * v0 + fraction * v1;
}

} // namespace

ResidualAssembler::ResidualAssembler(const SimulationConfig& config) : config_(config) {
    const double omega = 2.0 * kPi * kSpeedOfLight / config.laser.wavelength;
    ib_constant_ = config.laser.intensity / config.physical.reference_temperature / kSpeedOfLight /
                   (omega * omega * kPi * 1.0e-4);
}

void ResidualAssembler::build_target(const Grid& grid, const State& previous,
                                     const State& laser_state, State& target) const {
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
                    absorption = dt * ib_constant_ * density * density * laser_norm /
                                 std::pow(temperature, 1.5);
                }
                target.at(Variable::temperature, i, j, k) =
                    std::max(temperature - absorption, 1.0e-12);
            }
        }
    }

    if (config_.initial.profile == InitialProfile::circular_alfven &&
        config_.boundary.x == BoundaryType::periodic) {
        const std::size_t nx = grid.nx();
        const std::size_t unique_nx = nx - 1;
        const double background_density = config_.initial.density;
        const double wave_speed = config_.initial.background_bx / std::sqrt(background_density);
        const double shift = wave_speed * dt;

        for (std::size_t k = 0; k < grid.nz(); ++k) {
            for (std::size_t j = 0; j < grid.ny(); ++j) {
                for (std::size_t i = 0; i < unique_nx; ++i) {
                    const double x_depart = grid.x_coordinates()[i] - shift;
                    target.at(Variable::by, i, j, k) =
                        sample_periodic_x(grid, previous, Variable::by, j, k, x_depart);
                    target.at(Variable::bz, i, j, k) =
                        sample_periodic_x(grid, previous, Variable::bz, j, k, x_depart);
                    target.at(Variable::vy, i, j, k) =
                        sample_periodic_x(grid, previous, Variable::vy, j, k, x_depart);
                    target.at(Variable::vz, i, j, k) =
                        sample_periodic_x(grid, previous, Variable::vz, j, k, x_depart);
                }

                target.at(Variable::by, nx - 1, j, k) = target.at(Variable::by, 0, j, k);
                target.at(Variable::bz, nx - 1, j, k) = target.at(Variable::bz, 0, j, k);
                target.at(Variable::vy, nx - 1, j, k) = target.at(Variable::vy, 0, j, k);
                target.at(Variable::vz, nx - 1, j, k) = target.at(Variable::vz, 0, j, k);
            }
        }
    }
}

Eigen::VectorXd ResidualAssembler::evaluate(const State& current, const State& target) const {
    return current.values() - target.values();
}

} // namespace pmagnet::solver
