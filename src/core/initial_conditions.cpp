#include "core/initial_conditions.h"

#include "core/variables.h"

#include <cmath>

namespace pmagnet {

namespace {

constexpr double kPi = 3.14159265358979323846;

void apply_uniform_plasma(const SimulationConfig& config, const Grid& grid, State& state) {
    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                state.at(Variable::density, i, j, k) = config.initial.density;
                state.at(Variable::temperature, i, j, k) = config.initial.temperature;
                state.at(Variable::vx, i, j, k) = config.initial.vx;
                state.at(Variable::vy, i, j, k) = config.initial.vy;
                state.at(Variable::vz, i, j, k) = config.initial.vz;
                state.at(Variable::bx, i, j, k) = config.initial.bx;
                state.at(Variable::by, i, j, k) = config.initial.by;
                state.at(Variable::bz, i, j, k) = config.initial.bz;
            }
        }
    }
}

void apply_gaussian_laser(const SimulationConfig& config, const Grid& grid, State& state) {
    if (!config.physics.enable_laser_solver || grid.nx() < 3 || grid.ny() < 3 || grid.nz() < 3) {
        return;
    }

    const double center = 0.5 * grid.x_coordinates().back();
    const double waist = config.laser.waist;

    for (std::size_t j = 1; j + 1 < grid.ny(); ++j) {
        for (std::size_t i = 1; i + 1 < grid.nx(); ++i) {
            const double offset = grid.x_coordinates()[i] - center;
            const double amplitude = std::exp(-0.5 * (offset * offset) / (waist * waist));
            state.laser(i, j, 1) = {amplitude, 0.0};
        }
    }
}

void apply_circular_alfven(const SimulationConfig& config, const Grid& grid, State& state) {
    apply_uniform_plasma(config, grid, state);
    const double length = grid.x_coordinates().back();
    const double amplitude = config.initial.perturbation_amplitude;
    const double background_bx = config.initial.background_bx;
    const double phase = config.initial.phase;
    const double density = config.initial.density;
    const double inv_sqrt_density = 1.0 / std::sqrt(density);

    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                const double x = grid.x_coordinates()[i] / length;
                const double angle = 2.0 * kPi * x + phase;
                const double by = amplitude * std::cos(angle);
                const double bz = amplitude * std::sin(angle);
                state.at(Variable::bx, i, j, k) = background_bx;
                state.at(Variable::by, i, j, k) = by;
                state.at(Variable::bz, i, j, k) = bz;
                state.at(Variable::vx, i, j, k) = 0.0;
                state.at(Variable::vy, i, j, k) = -by * inv_sqrt_density;
                state.at(Variable::vz, i, j, k) = -bz * inv_sqrt_density;
            }
        }
    }
}

void apply_orszag_tang(const SimulationConfig& config, const Grid& grid, State& state) {
    apply_uniform_plasma(config, grid, state);
    const double x_length = grid.x_coordinates().back();
    const double y_length = grid.y_coordinates().back();
    const double phase = config.initial.phase;
    const double rho0 = config.initial.orszag_tang_density;
    const double p0 = config.initial.orszag_tang_pressure;
    const double b0 = config.initial.orszag_tang_b0;
    const double temperature = p0 / rho0;

    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                const double x = grid.x_coordinates()[i] / x_length;
                const double y = grid.y_coordinates()[j] / y_length;
                state.at(Variable::density, i, j, k) = rho0;
                state.at(Variable::temperature, i, j, k) = temperature;
                state.at(Variable::vx, i, j, k) = -std::sin(2.0 * kPi * y + phase);
                state.at(Variable::vy, i, j, k) = std::sin(2.0 * kPi * x + phase);
                state.at(Variable::vz, i, j, k) = 0.0;
                state.at(Variable::bx, i, j, k) = -b0 * std::sin(2.0 * kPi * y + phase);
                state.at(Variable::by, i, j, k) = b0 * std::sin(4.0 * kPi * x + phase);
                state.at(Variable::bz, i, j, k) = 0.0;
            }
        }
    }
}

}  // namespace

void apply_initial_conditions(const SimulationConfig& config, const Grid& grid, State& state) {
    switch (config.initial.profile) {
    case InitialProfile::uniform:
        apply_uniform_plasma(config, grid, state);
        break;
    case InitialProfile::circular_alfven:
        apply_circular_alfven(config, grid, state);
        break;
    case InitialProfile::orszag_tang:
        apply_orszag_tang(config, grid, state);
        break;
    case InitialProfile::gaussian_beam:
        apply_uniform_plasma(config, grid, state);
        break;
    }

    if (config.initial.profile == InitialProfile::gaussian_beam || config.physics.enable_laser_solver) {
        apply_gaussian_laser(config, grid, state);
    }
}

}  // namespace pmagnet
