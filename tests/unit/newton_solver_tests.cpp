#include "core/grid.h"
#include "core/state.h"
#include "solver/newton_solver.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <complex>

namespace {

void initialize_uniform_plasma(const pmagnet::Grid& grid, pmagnet::State& state) {
    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                state.at(pmagnet::Variable::density, i, j, k) = 1.0;
                state.at(pmagnet::Variable::temperature, i, j, k) = 1.0;
            }
        }
    }
}

pmagnet::SimulationConfig make_solver_config() {
    pmagnet::SimulationConfig config;
    config.mesh.nx = 3;
    config.mesh.ny = 3;
    config.mesh.nz = 3;
    config.time.steps = 2;
    config.time.period = 1.0e-9;
    config.physics.enable_dissipation = true;
    config.solver.nonlinear_tolerance = 1.0e-12;
    config.solver.linear_tolerance = 1.0e-12;
    config.solver.max_nonlinear_iterations = 8;
    config.solver.max_linear_iterations = 100;
    return config;
}

} // namespace

TEST_CASE("newton solver converges with jfnk gmres", "[solver]") {
    const auto config = make_solver_config();
    const pmagnet::Grid grid(config.mesh);
    pmagnet::State previous(grid);
    pmagnet::State laser_state(grid);
    initialize_uniform_plasma(grid, previous);
    laser_state.laser_values().setConstant(std::complex<double>(1.0, 0.0));

    const auto initial_values = previous.values();
    const pmagnet::solver::NewtonSolver solver(config);
    const auto result = solver.solve(grid, previous, laser_state);

    REQUIRE(result.nonlinear_iterations >= 1);
    REQUIRE(result.residual_norm <= config.solver.nonlinear_tolerance);
    REQUIRE((result.next_state.values() - initial_values).norm() > 0.0);
}

TEST_CASE("newton solver backtracks when damping is too large", "[solver]") {
    auto config = make_solver_config();
    config.solver.damping = 256.0;

    const pmagnet::Grid grid(config.mesh);
    pmagnet::State previous(grid);
    pmagnet::State laser_state(grid);
    initialize_uniform_plasma(grid, previous);
    laser_state.laser_values().setConstant(std::complex<double>(1.0, 0.0));

    const pmagnet::solver::NewtonSolver solver(config);
    const auto result = solver.solve(grid, previous, laser_state);

    REQUIRE(result.nonlinear_iterations >= 1);
    REQUIRE(result.residual_norm <= config.solver.nonlinear_tolerance);
}

TEST_CASE("newton solver remains finite with zero gmres iteration budget", "[solver]") {
    auto config = make_solver_config();
    config.solver.max_linear_iterations = 0;

    const pmagnet::Grid grid(config.mesh);
    pmagnet::State previous(grid);
    pmagnet::State laser_state(grid);
    initialize_uniform_plasma(grid, previous);
    laser_state.laser_values().setConstant(std::complex<double>(1.0, 0.0));

    const pmagnet::solver::NewtonSolver solver(config);
    const auto result = solver.solve(grid, previous, laser_state);

    REQUIRE(result.nonlinear_iterations >= 1);
    REQUIRE(result.nonlinear_iterations <= config.solver.max_nonlinear_iterations);
    REQUIRE(std::isfinite(result.residual_norm));
    REQUIRE(result.next_state.values().allFinite());
}
