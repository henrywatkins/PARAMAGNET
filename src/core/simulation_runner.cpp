#include "core/simulation_runner.h"

#include "core/grid.h"
#include "core/initial_conditions.h"
#include "core/state.h"
#include "io/hdf5_writer.h"
#include "physics/paraxial_solver.h"
#include "solver/newton_solver.h"

#include <chrono>
#include <filesystem>
#include <iostream>
#include <utility>

#ifdef PMAGNET_USE_OPENMP
#include <omp.h>
#endif

namespace pmagnet {

SimulationRunner::SimulationRunner(SimulationConfig config) : config_(std::move(config)) {}

int SimulationRunner::run() const {
#ifdef PMAGNET_USE_OPENMP
    if (config_.runtime.threads > 0) {
        omp_set_num_threads(static_cast<int>(config_.runtime.threads));
    }
#endif

    const Grid grid(config_.mesh);
    State current(grid);
    apply_initial_conditions(config_, grid, current);

    if (config_.runtime.dry_run || config_.runtime.validate_only) {
        std::cout << "Config valid for mesh " << grid.nx() << "x" << grid.ny() << "x" << grid.nz()
                  << " and " << config_.time.steps << " steps\n";
        return 0;
    }

    if (!config_.output.output_path.parent_path().empty()) {
        std::filesystem::create_directories(config_.output.output_path.parent_path());
    }

    io::Hdf5RunWriter writer(config_.output.output_path, config_, grid);
    physics::ParaxialSolver paraxial_solver(config_);
    solver::NewtonSolver newton_solver(config_);

    solver::SolveResult initial_result{State(grid), 0, 0.0};
    initial_result.next_state.values() = current.values();
    initial_result.next_state.laser_values() = current.laser_values();
    writer.write_timestep(0, 0.0, current, initial_result);

    const double dt = config_.time.period / static_cast<double>(config_.time.steps - 1);

    for (std::size_t step = 1; step < config_.time.steps; ++step) {
        State laser_state = current;
        auto start = std::chrono::steady_clock::now();
        if (config_.physics.enable_laser_solver) {
            paraxial_solver.advance(grid, config_, laser_state);
        }

        solver::SolveResult result{State(grid), 0, 0.0};
        if (config_.physics.enable_plasma_solver) {
            result = newton_solver.solve(grid, current, laser_state);
        } else {
            result.next_state.values() = current.values();
            result.next_state.laser_values() = laser_state.laser_values();
            result.nonlinear_iterations = 0;
            result.residual_norm = 0.0;
        }
        auto stop = std::chrono::steady_clock::now();

        current = result.next_state;

        if (step % config_.time.output_cadence == 0 || step + 1 == config_.time.steps) {
            writer.write_timestep(step, dt * static_cast<double>(step), current, result);
        }

        const auto elapsed = std::chrono::duration<double>(stop - start).count();
        std::cout << "step=" << step << " residual=" << result.residual_norm
                  << " nonlinear_iterations=" << result.nonlinear_iterations
                  << " wall_time_seconds=" << elapsed << '\n';
    }

    return 0;
}

}  // namespace pmagnet
