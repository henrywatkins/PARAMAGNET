#include "solver/newton_solver.h"

#include <Eigen/IterativeLinearSolvers>

namespace pmagnet::solver {

NewtonSolver::NewtonSolver(const SimulationConfig& config) : config_(config), assembler_(config) {}

SolveResult NewtonSolver::solve(const Grid& grid, const State& previous, const State& laser_state) const {
    SolveResult result{State(grid), 0, 0.0};
    State target(grid);
    assembler_.build_target(grid, previous, laser_state, target);

    result.next_state.values() = previous.values();
    result.next_state.laser_values() = laser_state.laser_values();

    for (std::size_t iteration = 0; iteration < config_.solver.max_nonlinear_iterations; ++iteration) {
        const Eigen::VectorXd residual = assembler_.evaluate(result.next_state, target);
        result.residual_norm = residual.norm();
        result.nonlinear_iterations = iteration + 1;
        if (result.residual_norm <= config_.solver.nonlinear_tolerance) {
            break;
        }

        const Eigen::SparseMatrix<double> jacobian = assembler_.identity_jacobian(residual.size());
        Eigen::BiCGSTAB<Eigen::SparseMatrix<double>, Eigen::IncompleteLUT<double>> linear_solver;
        linear_solver.setTolerance(config_.solver.linear_tolerance);
        linear_solver.setMaxIterations(static_cast<int>(config_.solver.max_linear_iterations));
        linear_solver.compute(jacobian);
        const Eigen::VectorXd delta = linear_solver.solve(-residual);
        result.next_state.values() += config_.solver.damping * delta;
    }

    return result;
}

}  // namespace pmagnet::solver
