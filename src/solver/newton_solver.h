#pragma once

#include "core/config.h"
#include "core/grid.h"
#include "core/state.h"
#include "solver/residual_assembler.h"

namespace pmagnet::solver {

struct SolveResult {
    State next_state;
    std::size_t nonlinear_iterations = 0;
    double residual_norm = 0.0;
};

class NewtonSolver {
  public:
    explicit NewtonSolver(const SimulationConfig& config);

    SolveResult solve(const Grid& grid, const State& previous, const State& laser_state) const;

  private:
    SimulationConfig config_;
    ResidualAssembler assembler_;
};

}  // namespace pmagnet::solver
