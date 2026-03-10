#pragma once

#include "core/config.h"
#include "core/grid.h"
#include "core/state.h"

#include <Eigen/SparseCore>

namespace pmagnet::solver {

class ResidualAssembler {
  public:
    explicit ResidualAssembler(const SimulationConfig& config);

    void build_target(const Grid& grid, const State& previous, const State& laser_state, State& target) const;
    Eigen::VectorXd evaluate(const State& current, const State& target) const;
    Eigen::SparseMatrix<double> identity_jacobian(Eigen::Index size) const;

  private:
    SimulationConfig config_;
    double ib_constant_;
};

}  // namespace pmagnet::solver
