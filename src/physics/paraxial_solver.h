#pragma once

#include "core/config.h"
#include "core/grid.h"
#include "core/state.h"

#include <complex>
#include <vector>

namespace pmagnet::physics {

class ParaxialSolver {
  public:
    explicit ParaxialSolver(const SimulationConfig& config);

    void advance(const Grid& grid, const SimulationConfig& config, State& state) const;

    static void solve_tridiagonal(std::complex<double> subdiagonal,
                                  std::vector<std::complex<double>>& diagonal,
                                  std::complex<double> superdiagonal,
                                  std::vector<std::complex<double>>& rhs);
    static void solve_cyclic_tridiagonal(std::complex<double> subdiagonal,
                                         std::vector<std::complex<double>>& diagonal,
                                         std::complex<double> superdiagonal,
                                         std::vector<std::complex<double>>& rhs);

  private:
    double tei0_;
    double l0_;
    double wn_;
    double nc_;
    double omega_;
};

}  // namespace pmagnet::physics
