#include "physics/paraxial_solver.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <complex>
#include <vector>

TEST_CASE("cyclic tridiagonal solver preserves simple diagonal system", "[paraxial]") {
    std::vector<std::complex<double>> diagonal = {{2.0, 0.0}, {2.0, 0.0}, {2.0, 0.0}};
    std::vector<std::complex<double>> rhs = {{2.0, 0.0}, {4.0, 0.0}, {6.0, 0.0}};

    pmagnet::physics::ParaxialSolver::solve_tridiagonal({0.0, 0.0}, diagonal, {0.0, 0.0}, rhs);

    REQUIRE(rhs[0].real() == Catch::Approx(1.0));
    REQUIRE(rhs[1].real() == Catch::Approx(2.0));
    REQUIRE(rhs[2].real() == Catch::Approx(3.0));
}
