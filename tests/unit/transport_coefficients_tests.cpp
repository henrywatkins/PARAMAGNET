#include "physics/transport_coefficients.h"

#include <catch2/catch_test_macros.hpp>

TEST_CASE("transport coefficients produce stable values for default ionization", "[transport]") {
    const double chi = 0.5;

    REQUIRE(pmagnet::physics::alpha_para(chi, 1) > 0.0);
    REQUIRE(pmagnet::physics::beta_para(chi, 1) > 0.0);
    REQUIRE(pmagnet::physics::kappa_para(chi, 1) > 0.0);
    REQUIRE(pmagnet::physics::alpha_perp(chi, 1) > 0.0);
}
