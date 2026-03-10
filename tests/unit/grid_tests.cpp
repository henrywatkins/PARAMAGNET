#include "core/grid.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

TEST_CASE("grid computes spacing and flattening", "[grid]") {
    pmagnet::MeshConfig mesh;
    mesh.nx = 5;
    mesh.ny = 3;
    mesh.nz = 4;
    mesh.x_length = 4.0;
    mesh.y_length = 2.0;
    mesh.z_length = 3.0;

    const pmagnet::Grid grid(mesh);

    REQUIRE(grid.dx() == Catch::Approx(1.0));
    REQUIRE(grid.dy() == Catch::Approx(1.0));
    REQUIRE(grid.dz() == Catch::Approx(1.0));
    REQUIRE(grid.flatten(2, 1, 1) == 22);
}
