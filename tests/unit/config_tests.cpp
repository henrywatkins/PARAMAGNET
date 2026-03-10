#include "core/config.h"

#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>

TEST_CASE("config parser loads ini input", "[config]") {
    const auto path = std::filesystem::temp_directory_path() / "pmagnet_config_test.ini";
    std::ofstream stream(path);
    stream << "[mesh]\n";
    stream << "nx=8\nny=4\nnz=6\n";
    stream << "[time]\nsteps=10\noutput_cadence=2\nperiod=1.0e-9\n";
    stream << "[boundary]\nx=periodic\ny=reflective\nz=outflow\n";
    stream.close();

    const auto config = pmagnet::load_config(path);

    REQUIRE(config.mesh.nx == 8);
    REQUIRE(config.mesh.ny == 4);
    REQUIRE(config.mesh.nz == 6);
    REQUIRE(config.time.steps == 10);
    REQUIRE(config.boundary.y == pmagnet::BoundaryType::reflective);
}

TEST_CASE("config validation rejects invalid ionization", "[config]") {
    pmagnet::SimulationConfig config;
    config.physical.ionization = 9;
    REQUIRE_THROWS_AS(pmagnet::validate_config(config), std::invalid_argument);
}
