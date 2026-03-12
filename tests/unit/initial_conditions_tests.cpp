#include "core/config.h"
#include "core/grid.h"
#include "core/initial_conditions.h"
#include "core/state.h"
#include "core/variables.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>

namespace {

constexpr double kPi = 3.14159265358979323846;

}  // namespace

TEST_CASE("circular alfven initializer sets transverse velocity and magnetic field", "[initial]") {
    pmagnet::SimulationConfig config;
    config.mesh.nx = 9;
    config.mesh.ny = 4;
    config.mesh.nz = 3;
    config.mesh.x_length = 1.0;
    config.initial.profile = pmagnet::InitialProfile::circular_alfven;
    config.initial.density = 4.0;
    config.initial.perturbation_amplitude = 0.25;
    config.initial.background_bx = 1.5;
    config.initial.phase = 0.3;
    config.physics.enable_laser_solver = false;

    const pmagnet::Grid grid(config.mesh);
    pmagnet::State state(grid);
    pmagnet::apply_initial_conditions(config, grid, state);

    const std::size_t i = 2;
    const double x = grid.x_coordinates()[i] / grid.x_coordinates().back();
    const double angle = 2.0 * kPi * x + config.initial.phase;
    const double by = config.initial.perturbation_amplitude * std::cos(angle);
    const double bz = config.initial.perturbation_amplitude * std::sin(angle);
    const double scale = 1.0 / std::sqrt(config.initial.density);

    REQUIRE_THAT(state.at(pmagnet::Variable::bx, i, 1, 1), Catch::Matchers::WithinRel(config.initial.background_bx));
    REQUIRE_THAT(state.at(pmagnet::Variable::by, i, 1, 1), Catch::Matchers::WithinRel(by));
    REQUIRE_THAT(state.at(pmagnet::Variable::bz, i, 1, 1), Catch::Matchers::WithinRel(bz));
    REQUIRE_THAT(state.at(pmagnet::Variable::vy, i, 1, 1), Catch::Matchers::WithinRel(-by * scale));
    REQUIRE_THAT(state.at(pmagnet::Variable::vz, i, 1, 1), Catch::Matchers::WithinRel(-bz * scale));
}

TEST_CASE("orszag tang initializer sets canonical velocity and magnetic patterns", "[initial]") {
    pmagnet::SimulationConfig config;
    config.mesh.nx = 9;
    config.mesh.ny = 9;
    config.mesh.nz = 3;
    config.mesh.x_length = 1.0;
    config.mesh.y_length = 1.0;
    config.initial.profile = pmagnet::InitialProfile::orszag_tang;
    config.initial.orszag_tang_density = 0.22104853207207686;
    config.initial.orszag_tang_pressure = 0.13262911924324611;
    config.initial.orszag_tang_b0 = 0.28209479177387814;
    config.initial.phase = 0.0;
    config.physics.enable_laser_solver = false;

    const pmagnet::Grid grid(config.mesh);
    pmagnet::State state(grid);
    pmagnet::apply_initial_conditions(config, grid, state);

    const std::size_t i = 2;
    const std::size_t j = 3;
    const double x = grid.x_coordinates()[i] / grid.x_coordinates().back();
    const double y = grid.y_coordinates()[j] / grid.y_coordinates().back();
    const double expected_vx = -std::sin(2.0 * kPi * y);
    const double expected_vy = std::sin(2.0 * kPi * x);
    const double expected_bx = -config.initial.orszag_tang_b0 * std::sin(2.0 * kPi * y);
    const double expected_by = config.initial.orszag_tang_b0 * std::sin(4.0 * kPi * x);

    REQUIRE_THAT(state.at(pmagnet::Variable::density, i, j, 1),
                 Catch::Matchers::WithinRel(config.initial.orszag_tang_density));
    REQUIRE_THAT(state.at(pmagnet::Variable::temperature, i, j, 1),
                 Catch::Matchers::WithinRel(config.initial.orszag_tang_pressure / config.initial.orszag_tang_density));
    REQUIRE_THAT(state.at(pmagnet::Variable::vx, i, j, 1), Catch::Matchers::WithinRel(expected_vx));
    REQUIRE_THAT(state.at(pmagnet::Variable::vy, i, j, 1), Catch::Matchers::WithinRel(expected_vy));
    REQUIRE_THAT(state.at(pmagnet::Variable::bx, i, j, 1), Catch::Matchers::WithinRel(expected_bx));
    REQUIRE_THAT(state.at(pmagnet::Variable::by, i, j, 1), Catch::Matchers::WithinRel(expected_by));
}

TEST_CASE("gaussian beam initializer seeds laser envelope", "[initial]") {
    pmagnet::SimulationConfig config;
    config.mesh.nx = 17;
    config.mesh.ny = 5;
    config.mesh.nz = 4;
    config.mesh.x_length = 1.0;
    config.initial.profile = pmagnet::InitialProfile::gaussian_beam;
    config.laser.waist = 0.1;
    config.physics.enable_laser_solver = true;

    const pmagnet::Grid grid(config.mesh);
    pmagnet::State state(grid);
    pmagnet::apply_initial_conditions(config, grid, state);

    const std::size_t center_i = config.mesh.nx / 2;
    const double center_intensity = std::norm(state.laser(center_i, 2, 1));
    const double edge_intensity = std::norm(state.laser(1, 2, 1));

    REQUIRE(center_intensity > edge_intensity);
    REQUIRE_THAT(state.at(pmagnet::Variable::density, center_i, 2, 1),
                 Catch::Matchers::WithinRel(config.initial.density));
}
