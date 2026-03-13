#include "core/config.h"
#include "core/simulation_runner.h"

#include <H5Cpp.h>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <filesystem>
#include <vector>

namespace {

std::vector<double> read_density_step(H5::H5File& file, hsize_t step, hsize_t nz, hsize_t ny, hsize_t nx) {
    H5::DataSet dataset = file.openDataSet("/fields/density");
    H5::DataSpace file_space = dataset.getSpace();
    const hsize_t offset[4] = {step, 0, 0, 0};
    const hsize_t count[4] = {1, nz, ny, nx};
    file_space.selectHyperslab(H5S_SELECT_SET, count, offset);

    const hsize_t memory_dims[4] = {1, nz, ny, nx};
    H5::DataSpace memory_space(4, memory_dims);
    std::vector<double> values(static_cast<std::size_t>(nz * ny * nx));
    dataset.read(values.data(), H5::PredType::NATIVE_DOUBLE, memory_space, file_space);
    return values;
}

std::vector<double> read_series(H5::H5File& file, const char* path) {
    H5::DataSet dataset = file.openDataSet(path);
    H5::DataSpace space = dataset.getSpace();
    hsize_t dims[1] = {};
    space.getSimpleExtentDims(dims, nullptr);
    std::vector<double> values(static_cast<std::size_t>(dims[0]));
    dataset.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    return values;
}

std::array<double, 3> read_vector_cell(H5::H5File& file,
                                       const char* path,
                                       hsize_t step,
                                       hsize_t k,
                                       hsize_t j,
                                       hsize_t i) {
    H5::DataSet dataset = file.openDataSet(path);
    H5::DataSpace file_space = dataset.getSpace();
    const hsize_t offset[5] = {step, k, j, i, 0};
    const hsize_t count[5] = {1, 1, 1, 1, 3};
    file_space.selectHyperslab(H5S_SELECT_SET, count, offset);

    const hsize_t memory_dims[5] = {1, 1, 1, 1, 3};
    H5::DataSpace memory_space(5, memory_dims);
    std::array<double, 3> values{};
    dataset.read(values.data(), H5::PredType::NATIVE_DOUBLE, memory_space, file_space);
    return values;
}

}  // namespace

TEST_CASE("example testcase configs are valid in dry-run mode", "[integration][cases]") {
    const auto repo_root = std::filesystem::path("..") / "..";
    const std::array<std::filesystem::path, 3> cases = {
        repo_root / "examples/circular_alfven.config",
        repo_root / "examples/orszag_tang.config",
        repo_root / "examples/gaussian_beam.config"};

    for (const auto& path : cases) {
        auto config = pmagnet::load_config(path);
        config.runtime.dry_run = true;
        pmagnet::SimulationRunner runner(std::move(config));
        REQUIRE(runner.run() == 0);
    }
}

TEST_CASE("laser-only mode keeps plasma density unchanged", "[integration][cases]") {
    pmagnet::SimulationConfig config;
    config.physics.enable_plasma_solver = false;
    config.physics.enable_laser_solver = true;
    config.physics.enable_dissipation = false;
    config.initial.profile = pmagnet::InitialProfile::gaussian_beam;
    config.mesh.nx = 8;
    config.mesh.ny = 4;
    config.mesh.nz = 8;
    config.mesh.x_length = 1.0;
    config.mesh.y_length = 1.0;
    config.mesh.z_length = 1.0;
    config.time.steps = 3;
    config.time.output_cadence = 1;
    config.time.period = 1.0;
    config.solver.max_nonlinear_iterations = 2;
    config.solver.max_linear_iterations = 4;
    config.laser.intensity = 1.0e18;
    config.laser.waist = 0.2;
    config.output.output_path = std::filesystem::temp_directory_path() / "pmagnet_laser_only_test.h5";

    pmagnet::SimulationRunner runner(config);
    REQUIRE(runner.run() == 0);

    H5::H5File file(config.output.output_path.string(), H5F_ACC_RDONLY);
    H5::DataSet dataset = file.openDataSet("/fields/density");
    H5::DataSpace space = dataset.getSpace();
    hsize_t dims[4] = {};
    space.getSimpleExtentDims(dims, nullptr);
    REQUIRE(dims[0] == 3);

    const auto step0 = read_density_step(file, 0, dims[1], dims[2], dims[3]);
    const auto step1 = read_density_step(file, 1, dims[1], dims[2], dims[3]);
    const auto step2 = read_density_step(file, 2, dims[1], dims[2], dims[3]);

    REQUIRE(step0 == step1);
    REQUIRE(step1 == step2);
}

TEST_CASE("output cadence writes contiguous records with explicit step mapping", "[integration][cases]") {
    pmagnet::SimulationConfig config;
    config.physics.enable_plasma_solver = false;
    config.physics.enable_laser_solver = true;
    config.physics.enable_dissipation = false;
    config.initial.profile = pmagnet::InitialProfile::gaussian_beam;
    config.mesh.nx = 8;
    config.mesh.ny = 4;
    config.mesh.nz = 8;
    config.mesh.x_length = 1.0;
    config.mesh.y_length = 1.0;
    config.mesh.z_length = 1.0;
    config.time.steps = 6;
    config.time.output_cadence = 2;
    config.time.period = 1.0;
    config.solver.max_nonlinear_iterations = 2;
    config.solver.max_linear_iterations = 4;
    config.laser.intensity = 1.0e18;
    config.laser.waist = 0.2;
    config.output.output_path = std::filesystem::temp_directory_path() / "pmagnet_output_cadence_test.h5";

    pmagnet::SimulationRunner runner(config);
    REQUIRE(runner.run() == 0);

    H5::H5File file(config.output.output_path.string(), H5F_ACC_RDONLY);
    const auto written_steps = read_series(file, "/time/steps");
    const auto written_times = read_series(file, "/time/values");

    REQUIRE(written_steps == std::vector<double>{0.0, 2.0, 4.0, 5.0});
    REQUIRE(written_times.size() == written_steps.size());
}

TEST_CASE("circular alfven case evolves transverse fields over time", "[integration][cases]") {
    pmagnet::SimulationConfig config;
    config.physics.enable_plasma_solver = true;
    config.physics.enable_laser_solver = false;
    config.physics.enable_dissipation = false;
    config.initial.profile = pmagnet::InitialProfile::circular_alfven;
    config.initial.density = 1.0;
    config.initial.perturbation_amplitude = 0.1;
    config.initial.background_bx = 1.0;
    config.mesh.nx = 65;
    config.mesh.ny = 4;
    config.mesh.nz = 4;
    config.mesh.x_length = 1.0;
    config.mesh.y_length = 1.0;
    config.mesh.z_length = 1.0;
    config.boundary.x = pmagnet::BoundaryType::periodic;
    config.time.steps = 6;
    config.time.output_cadence = 1;
    config.time.period = 0.2;
    config.solver.max_nonlinear_iterations = 8;
    config.solver.max_linear_iterations = 16;
    config.output.output_path = std::filesystem::temp_directory_path() / "pmagnet_circular_alfven_test.h5";

    pmagnet::SimulationRunner runner(config);
    REQUIRE(runner.run() == 0);

    H5::H5File file(config.output.output_path.string(), H5F_ACC_RDONLY);
    const auto b0 = read_vector_cell(file, "/fields/magnetic_field", 0, 1, 1, 5);
    const auto b1 = read_vector_cell(file, "/fields/magnetic_field", 1, 1, 1, 5);
    const auto v0 = read_vector_cell(file, "/fields/velocity", 0, 1, 1, 5);
    const auto v1 = read_vector_cell(file, "/fields/velocity", 1, 1, 1, 5);

    REQUIRE(std::abs(b1[1] - b0[1]) > 1.0e-6);
    REQUIRE(std::abs(b1[2] - b0[2]) > 1.0e-6);
    REQUIRE(std::abs(v1[1] - v0[1]) > 1.0e-6);
    REQUIRE(std::abs(v1[2] - v0[2]) > 1.0e-6);
}
