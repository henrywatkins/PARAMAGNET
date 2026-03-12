#pragma once

#include <cstddef>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace pmagnet {

enum class BoundaryType {
    periodic,
    reflective,
    fixed,
    outflow
};

enum class InitialProfile {
    uniform,
    circular_alfven,
    orszag_tang,
    gaussian_beam
};

struct PhysicalConfig {
    double reference_density = 1.0e26;
    double reference_temperature = 20.0 * 1.6e-19;
    int ionization = 1;
    double flux_limiter = 0.06;
};

struct PhysicsConfig {
    bool enable_plasma_solver = true;
    bool enable_laser_solver = true;
    bool enable_dissipation = true;
};

struct MeshConfig {
    std::size_t nx = 64;
    std::size_t ny = 4;
    std::size_t nz = 128;
    double x_length = 1.0e-3;
    double y_length = 0.01e-3;
    double z_length = 2.0e-3;
};

struct TimeConfig {
    std::size_t steps = 5000;
    double period = 0.5e-9;
    std::size_t output_cadence = 50;
};

struct SolverConfig {
    double nonlinear_tolerance = 1.0e-9;
    double linear_tolerance = 1.0e-10;
    std::size_t max_nonlinear_iterations = 50;
    std::size_t max_linear_iterations = 500;
    double damping = 1.0;
};

struct LaserConfig {
    double wavelength = 1.0e-6;
    double intensity = 1.0e18;
    double polarization_cosine = 1.0;
    double waist = 400.0e-6 / 2.35;
};

struct BoundaryConfig {
    BoundaryType x = BoundaryType::periodic;
    BoundaryType y = BoundaryType::periodic;
    BoundaryType z = BoundaryType::outflow;
};

struct OutputConfig {
    std::filesystem::path output_path = "output/pmagnet.h5";
    bool write_laser_complex = false;
    std::vector<std::string> fields = {"density", "temperature", "bx", "by", "bz", "laser_intensity"};
};

struct InitialConditionConfig {
    InitialProfile profile = InitialProfile::uniform;
    double density = 1.0;
    double temperature = 1.0;
    double vx = 0.0;
    double vy = 0.0;
    double vz = 0.0;
    double bx = 0.0;
    double by = 0.0;
    double bz = 0.0;
    double perturbation_amplitude = 0.1;
    double background_bx = 1.0;
    double phase = 0.0;
    double orszag_tang_density = 0.22104853207207686;
    double orszag_tang_pressure = 0.13262911924324611;
    double orszag_tang_b0 = 0.28209479177387814;
};

struct RuntimeConfig {
    std::size_t threads = 0;
    bool dry_run = false;
    bool validate_only = false;
    std::filesystem::path input_path;
};

struct SimulationConfig {
    PhysicalConfig physical;
    PhysicsConfig physics;
    MeshConfig mesh;
    TimeConfig time;
    SolverConfig solver;
    LaserConfig laser;
    BoundaryConfig boundary;
    OutputConfig output;
    InitialConditionConfig initial;
    RuntimeConfig runtime;
    std::map<std::string, std::string> metadata;
};

SimulationConfig load_config(const std::filesystem::path& path);
void validate_config(const SimulationConfig& config);
std::string serialize_config(const SimulationConfig& config);
BoundaryType boundary_type_from_string(const std::string& value);
std::string to_string(BoundaryType value);
InitialProfile initial_profile_from_string(const std::string& value);
std::string to_string(InitialProfile value);

}  // namespace pmagnet
