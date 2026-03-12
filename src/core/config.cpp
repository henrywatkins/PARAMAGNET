#include "core/config.h"

#include <boost/property_tree/ini_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace pmagnet {

namespace {

template <typename T>
T get_or(const boost::property_tree::ptree& tree, const std::string& key, T fallback) {
    return tree.get<T>(key, fallback);
}

}  // namespace

BoundaryType boundary_type_from_string(const std::string& value) {
    if (value == "periodic") {
        return BoundaryType::periodic;
    }
    if (value == "reflective") {
        return BoundaryType::reflective;
    }
    if (value == "fixed") {
        return BoundaryType::fixed;
    }
    if (value == "outflow") {
        return BoundaryType::outflow;
    }
    throw std::invalid_argument("Unsupported boundary type: " + value);
}

std::string to_string(BoundaryType value) {
    switch (value) {
    case BoundaryType::periodic:
        return "periodic";
    case BoundaryType::reflective:
        return "reflective";
    case BoundaryType::fixed:
        return "fixed";
    case BoundaryType::outflow:
        return "outflow";
    }
    throw std::invalid_argument("Unsupported boundary enum value");
}

InitialProfile initial_profile_from_string(const std::string& value) {
    if (value == "uniform") {
        return InitialProfile::uniform;
    }
    if (value == "circular_alfven") {
        return InitialProfile::circular_alfven;
    }
    if (value == "orszag_tang") {
        return InitialProfile::orszag_tang;
    }
    if (value == "gaussian_beam") {
        return InitialProfile::gaussian_beam;
    }
    throw std::invalid_argument("Unsupported initial profile: " + value);
}

std::string to_string(InitialProfile value) {
    switch (value) {
    case InitialProfile::uniform:
        return "uniform";
    case InitialProfile::circular_alfven:
        return "circular_alfven";
    case InitialProfile::orszag_tang:
        return "orszag_tang";
    case InitialProfile::gaussian_beam:
        return "gaussian_beam";
    }
    throw std::invalid_argument("Unsupported initial profile enum value");
}

SimulationConfig load_config(const std::filesystem::path& path) {
    boost::property_tree::ptree tree;
    boost::property_tree::ini_parser::read_ini(path.string(), tree);

    SimulationConfig config;
    config.runtime.input_path = path;

    config.physical.reference_density = get_or<double>(tree, "physical.reference_density", config.physical.reference_density);
    config.physical.reference_temperature =
        get_or<double>(tree, "physical.reference_temperature", config.physical.reference_temperature);
    config.physical.ionization = get_or<int>(tree, "physical.ionization", config.physical.ionization);
    config.physical.flux_limiter = get_or<double>(tree, "physical.flux_limiter", config.physical.flux_limiter);

    config.physics.enable_plasma_solver =
        get_or<bool>(tree, "physics.enable_plasma_solver", config.physics.enable_plasma_solver);
    config.physics.enable_laser_solver =
        get_or<bool>(tree, "physics.enable_laser_solver", config.physics.enable_laser_solver);
    config.physics.enable_dissipation =
        get_or<bool>(tree, "physics.enable_dissipation", config.physics.enable_dissipation);

    config.mesh.nx = get_or<std::size_t>(tree, "mesh.nx", config.mesh.nx);
    config.mesh.ny = get_or<std::size_t>(tree, "mesh.ny", config.mesh.ny);
    config.mesh.nz = get_or<std::size_t>(tree, "mesh.nz", config.mesh.nz);
    config.mesh.x_length = get_or<double>(tree, "mesh.x_length", config.mesh.x_length);
    config.mesh.y_length = get_or<double>(tree, "mesh.y_length", config.mesh.y_length);
    config.mesh.z_length = get_or<double>(tree, "mesh.z_length", config.mesh.z_length);

    config.time.steps = get_or<std::size_t>(tree, "time.steps", config.time.steps);
    config.time.period = get_or<double>(tree, "time.period", config.time.period);
    config.time.output_cadence = get_or<std::size_t>(tree, "time.output_cadence", config.time.output_cadence);

    config.solver.nonlinear_tolerance =
        get_or<double>(tree, "solver.nonlinear_tolerance", config.solver.nonlinear_tolerance);
    config.solver.linear_tolerance = get_or<double>(tree, "solver.linear_tolerance", config.solver.linear_tolerance);
    config.solver.max_nonlinear_iterations =
        get_or<std::size_t>(tree, "solver.max_nonlinear_iterations", config.solver.max_nonlinear_iterations);
    config.solver.max_linear_iterations =
        get_or<std::size_t>(tree, "solver.max_linear_iterations", config.solver.max_linear_iterations);
    config.solver.damping = get_or<double>(tree, "solver.damping", config.solver.damping);

    config.laser.wavelength = get_or<double>(tree, "laser.wavelength", config.laser.wavelength);
    config.laser.intensity = get_or<double>(tree, "laser.intensity", config.laser.intensity);
    config.laser.polarization_cosine =
        get_or<double>(tree, "laser.polarization_cosine", config.laser.polarization_cosine);
    config.laser.waist = get_or<double>(tree, "laser.waist", config.laser.waist);

    config.boundary.x =
        boundary_type_from_string(get_or<std::string>(tree, "boundary.x", to_string(config.boundary.x)));
    config.boundary.y =
        boundary_type_from_string(get_or<std::string>(tree, "boundary.y", to_string(config.boundary.y)));
    config.boundary.z =
        boundary_type_from_string(get_or<std::string>(tree, "boundary.z", to_string(config.boundary.z)));

    config.output.output_path =
        get_or<std::string>(tree, "output.output_path", config.output.output_path.string());
    config.output.write_laser_complex =
        get_or<bool>(tree, "output.write_laser_complex", config.output.write_laser_complex);

    config.initial.density = get_or<double>(tree, "initial.density", config.initial.density);
    config.initial.temperature = get_or<double>(tree, "initial.temperature", config.initial.temperature);
    config.initial.vx = get_or<double>(tree, "initial.vx", config.initial.vx);
    config.initial.vy = get_or<double>(tree, "initial.vy", config.initial.vy);
    config.initial.vz = get_or<double>(tree, "initial.vz", config.initial.vz);
    config.initial.bx = get_or<double>(tree, "initial.bx", config.initial.bx);
    config.initial.by = get_or<double>(tree, "initial.by", config.initial.by);
    config.initial.bz = get_or<double>(tree, "initial.bz", config.initial.bz);
    config.initial.profile =
        initial_profile_from_string(get_or<std::string>(tree, "initial.profile", to_string(config.initial.profile)));
    config.initial.perturbation_amplitude =
        get_or<double>(tree, "initial.perturbation_amplitude", config.initial.perturbation_amplitude);
    config.initial.background_bx = get_or<double>(tree, "initial.background_bx", config.initial.background_bx);
    config.initial.phase = get_or<double>(tree, "initial.phase", config.initial.phase);
    config.initial.orszag_tang_density =
        get_or<double>(tree, "initial.orszag_tang_density", config.initial.orszag_tang_density);
    config.initial.orszag_tang_pressure =
        get_or<double>(tree, "initial.orszag_tang_pressure", config.initial.orszag_tang_pressure);
    config.initial.orszag_tang_b0 = get_or<double>(tree, "initial.orszag_tang_b0", config.initial.orszag_tang_b0);

    if (const auto metadata_section = tree.get_child_optional("metadata")) {
        for (const auto& [key, value] : *metadata_section) {
            config.metadata[key] = value.get_value<std::string>();
        }
    }

    validate_config(config);
    return config;
}

void validate_config(const SimulationConfig& config) {
    if (config.mesh.nx < 3 || config.mesh.ny < 3 || config.mesh.nz < 3) {
        throw std::invalid_argument("Mesh dimensions must be at least 3 in every direction");
    }
    if (config.time.steps == 0) {
        throw std::invalid_argument("time.steps must be positive");
    }
    if (config.time.steps < 2) {
        throw std::invalid_argument("time.steps must be at least 2");
    }
    if (config.time.output_cadence == 0) {
        throw std::invalid_argument("time.output_cadence must be positive");
    }
    if (config.physical.ionization < 1 || config.physical.ionization > 8) {
        throw std::invalid_argument("physical.ionization must be in the supported range [1, 8]");
    }
    if (config.physical.reference_density <= 0.0 || config.physical.reference_temperature <= 0.0) {
        throw std::invalid_argument("Physical reference values must be positive");
    }
    if (!config.physics.enable_plasma_solver && !config.physics.enable_laser_solver) {
        throw std::invalid_argument("At least one solver must be enabled");
    }
    if (config.laser.wavelength <= 0.0 || config.laser.intensity < 0.0 || config.laser.waist <= 0.0) {
        throw std::invalid_argument("Laser parameters must be positive");
    }
    if (config.mesh.x_length <= 0.0 || config.mesh.y_length <= 0.0 || config.mesh.z_length <= 0.0) {
        throw std::invalid_argument("Mesh lengths must be positive");
    }
    if (config.initial.density <= 0.0 || config.initial.temperature <= 0.0) {
        throw std::invalid_argument("Initial density and temperature must be positive");
    }
    if (config.initial.perturbation_amplitude < 0.0) {
        throw std::invalid_argument("initial.perturbation_amplitude must be non-negative");
    }
    if (config.initial.orszag_tang_density <= 0.0 || config.initial.orszag_tang_pressure <= 0.0) {
        throw std::invalid_argument("Orszag-Tang density and pressure must be positive");
    }
}

std::string serialize_config(const SimulationConfig& config) {
    std::ostringstream stream;
    stream << std::setprecision(16);
    stream << "[physical]\n";
    stream << "reference_density=" << config.physical.reference_density << "\n";
    stream << "reference_temperature=" << config.physical.reference_temperature << "\n";
    stream << "ionization=" << config.physical.ionization << "\n";
    stream << "flux_limiter=" << config.physical.flux_limiter << "\n\n";

    stream << "[physics]\n";
    stream << "enable_plasma_solver=" << (config.physics.enable_plasma_solver ? "true" : "false") << "\n";
    stream << "enable_laser_solver=" << (config.physics.enable_laser_solver ? "true" : "false") << "\n";
    stream << "enable_dissipation=" << (config.physics.enable_dissipation ? "true" : "false") << "\n\n";

    stream << "[mesh]\n";
    stream << "nx=" << config.mesh.nx << "\n";
    stream << "ny=" << config.mesh.ny << "\n";
    stream << "nz=" << config.mesh.nz << "\n";
    stream << "x_length=" << config.mesh.x_length << "\n";
    stream << "y_length=" << config.mesh.y_length << "\n";
    stream << "z_length=" << config.mesh.z_length << "\n\n";

    stream << "[time]\n";
    stream << "steps=" << config.time.steps << "\n";
    stream << "period=" << config.time.period << "\n";
    stream << "output_cadence=" << config.time.output_cadence << "\n\n";

    stream << "[solver]\n";
    stream << "nonlinear_tolerance=" << config.solver.nonlinear_tolerance << "\n";
    stream << "linear_tolerance=" << config.solver.linear_tolerance << "\n";
    stream << "max_nonlinear_iterations=" << config.solver.max_nonlinear_iterations << "\n";
    stream << "max_linear_iterations=" << config.solver.max_linear_iterations << "\n";
    stream << "damping=" << config.solver.damping << "\n\n";

    stream << "[laser]\n";
    stream << "wavelength=" << config.laser.wavelength << "\n";
    stream << "intensity=" << config.laser.intensity << "\n";
    stream << "polarization_cosine=" << config.laser.polarization_cosine << "\n";
    stream << "waist=" << config.laser.waist << "\n\n";

    stream << "[boundary]\n";
    stream << "x=" << to_string(config.boundary.x) << "\n";
    stream << "y=" << to_string(config.boundary.y) << "\n";
    stream << "z=" << to_string(config.boundary.z) << "\n\n";

    stream << "[output]\n";
    stream << "output_path=" << config.output.output_path.string() << "\n";
    stream << "write_laser_complex=" << (config.output.write_laser_complex ? "true" : "false") << "\n\n";

    stream << "[initial]\n";
    stream << "density=" << config.initial.density << "\n";
    stream << "temperature=" << config.initial.temperature << "\n";
    stream << "vx=" << config.initial.vx << "\n";
    stream << "vy=" << config.initial.vy << "\n";
    stream << "vz=" << config.initial.vz << "\n";
    stream << "bx=" << config.initial.bx << "\n";
    stream << "by=" << config.initial.by << "\n";
    stream << "bz=" << config.initial.bz << "\n";
    stream << "profile=" << to_string(config.initial.profile) << "\n";
    stream << "perturbation_amplitude=" << config.initial.perturbation_amplitude << "\n";
    stream << "background_bx=" << config.initial.background_bx << "\n";
    stream << "phase=" << config.initial.phase << "\n";
    stream << "orszag_tang_density=" << config.initial.orszag_tang_density << "\n";
    stream << "orszag_tang_pressure=" << config.initial.orszag_tang_pressure << "\n";
    stream << "orszag_tang_b0=" << config.initial.orszag_tang_b0 << "\n";

    if (!config.metadata.empty()) {
        stream << "\n[metadata]\n";
        for (const auto& [key, value] : config.metadata) {
            stream << key << "=" << value << "\n";
        }
    }
    return stream.str();
}

}  // namespace pmagnet
