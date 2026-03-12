#include "physics/paraxial_solver.h"

#include "core/variables.h"

#include <cmath>
#include <stdexcept>

namespace pmagnet::physics {

namespace {

constexpr double kElectronMass = 9.1e-31;
constexpr double kPi = 3.14159265358979323846;
constexpr double kSpeedOfLight = 3.0e8;

} // namespace

ParaxialSolver::ParaxialSolver(const SimulationConfig& config) {
    const double temperature = config.physical.reference_temperature;
    const double density = config.physical.reference_density;
    const int ionization = config.physical.ionization;
    const double coulog = 24.0 - std::log(std::sqrt(density / 1.0e6) * 1.6e-19 / temperature);
    tei0_ =
        5.3e39 * std::pow(temperature, 1.5) / density / static_cast<double>(ionization) / coulog;
    l0_ = tei0_ * std::sqrt(2.0 * temperature / kElectronMass);
    omega_ = 2.0 * kPi * kSpeedOfLight / config.laser.wavelength;
    wn_ = 2.0 * kPi * l0_ / config.laser.wavelength;
    nc_ = omega_ * omega_ * kPi * 1.0e-4 / density;
}

void ParaxialSolver::advance(const Grid& grid, const SimulationConfig& config, State& state) const {
    if (grid.nx() < 3 || grid.ny() < 3 || grid.nz() < 3) {
        throw std::invalid_argument("Grid must have interior cells for paraxial solve");
    }

    for (std::size_t k = 1; k + 1 < grid.nz(); ++k) {
        for (std::size_t i = 0; i < grid.nx(); ++i) {
            state.laser(i, 0, k) = state.laser(i, grid.ny() - 2, k);
            state.laser(i, grid.ny() - 1, k) = state.laser(i, 1, k);
        }

        const std::complex<double> a2(grid.dz() / (grid.dx() * grid.dx()), 0.0);
        const std::complex<double> a4(-grid.dz() / (grid.dy() * grid.dy()), 0.0);

        for (std::size_t j = 1; j + 1 < grid.ny(); ++j) {
            std::vector<std::complex<double>> diagonal(grid.nx() - 2);
            std::vector<std::complex<double>> rhs(grid.nx() - 2);
            for (std::size_t i = 1; i + 1 < grid.nx(); ++i) {
                const double density = state.at(Variable::density, i, j, k);
                const double temperature = state.at(Variable::temperature, i, j, k);
                const double re1 = -2.0 * grid.dz() / (grid.dx() * grid.dx()) +
                                   wn_ * wn_ * grid.dz() * 0.5 * (1.0 - density) / nc_;
                const double collisional_term =
                    config.physics.enable_dissipation
                        ? wn_ * wn_ * grid.dz() * 0.5 * density * density /
                              (nc_ * omega_ * tei0_ * std::pow(temperature, 1.5))
                        : 0.0;
                const double im1 = 4.0 * wn_ + collisional_term;
                const double re2 = 2.0 * grid.dz() / (grid.dy() * grid.dy()) -
                                   wn_ * wn_ * grid.dz() * 0.5 * (1.0 - density) / nc_;
                const double im2 = 4.0 * wn_ - collisional_term;
                diagonal[i - 1] = {re1, im1};
                rhs[i - 1] = a4 * (state.laser(i, j + 1, k) + state.laser(i, j - 1, k)) +
                             std::complex<double>(re2, im2) * state.laser(i, j, k);
            }
            solve_cyclic_tridiagonal(a2, diagonal, a2, rhs);
            for (std::size_t i = 1; i + 1 < grid.nx(); ++i) {
                state.laser(i, j, k + 1) = rhs[i - 1];
            }
        }

        for (std::size_t j = 0; j < grid.ny(); ++j) {
            state.laser(0, j, k + 1) = state.laser(grid.nx() - 2, j, k + 1);
            state.laser(grid.nx() - 1, j, k + 1) = state.laser(1, j, k + 1);
        }

        const std::complex<double> b2(grid.dz() / (grid.dy() * grid.dy()), 0.0);
        const std::complex<double> b4(-grid.dz() / (grid.dx() * grid.dx()), 0.0);
        for (std::size_t i = 1; i + 1 < grid.nx(); ++i) {
            std::vector<std::complex<double>> diagonal(grid.ny() - 2);
            std::vector<std::complex<double>> rhs(grid.ny() - 2);
            for (std::size_t j = 1; j + 1 < grid.ny(); ++j) {
                const double density = state.at(Variable::density, i, j, k);
                const double temperature = state.at(Variable::temperature, i, j, k);
                const double re1 = -2.0 * grid.dz() / (grid.dy() * grid.dy()) +
                                   wn_ * wn_ * grid.dz() * 0.5 * (1.0 - density) / nc_;
                const double collisional_term =
                    config.physics.enable_dissipation
                        ? wn_ * wn_ * grid.dz() * 0.5 * density * density /
                              (nc_ * omega_ * tei0_ * std::pow(temperature, 1.5))
                        : 0.0;
                const double im1 = 4.0 * wn_ + collisional_term;
                const double re2 = 2.0 * grid.dz() / (grid.dx() * grid.dx()) -
                                   wn_ * wn_ * grid.dz() * 0.5 * (1.0 - density) / nc_;
                const double im2 = 4.0 * wn_ - collisional_term;
                diagonal[j - 1] = {re1, im1};
                rhs[j - 1] = b4 * (state.laser(i + 1, j, k + 1) + state.laser(i - 1, j, k + 1)) +
                             std::complex<double>(re2, im2) * state.laser(i, j, k + 1);
            }
            solve_cyclic_tridiagonal(b2, diagonal, b2, rhs);
            for (std::size_t j = 1; j + 1 < grid.ny(); ++j) {
                state.laser(i, j, k + 1) = rhs[j - 1];
            }
        }
    }
}

void ParaxialSolver::solve_tridiagonal(std::complex<double> subdiagonal,
                                       std::vector<std::complex<double>>& diagonal,
                                       std::complex<double> superdiagonal,
                                       std::vector<std::complex<double>>& rhs) {
    std::vector<std::complex<double>> forward(diagonal.size());
    std::vector<std::complex<double>> reduced(rhs.size());
    forward[0] = diagonal[0];
    reduced[0] = rhs[0] / diagonal[0];

    for (std::size_t i = 1; i < diagonal.size(); ++i) {
        forward[i] = diagonal[i] - subdiagonal * superdiagonal / forward[i - 1];
        reduced[i] = (rhs[i] - subdiagonal * reduced[i - 1]) / forward[i];
    }

    rhs.back() = reduced.back();
    for (std::size_t i = diagonal.size() - 1; i-- > 0;) {
        rhs[i] = reduced[i] - superdiagonal * rhs[i + 1] / forward[i];
    }
}

void ParaxialSolver::solve_cyclic_tridiagonal(std::complex<double> subdiagonal,
                                              std::vector<std::complex<double>>& diagonal,
                                              std::complex<double> superdiagonal,
                                              std::vector<std::complex<double>>& rhs) {
    std::vector<std::complex<double>> diag = diagonal;
    std::vector<std::complex<double>> first_rhs = rhs;
    const std::complex<double> gamma =
        std::abs(rhs.front()) < 1.0e-12 ? std::complex<double>(1.0, 0.0) : rhs.front();
    diag.front() += gamma;
    diag.back() += superdiagonal * subdiagonal / gamma;

    solve_tridiagonal(subdiagonal, diag, superdiagonal, first_rhs);

    std::vector<std::complex<double>> correction(diagonal.size(), {0.0, 0.0});
    correction.front() = gamma;
    correction.back() = superdiagonal;

    solve_tridiagonal(subdiagonal, diag, superdiagonal, correction);
    const std::complex<double> numerator =
        first_rhs.front() + subdiagonal * first_rhs.back() / gamma;
    const std::complex<double> denominator =
        1.0 + correction.front() + subdiagonal * correction.back() / gamma;
    const std::complex<double> factor = numerator / denominator;

    for (std::size_t i = 0; i < rhs.size(); ++i) {
        rhs[i] = first_rhs[i] - factor * correction[i];
    }
}

} // namespace pmagnet::physics
