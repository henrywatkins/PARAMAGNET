#include "physics/transport_coefficients.h"

#include <cmath>
#include <stdexcept>

namespace pmagnet::physics {

namespace {

constexpr double kBraginskii = 1.33;

constexpr std::array<std::array<double, 10>, 8> kAlphaValues = {{
    {{0.5061, 1.37, 3.03, 2.77, 6.72, 2.66e2, 2.53, 3.28e3, 3.46e3, 3.66e2}},
    {{0.4295, 1.58, 3.21, 2.78, 6.70, 4.91e2, 2.53, 3.72e3, 6.69e3, 5.54e2}},
    {{0.3950, 1.68, 3.17, 2.78, 6.47, 6.30e2, 2.53, 3.79e3, 8.99e3, 6.75e2}},
    {{0.3750, 1.74, 3.15, 2.78, 6.37, 7.06e2, 2.53, 3.67e3, 1.02e4, 7.35e2}},
    {{0.3618, 1.78, 3.14, 2.78, 6.33, 7.23e2, 2.53, 3.37e3, 1.06e4, 7.44e2}},
    {{0.3524, 1.80, 3.13, 2.79, 6.29, 7.57e2, 2.53, 3.28e3, 1.11e4, 7.69e2}},
    {{0.3453, 1.82, 3.12, 2.79, 6.26, 7.94e2, 2.53, 3.25e3, 1.17e4, 7.93e2}},
    {{0.3399, 1.84, 3.11, 2.79, 6.23, 8.17e2, 2.53, 3.20e3, 1.2e4, 8.25e2}},
}};

constexpr std::array<std::array<double, 11>, 8> kBetaValues = {{
    {{0.7029, 1.05e3, 6.33, 3.71e3, 4.11e3, 5.15e2, 2.54, 1.5, 2.87, 3.27, 7.09}},
    {{0.9054, 1.38e3, 6.33, 3.8e3, 7.05e3, 6.42e3, 4.40, 1.5, 2.43, 5.18, 9.34}},
    {{1.018, 1.55e3, 6.33, 3.8e3, 8.75e3, 6.9e2, 3.77, 1.5, 1.46, 4.34, 8.65}},
    {{1.092, 1.64e3, 6.33, 3.74e3, 9.73e3, 7.07e2, 3.43, 1.5, 1.06, 3.92, 8.27}},
    {{1.146, 1.71e3, 6.33, 3.72e3, 1.07e4, 7.31e2, 3.2, 1.5, 0.848, 3.66, 8.02}},
    {{1.186, 1.74e3, 6.33, 3.64e3, 1.11e4, 7.35e2, 3.05, 1.5, 0.718, 3.38, 7.83}},
    {{1.218, 1.73e3, 6.33, 3.53e3, 1.13e4, 7.29e2, 2.92, 1.5, 0.629, 3.33, 7.68}},
    {{1.244, 1.79e3, 6.33, 3.57e3, 1.17e4, 7.34e2, 2.82, 1.5, 0.565, 3.21, 7.55}},
}};

constexpr std::array<std::array<double, 11>, 8> kKappaValues = {{
    {{3.203, 6.18, 4.66, 1.93, 2.31, 5.35, 4.01, 2.5, 0.661, 0.931, 2.5}},
    {{4.931, 9.3, 3.96, 1.89, 3.78, 7.78, 2.46, 2.5, 0.156, 0.398, 1.71}},
    {{6.115, 11, 3.72, 1.66, 4.76, 8.88, 1.13, 2.5, 0.0442, 0.175, 1.05}},
    {{6.995, 9.14, 3.6, 1.31, 4.63, 8.8, 0.628, 2.5, 0.018, 0.101, 0.775}},
    {{7.68, 8.6, 3.53, 1.12, 4.62, 8.8, 0.418, 2.5, 0.00963, 0.0702, 0.646}},
    {{8.231, 8.57, 3.49, 1.04, 4.83, 8.96, 0.319, 2.5, 0.00625, 0.0551, 0.578}},
    {{8.685, 8.84, 3.49, 1.02, 5.19, 9.24, 0.268, 2.5, 0.00461, 0.0465, 0.539}},
    {{9.067, 7.93, 3.43, 0.875, 4.74, 8.84, 0.238, 2.5, 0.00371, 0.041, 0.515}},
}};

const auto& alpha_row(int ionization) {
    return kAlphaValues.at(static_cast<std::size_t>(ionization - 1));
}

const auto& beta_row(int ionization) {
    return kBetaValues.at(static_cast<std::size_t>(ionization - 1));
}

const auto& kappa_row(int ionization) {
    return kKappaValues.at(static_cast<std::size_t>(ionization - 1));
}

}  // namespace

double alpha_para(double, int ionization) {
    return alpha_row(ionization)[0] / kBraginskii;
}

double alpha_perp(double chi, int ionization) {
    const auto& row = alpha_row(ionization);
    return (1.0 - (row[2] * chi + row[1]) / (chi * chi + row[4] * chi + row[3])) / kBraginskii;
}

double alpha_wedge(double chi, int ionization) {
    const auto& row = alpha_row(ionization);
    return -chi * (row[6] * chi + row[5]) /
           std::pow(chi * chi * chi + row[9] * chi * chi + row[8] * chi + row[7], 2.0 / 3.0) /
           kBraginskii;
}

double beta_para(double, int ionization) {
    return beta_row(ionization)[0];
}

double beta_perp(double chi, int ionization) {
    const auto& row = beta_row(ionization);
    return (row[2] * chi + row[1]) / std::pow(chi * chi * chi + row[5] * chi * chi + row[4] * chi + row[3], 8.0 / 9.0);
}

double beta_wedge(double chi, int ionization) {
    const auto& row = beta_row(ionization);
    return chi * (row[7] * chi + row[6]) / (chi * chi * chi + row[10] * chi * chi + row[9] * chi + row[8]);
}

double kappa_para(double, int ionization) {
    return kBraginskii * kappa_row(ionization)[0];
}

double kappa_perp(double chi, int ionization) {
    const auto& row = kappa_row(ionization);
    return kBraginskii * (row[2] * chi + row[1]) / (chi * chi * chi + row[5] * chi * chi + row[4] * chi + row[3]);
}

double kappa_wedge(double chi, int ionization) {
    const auto& row = kappa_row(ionization);
    return kBraginskii * chi * (row[7] * chi + row[6]) /
           (chi * chi * chi + row[10] * chi * chi + row[9] * chi + row[8]);
}

double hall_parameter(const double* state, std::size_t offset, double braginskii_constant) {
    const double bx = state[offset + 8];
    const double by = state[offset + 9];
    const double bz = state[offset + 10];
    const double temperature = state[offset + 4];
    const double density = state[offset];
    return braginskii_constant * std::sqrt(bx * bx + by * by + bz * bz) *
           (std::pow(temperature, 1.5) / density);
}

Vector3 magnetic_field_direction(const double* state, std::size_t offset) {
    const double bx = state[offset + 8];
    const double by = state[offset + 9];
    const double bz = state[offset + 10];
    const double magnitude = std::sqrt(bx * bx + by * by + bz * bz);
    if (magnitude < 1.0e-3) {
        return {0.0, 0.0, 0.0};
    }
    return {bx / magnitude, by / magnitude, bz / magnitude};
}

CoefficientTensor tensor_coefficients(int ionization, double chi, const Vector3& direction, int family) {
    double a1 = 0.0;
    double a2 = 0.0;
    double a3 = 0.0;

    if (family == 1) {
        a1 = alpha_para(chi, ionization);
        a2 = alpha_perp(chi, ionization);
        a3 = alpha_wedge(chi, ionization);
    } else if (family == 2) {
        a1 = beta_para(chi, ionization);
        a2 = beta_perp(chi, ionization);
        a3 = beta_wedge(chi, ionization);
    } else if (family == 3) {
        a1 = kappa_para(chi, ionization);
        a2 = kappa_perp(chi, ionization);
        a3 = kappa_wedge(chi, ionization);
    } else {
        throw std::invalid_argument("Unsupported tensor family");
    }

    const auto bx = direction[0];
    const auto by = direction[1];
    const auto bz = direction[2];
    return {a2 + (a1 - a2) * bx * bx,
            -a3 * bz + (a1 - a2) * bx * by,
            a3 * by + (a1 - a2) * bx * bz,
            a3 * bz + (a1 - a2) * bx * by,
            a2 + (a1 - a2) * by * by,
            -a3 * bx + (a1 - a2) * by * bz,
            -a3 * by + (a1 - a2) * bx * bz,
            a3 * bx + (a1 - a2) * by * bz,
            a2 + (a1 - a2) * bz * bz};
}

}  // namespace pmagnet::physics
