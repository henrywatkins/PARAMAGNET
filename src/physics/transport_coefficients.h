#pragma once

#include <array>
#include <cstddef>

namespace pmagnet::physics {

using CoefficientTensor = std::array<double, 9>;
using Vector3 = std::array<double, 3>;

double alpha_para(double chi, int ionization);
double alpha_perp(double chi, int ionization);
double alpha_wedge(double chi, int ionization);
double beta_para(double chi, int ionization);
double beta_perp(double chi, int ionization);
double beta_wedge(double chi, int ionization);
double kappa_para(double chi, int ionization);
double kappa_perp(double chi, int ionization);
double kappa_wedge(double chi, int ionization);

double hall_parameter(const double* state, std::size_t offset, double braginskii_constant);
Vector3 magnetic_field_direction(const double* state, std::size_t offset);
CoefficientTensor tensor_coefficients(int ionization, double chi, const Vector3& direction, int family);

}  // namespace pmagnet::physics
