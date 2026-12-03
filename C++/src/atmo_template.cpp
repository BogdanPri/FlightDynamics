#include "atmo_template.hpp"
#include "constants.hpp"

#include <Eigen/Core>
#include <cmath>

Eigen::Vector4d atmo_template(const Eigen::Vector3d& r_ECEF) {

  constexpr double L  = 0.0065;
  constexpr double T0 = 288.15;
  constexpr double p0 = 101325.0;

  constexpr double rE    = Const::rE;
  constexpr double g0    = Const::g0;
  constexpr double R_sp  = Const::R_sp;
  constexpr double gamma = Const::gamma;

  const double h = std::max(0.0, r_ECEF.norm() - rE);
  double T, p;

  if (h <= 11000) {
    T = T0 - L * h;
    p = p0 * std::pow((T/T0), (g0 / (R_sp * L)));
  } else {
    T = T0 - L * 11000;
    double p11 = p0 * std::pow((T/T0), (g0 / R_sp * L));
    p = p11 * std::exp(-g0 * (h - 11000) / (R_sp * T));
  }

  double rho = p / (R_sp * T);

  double a = std::sqrt(gamma * R_sp * T);

  return Eigen::Vector4d{p, T, rho, a};

}
