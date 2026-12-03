#include "parameters.hpp"
#include "prop_template.hpp"

#include <Eigen/Core>
#include <cmath>

Eigen::Vector2d prop_template(
  const double throttle,
  const Eigen::Vector4d& atmov,
  const Vehicle& vehicle
) {
  constexpr double F_vac = 100e3;
  constexpr double m_dot_max = 200.0;
  constexpr double n_eng = 8.0;

  const double p_atm = atmov(0);

  double T = std::max(
    0.0, n_eng * (F_vac * throttle - p_atm * vehicle.Ae)
  );

  double m_dot = n_eng * m_dot_max * throttle;

  return Eigen::Vector2d{T, m_dot};
}
