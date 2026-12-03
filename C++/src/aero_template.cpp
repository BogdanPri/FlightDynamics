#include "aero_template.hpp"

#include <Eigen/Core>
#include <cmath>

Eigen::Vector3d aero_template(
  const double alpha,
  const double beta,
  [[maybe_unused]] const double Ma
) {
  constexpr double CD0 = 0.02;
  constexpr double CD_alpha = 0.3;
  constexpr double CY_beta = 0.1;
  constexpr double CL_alpha = 5.5;

  double CD = std::abs(CD0 + CD_alpha * alpha);
  double CY = CY_beta * beta;
  double CL = CL_alpha * alpha;

  return Eigen::Vector3d{CD, CY, CL};

}
