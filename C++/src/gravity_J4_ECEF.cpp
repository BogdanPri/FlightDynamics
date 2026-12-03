#include "gravity_J4_ECEF.hpp"
#include "constants.hpp"

#include <Eigen/Core>
#include <cmath>

Eigen::Vector3d gravity_J4_ECEF(const Eigen::Vector3d& r_ECEF) {

  // Geocentric distance
  const double r = r_ECEF.norm();

  // eocentric latitude
  const double s = r_ECEF.z() / r; // sin(phi)
  const double c = std::hypot(r_ECEF(0), r_ECEF(1)) / r;

  // Unpack constants
  constexpr double J2 = Const::J2;
  constexpr double J3 = Const::J3;
  constexpr double J4 = Const::J4;
  constexpr double mu = Const::mu;

  // Reference radius ratio
  const double k = Const::rE / r;

  // Caching
  const double k2 = k*k;
  const double s2 = s*s;
  const double r2 = r*r;

  // Radial acceleration magnitude (inward)
  const double gr = mu / r2 * (
    1.0 - 1.5 * J2 * (3.0 * s2 - 1.0) * k2
    - 2.0 * J3 * s * (5.0 * s2 - 3.0) * k2*k
    - (5.0/8.0) * J4 *
    (35.0 * s2*s2 - 30.0 * s2 + 3.0) * k2*k2
  );

  const double gt = - 3.0 * mu * c * k2 / r2 * (
    s * (J2 
      + (5.0/6.0) * J4 * (7.0 * s2 - 3.0) * k2)
      + 0.5 * J3 * (5.0 * s2 - 1.0) * k
  );

  const Eigen::Vector3d er = r_ECEF.normalized();
  Eigen::Vector3d en;

  if (c > 1e-12) {
    en = Eigen::Vector3d{
      -s * r_ECEF(0) / (r * c),
      -s * r_ECEF(1) / (r * c),
      c
    };
  } else {
    en = Eigen::Vector3d::Zero();
  }

  return -gr * er + gt * en;

}
