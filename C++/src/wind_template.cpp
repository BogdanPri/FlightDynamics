#include "wind_template.hpp"

#include <Eigen/Core>

Eigen::Vector3d wind_template(
  [[maybe_unused]] const Eigen::Vector3d& r_ECEF
) {
  return Eigen::Vector3d::Zero();
}
