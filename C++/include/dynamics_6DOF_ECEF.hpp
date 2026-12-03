#pragma once

#include "parameters.hpp"
#include <Eigen/Core>

Eigen::VectorXd dynamics_6DOF_ECEF(
  [[maybe_unused]] double t,
  const Eigen::VectorXd& x,
  const Eigen::VectorXd& u,
  const Parameters& params
);
