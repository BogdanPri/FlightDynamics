#pragma once

#include "parameters.hpp"

#include <Eigen/Core>

Eigen::Vector2d prop_template(
  const double,
  const Eigen::Vector4d&,
  const Vehicle&
);
