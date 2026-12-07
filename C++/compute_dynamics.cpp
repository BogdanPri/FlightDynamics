#include "aero_template.hpp"
#include "atmo_template.hpp"
#include "constants.hpp"
#include "dynamics_6DOF_ECEF.hpp"
#include "gravity_J4_ECEF.hpp"
#include "parameters.hpp"
#include "prop_template.hpp"
#include "wind_template.hpp"

#include <Eigen/Core>
#include <iostream>

// Initial state
const Eigen::Vector<double, 14> x0{
  // r
  1e3 + Const::rE,
  0.0,
  0.0,
  // v
  100.0,
  20.0,
  0.0,
  // q
  0.0,
  0.7071,
  0.0,
  0.7071,
  // H_B
  0.0,
  0.0,
  0.0,
  // m
  50e3
};

// Initial control
const Eigen::Vector3d u{0.0, 1.0, 0.002};

// Models

const Models models {
  atmo_template,
  gravity_J4_ECEF,
  wind_template,
  aero_template,
  prop_template
};

Eigen::Matrix3d J(double m) {
  return m * Eigen::Vector3d(1e2, 1e3, 1e3).asDiagonal();
}

const Vehicle vehicle {
  0.2,
  2.5,
  Eigen::Vector3d{-10.0, 0.0, 0.0},
  Eigen::Vector3d{-12.0, 0.0, 0.0},
  Eigen::Vector3d{-15.0, 0.0, 0.0},
  J
};

const Parameters params {
  vehicle,
  models
};

int main() {
  Eigen::Vector<double, 14> dxdt = dynamics_6DOF_ECEF(0.0, x0, u, params);
  std::cout << dxdt << "\n";
  return 0;
}
