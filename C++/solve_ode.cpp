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
#include <fstream>
#include <iomanip>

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

  std::ofstream file("output.csv");

  if (!file.is_open()) {
    std::cerr << "Filed to open output.csv\n";
    return 1;
  }

  file << "t,x,y,z,vx,vy,vz,qx,qy,qz,qw,Hx,Hy,Hz,m\n";
  file << std::setprecision(17);


  constexpr int N = 100;
  constexpr double t0 = 0.0;
  constexpr double tf = 60.0;

  Eigen::Vector<double, 14> dxdt;
  Eigen::Vector<double, 14> x_n;
  Eigen::Vector<double, N> t_int;
  t_int(0) = t0;

  double t;

  constexpr double h = (tf - t0) / (N-1);

  Eigen::Matrix<double, 14, N> X =
    Eigen::Matrix<double, 14, N>::Zero();

  X.col(0) = x0;

  for (int n = 0; n < N-1; n++) {
    t = t_int(n);
    x_n = X.col(n);
    dxdt = dynamics_6DOF_ECEF(t, x_n, u, params);
    X.col(n+1) = x_n + h * dxdt;
    t_int(n+1) = t + h;
  }

  // std::cout << X << "\n";

  for (Eigen::Index j = 0; j < X.cols(); ++j) {

    file << t_int(j);

    for (Eigen::Index i = 0; i < X.rows(); ++i) {

      file << ',';
      file << X(i,j);
    }
    file << '\n';
  }

  file.close();

  return 0;
}
