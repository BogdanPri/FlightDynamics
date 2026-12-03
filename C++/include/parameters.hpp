#pragma once

#include <Eigen/Core>
#include <functional>

struct Vehicle {
  double Ae;
  double S_ref;
  Eigen::Vector3d CG;
  Eigen::Vector3d CP;
  Eigen::Vector3d rEng;
  std::function<Eigen::Matrix3d(const double)> J;
};

struct Models {
  std::function<Eigen::Vector4d(const Eigen::Vector3d&)> atmo;
  std::function<Eigen::Vector3d(const Eigen::Vector3d&)> gravity;
  std::function<Eigen::Vector3d(const Eigen::Vector3d&)> wind;

  std::function<Eigen::Vector3d(
    const double,
    const double,
    const double
  )> aero;

  std::function<Eigen::Vector2d(
    const double,
    const Eigen::Vector4d&,
    const Vehicle&
  )> prop;
};

struct Parameters {
  const Vehicle& vehicle;
  const Models& models;
};
