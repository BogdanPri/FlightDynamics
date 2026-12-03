#include "dynamics_6DOF_ECEF.hpp"
#include "constants.hpp"
#include "parameters.hpp"

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <cmath>

Eigen::VectorXd dynamics_6DOF_ECEF(
  [[maybe_unused]] double t, 
  const Eigen::VectorXd &x, 
  const Eigen::VectorXd &u, 
  const Parameters &params
) {

  // ================================================================ //
  //                          INPUT UNPACKING                         //
  // ================================================================ //

  // Declare derivatives vector
  Eigen::VectorXd dxdt = Eigen::VectorXd::Zero(x.size());

  // Extract states
  const Eigen::Vector3d r_E = x.segment<3>(0); // ECEF position [m]
  const Eigen::Vector3d v_E = x.segment<3>(3); // ECEF velocity [m/s]

  // Attitude quaternion mapping ECEF to BODY
  const Eigen::Quaterniond q_EB = (
    Eigen::Quaterniond(x.segment<4>(6)).normalized()
  ); 

  // Angular momentum of the vehicle in BODY axis [kg·m²/s]
  const Eigen::Vector3d H_B = x.segment<3>(10); 
  const double          m   = x(13); // Vehicle mass [kg]

  // Extract controls
  const double dy       = u(0); 
  const double dz       = u(1); 
  const double throttle = u(2);

  // Rotation matrices
  const Eigen::Matrix3d R_EB   = q_EB.toRotationMatrix();

  // Extract parameters
  const auto& models  = params.models;
  const auto& vehicle = params.vehicle;

  // ================================================================ //
  //                 AERODYNAMIC FORCES AND MOMENTS                   //
  // ================================================================ //

  // Compute aerodynamic forces
  const Eigen::Vector3d v_wind  = models.wind(r_E);
  const Eigen::Vector3d v_air_E = v_E - v_wind;
  const Eigen::Vector3d v_air_B = R_EB * v_air_E;

  const double V_air = v_air_B.norm();

  // Aerodynamic angles [rad]
  const double alpha = (V_air < 1.0) ? 0.0 :
    std::atan2(v_air_B.z(), v_air_B.x());

  const double beta = (V_air < 1.0) ? 0.0 :
    std::atan2(v_air_B.y(), std::hypot(v_air_B.x(), v_air_B.z()));

  // Rotation matrix from wind frame to body frame
  const Eigen::Matrix3d R_windB = (
    Eigen::AngleAxisd(-alpha, Eigen::Vector3d::UnitY()) *
    Eigen::AngleAxisd( beta,  Eigen::Vector3d::UnitZ())
  ).toRotationMatrix();

  // Atmospheric properties [p, T, rho, a]
  const Eigen::Vector4d atmov = models.atmo(r_E);

  const double Ma = V_air / atmov(3);

  // Aerodynamic coefficients [CD, CY, CL]
  const Eigen::Vector3d aeroCoeffs = models.aero(alpha, beta, Ma);

  // Aerodynamic force coefficients in body frame
  const Eigen::Vector3d CF = R_windB * Eigen::Vector3d{
    -aeroCoeffs(0),
     aeroCoeffs(1),
    -aeroCoeffs(2)
  };

  // Dynamic pressure [Pa]
  const double qdyn = 0.5 * atmov(2) * V_air * V_air;

  // Aerodynamic force [N]
  const Eigen::Vector3d F_aero_B = qdyn * vehicle.S_ref * CF;

  // Additional aerodynamic moments [N*m]
  const Eigen::Vector3d M_additional = Eigen::Vector3d::Zero();

  // Aerodynamic moment about CG [N*m]
  const Eigen::Vector3d M_aero_B =
    (vehicle.CP - vehicle.CG).cross(F_aero_B) + M_additional;

  // ================================================================ //
  //             GRAVITATIONAL ACCELERATION IN ECEF FRAME             //
  // ================================================================ //

  const Eigen::Vector3d g_E = models.gravity(r_E);

  // ================================================================ //
  //              PROPULSION-INDUCED FORCES AND MOMENTS               //
  // ================================================================ //

  // propv = [T, m_dot]
  const Eigen::Vector2d propv = models.prop(throttle, atmov, vehicle);

  const double T     = propv(0);
  const double m_dot = propv(1);

  // Eng -> Body: R2(δy)R3(δz)
  const Eigen::Matrix3d R_engB = (
    Eigen::AngleAxisd(dy, Eigen::Vector3d::UnitY()) *
    Eigen::AngleAxisd(dz, Eigen::Vector3d::UnitZ())
  ).toRotationMatrix(); 

  const Eigen::Vector3d F_prop_B = R_engB * Eigen::Vector3d{T, 0.0, 0.0};

  // Propulsion TVC moment about CG [N*m]
  const Eigen::Vector3d M_prop_B =
    (vehicle.rEng - vehicle.CG).cross(F_prop_B);

  // ================================================================ //
  //   CORIOLIS FORCES AND CENTRIFUGAL ACCELERATIONS IN ECEF FRAME    //
  // ================================================================ //

  // Earth's rotation rate vector in ECEF frame
  const Eigen::Vector3d OmegaE_E{0.0, 0.0, Const::wE};

  // Coriolis acceleration in ECEF
  const Eigen::Vector3d a_cor_E = -2.0 * OmegaE_E.cross(v_E);

  // Centrifugal acceleration in ECEF
  const Eigen::Vector3d a_centr_E = -OmegaE_E.cross(OmegaE_E.cross(r_E));

  // ================================================================== //
  //                        POSITION DERIVATIVE                         //
  // ================================================================== //

  dxdt.segment<3>(0) = v_E;

  // ================================================================== //
  //                        VELOCITY DERIVATIVE                         //
  // ================================================================== //

  dxdt.segment<3>(3) =
    g_E + a_cor_E + a_centr_E + R_EB.transpose() * (F_aero_B + F_prop_B) / m;

  // ================================================================== //
  //                       QUATERNION DERIVATIVE                        //
  // ================================================================== //

  const Eigen::Matrix3d J_B = vehicle.J(m); // Inertia tensor in body frame [kg*m^2]

  const Eigen::Vector3d omega_BI = J_B.llt().solve(H_B);
  const Eigen::Vector3d omega_BE = omega_BI - R_EB * OmegaE_E;

  const Eigen::Quaterniond q_omega_BE{
    0.0,
    omega_BE.x(),
    omega_BE.y(),
    omega_BE.z()
  };

  dxdt.segment<4>(6) = -0.5 * (q_omega_BE * q_EB).coeffs();

  // ================================================================== //
  //        INERTIAL ANGULAR MOMENTUM DERIVATIVE IN BODY FRAME          //
  // ================================================================== //

  const Eigen::Vector3d M_flux = Eigen::Vector3d::Zero();

  dxdt.segment<3>(10) = 
    M_aero_B + M_prop_B + M_flux - omega_BI.cross(H_B);

  // ================================================================== //
  //                          MASS DERIVATIVE                           //
  // ================================================================== //

  dxdt(13) = -m_dot; // Mass derivative due to propellant consumption [kg/s]

  // ================================================================== //

  return dxdt;

}
