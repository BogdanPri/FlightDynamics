function [dx, aux] = dynamics_6dof_ECEF(t, x, u, constants)
% DYNAMICS_6DOF_ECEF  Six-degree-of-freedom rigid-body dynamics in the rotating ECEF frame.
%
%   dx = DYNAMICS_6DOF_ECEF(t, x, u, constants)
%   returns the time derivative of the 14-element vehicle state for a
%   variable-mass vehicle with aerodynamic and gimballed-thrust forces,
%   expressed in an Earth-fixed (rotating) frame. Earth rotation enters
%   through the Coriolis and centrifugal terms. Intended for use as an
%   ODE right-hand side (e.g. ODE45), with u and constants bound through
%   an anonymous function.
%
%   INPUTS:
%     t          Time [s]. Not used (the model is time-invariant); kept for
%                the ODE solver signature.
%     x          [14 x 1] State vector:
%                  x(1:3)   r_ECEF       Position of CG in ECEF               [m]
%                  x(4:6)   v_ECEF       Velocity of CG relative to ECEF,
%                                        expressed in ECEF                    [m/s]
%                  x(7:10)  q_ECEF_to_B  Quaternion ECEF -> BODY, scalar
%                                        first [w x y z], Hamilton convention [-]
%                  x(11:13) H_B          Angular momentum about CG relative
%                                        to the inertial frame, in BODY       [kg*m^2/s]
%                  x(14)    m            Total vehicle mass                   [kg]
%     u          [3 x 1] Control vector:
%                  u(1) = dy   Engine gimbal angle about BODY y-axis (pitch)  [rad]
%                  u(2) = dz   Engine gimbal angle about BODY z-axis (yaw)    [rad]
%                  u(3) = tau  Throttle command, 0 to 1 (used by models.prop) [-]
%     constants  struct with fields:
%                  wE        Earth rotation rate about ECEF z-axis            [rad/s]
%                  vehicle   struct, see below
%                  models    struct of function handles, see below
%                  (plus anything models.gravity needs)
%
%   constants.vehicle fields:
%     S_ref   Aerodynamic reference area                                 [m^2]
%     CP      Centre of pressure, [3 x 1] in BODY                        [m]
%     CG      Function handle, CG(m) returns CG position [3 x 1] in BODY [m]
%     rEng    Engine gimbal point, [3 x 1] in BODY                       [m]
%     J       Function handle, J(m) returns the [3 x 3] inertia tensor
%             about the CG in BODY                                       [kg*m^2]
%     CP, CG(m) and rEng must share the same origin and axes.
%
%   constants.models fields (function handles):
%     wind(r_ECEF)                  -> v_wind [3 x 1], wind velocity in ECEF [m/s]
%     atmo(r_ECEF)                  -> atmov  [4 x 1] = [p; T; rho; a]
%                                      pressure [Pa], temperature [K],
%                                      density [kg/m^3], speed of sound [m/s]
%     aero(alpha, beta, Ma)         -> [CD, CY, CL] wind-frame force
%                                      coefficients [-]
%     gravity(r_ECEF, constants)    -> g_ECEF [3 x 1], gravitational
%                                      acceleration in ECEF [m/s^2]
%     prop(x, u, atmov)             -> [T, m_dot_prop] thrust magnitude [N]
%                                      and propellant mass flow rate [kg/s]
%
%   OUTPUTS:
%     dx   [14 x 1] State derivative, same layout and ordering as x:
%            dx(1:3)   dr_ECEF        [m/s]
%            dx(4:6)   dv_ECEF        [m/s^2]
%            dx(7:10)  dq_ECEF_to_B   [1/s]
%            dx(11:13) dH_B           [N*m]
%            dx(14)    dm             [kg/s], negative while burning
%
%     aux  struct with auxiliary outputs for analysis and debugging:
%            alpha  Angle of attack [rad]
%            beta   Sideslip angle [rad]
%            Ma     Mach number [-]
%            loads.F_aero_B  Aerodynamic force in BODY frame      [N]
%            M_aero_B  Aerodynamic moment about CG in BODY frame  [N*m]
%            F_prop_B  Propulsion force in BODY frame             [N]
%            M_prop_B  Propulsion moment about CG in BODY frame   [N*m]
%            g_ECEF    Gravitational acceleration in ECEF frame   [m/s^2]
%            a_cor_ECEF  Coriolis acceleration in ECEF frame      [m/s^2]
%            a_centr_ECEF  Centrifugal acceleration in ECEF frame [m/s^2]
%            a_aero_B  Aerodynamic acceleration in BODY frame     [m/s^2]
%            a_prop_B  Propulsion acceleration in BODY frame      [m/s^2]
%            acc        Total acceleration in ECEF frame          [m/s^2]
%            qdyn       Dynamic pressure                          [Pa]
%
%   MODEL:
%     Kinematics and dynamics
%       dr_ECEF      = v_ECEF
%       dv_ECEF      = g_ECEF - 2*cross(OmegaE, v_ECEF) ...
%                      - cross(OmegaE, cross(OmegaE, r_ECEF)) ...
%                      + R_ECEF_to_B' * (F_aero_B + F_prop_B) / m
%       omega_BI     = J(m) \ H_B
%       omega_BE     = omega_BI - R_ECEF_to_B * OmegaE
%       dq           = -0.5 * [0; omega_BE] (x) q       ((x) = quaternion product)
%       dH_B         = M_aero_B + M_prop_B + M_flux - cross(omega_BI, H_B)
%       dm           = -m_dot_prop
%     where OmegaE = [0; 0; wE].
%
%   Frames and conventions:
%     - ECEF: Earth-fixed, rotating at wE about +z.
%     - BODY: x forward (nose), y right, z down, origin at the CG.
%       Lift acts along -z and drag along -x of the wind frame.
%     - R_ECEF_to_B = quat2rotm(q_ECEF_to_B), so v_B = R_ECEF_to_B * v_ECEF.
%     - R_wind_to_B = eul2rotm([-alpha, beta, 0], 'YZX').
%     - R_ENG_to_B  = eul2rotm([dz, dy, 0], 'ZYX'); engine thrust axis is
%       +x of the engine frame.
%
%   Assumptions and limitations:
%     - The quaternion is normalised inside this function, but the solver's
%       state is not; renormalise after integration or use an event/output
%       function if drift matters.
%     - If the airspeed is below 1 m/s, alpha and beta are set to zero.
%     - The wind is a velocity field in ECEF; Mach and dynamic pressure use
%       the air-relative speed.
%     - M_additional (aerodynamic control moments) and M_flux (propellant
%       flux moment) are placeholders set to zero.
%     - models.gravity must return gravitation only, without the centrifugal
%       term, since that term is added here.
%     - H_B is the state, so J(m) varying with mass is handled implicitly;
%       jet damping is not modelled.
%
%   REQUIRES:
%     QUAT2ROTM, EUL2ROTM (Robotics System Toolbox or equivalent) and
%     QUATMULTIPLY (Aerospace Toolbox).
%
%   EXAMPLE:
%     u = [0; 0; 1];                          % no gimbal, full throttle
%     f = @(t, x) dynamics_6dof_ECEF(t, x, u, constants);
%     [tout, xout] = ode45(f, [0 10], x0);
%
%   See also: ODE45, QUAT2ROTM, EUL2ROTM, QUATMULTIPLY, CROSS.

% =========================================================================
% 
%   Authors:
%       Name:        Bogdan Pricope
%       Affiliation: Aerospace Centre of Excellence (ACE),
%                    Department of Mechanical and Aerospace Engineering,
%                    University of Strathclyde, Glasgow, UK
%       Email:       bogdan.pricope@strath.ac.uk
%
%   Copyright (c) 2026, University of Strathclyde and authors.
%   All rights reserved.
%
% =========================================================================

    % Initialize auxiliary output structure
    aux = struct(); 

    %====================================================================%
    %                           INPUT UNPACKING                          %
    %====================================================================%

    % Unpack state inputs
    r_ECEF      = x(1:3);   % Position of CG in ECEF frame [m]
    v_ECEF      = x(4:6);   % Velocity of CG in ECEF frame [m/s]
    q_ECEF_to_B = x(7:10);  % Quaternion from ECEF to BODY frame (Hamilton convention)
    H_B         = x(11:13); % Angular momentum about CG in BODY frame [kg*m^2/s]
    m           = x(14);    % Mass of the spacecraft [kg]

    % Unpack control inputs
    dy = u(1); % Gimbal angle about BODY y-axis (pitch) [rad]
    dz = u(2); % Gimbal angle about BODY z-axis (yaw)   [rad]

    % Unpack models and
    vehicle = constants.vehicle;
    models  = constants.models;

    % Normalize quaternion to avoid drift
    q_ECEF_to_B = q_ECEF_to_B(:) ./ norm(q_ECEF_to_B); 

    % Rotation matrix from ECEF to body frame
    R_ECEF_to_B = quat2rotm(q_ECEF_to_B(:).'); % ECEF -> Body

    %====================================================================%
    %                  AERODYNAMIC FORCES AND MOMENTS                    %
    %====================================================================%

    % Compute aerodynamic forces
    v_wind  = models.wind(r_ECEF);   % Wind velocity in ECEF frame
    v_air_E = v_ECEF - v_wind;       % Relative air velocity in ECEF frame
    v_air_B = R_ECEF_to_B * v_air_E; % Relative air velocity in body frame

    [J_B, CG] = models.inertia(m, vehicle);  % Inertia tensor in body frame [kg*m^2]

    V_air   = norm(v_air_B);         % Airspeed magnitude (m/s)

    if V_air < 1.0
        % If the airspeed is very low, set aerodynamic angles zero to avoid
        % numerical issues

        alpha    = 0.0; % Angle of attack (rad)
        beta     = 0.0; % Sideslip angle (rad)
    else
        alpha   = atan2(v_air_B(3), v_air_B(1));                    % Angle of attack (rad)
        beta    = atan2(v_air_B(2), hypot(v_air_B(1), v_air_B(3))); % Sideslip angle (rad) 
    end

    % Rotation matrix from wind frame to body frame
    R_wind_to_B  = eul2rotm([-alpha, beta, 0], "YZX");  % R₂(-α) R₃(β) R₁(0) (active rotation)

    atmov        = models.atmo(r_ECEF);           % Atmospheric properties at current position [p, T, rho, a]
    Ma           = V_air / atmov(4);              % Mach number

    [CD, CY, CL] = models.aero(alpha, beta, Ma);  % Aerodynamic coefficients (assumes aero model returns coefficients in wind frame)

    CF           = R_wind_to_B * [-CD; CY; -CL];  % Aerodynamic force coeff in body frame
    qdyn         = 0.5 * atmov(3) * V_air^2;      % Dynamic pressure
    F_aero_B     = qdyn * vehicle.S_ref * CF;     % Aerodynamic force

    % Vector from CG to aerodynamic center in body frame [m]
    r_aero_B = vehicle.CP - CG; 

    M_additional = [0; 0; 0]; % Additional aerodynamic moments (e.g., from control surfaces) [N*m]
    M_aero_B     = cross(r_aero_B, F_aero_B) + M_additional; % Aerodynamic moment about CG

    %====================================================================%
    %           THERMODYNAMIC HEAT FLUX AND WALL TEMPERATURE             %
    %====================================================================%

    if isfield(models, 'thermo')
        [qflux, Tw] = models.thermo(x, u, atmov, vehicle, constants); % Heat flux and wall temperature
        aux.qflux   = qflux; % Convective heat flux [W/m^2]
        aux.Tw      = Tw;    % Wall temperature [K]
    else
        aux.qflux   = NaN; % Placeholder if thermo model is not provided
        aux.Tw      = NaN; % Placeholder if thermo model is not provided
    end

    %====================================================================%
    %              GRAVITATIONAL ACCELERATION IN ECEF FRAME              %
    %====================================================================%

    g_ECEF = models.gravity(r_ECEF, constants); % Gravitational acceleration in ECEF frame [m/s^2]

    %====================================================================%
    %               PROPULSION-INDUCED FORCES AND MOMENTS                %
    %====================================================================%

    % Vector from CG to thrust vector control point in body frame [m]
    r_prop_B = vehicle.rEng - CG;

    % Thrust magnitude and mass flow rate from propulsion model
    [F_prop_B, m_dot_prop] = models.prop(x, u, atmov);

    % Propulsion moment about CG in body frame [N*m]
    M_prop_B = cross(r_prop_B, F_prop_B);

    %====================================================================%
    %    CORIOLIS FORCES AND CENTRIFUGAL ACCELERATIONS IN ECEF FRAME     %
    %====================================================================%

    % Earth's rotation rate vector in ECEF frame
    OmegaE_ECEF = [0; 0; constants.wE]; % Earth's rotation

    % Coriolis acceleration in ECEF frame
    a_cor_ECEF = -2 * cross(OmegaE_ECEF, v_ECEF); % Coriolis acceleration [m/s^2]

    % Centrifugal acceleration in ECEF frame
    a_centr_ECEF = -cross(OmegaE_ECEF, cross(OmegaE_ECEF, r_ECEF)); % Centrifugal acceleration [m/s^2]

    %====================================================================%
    %                        POSITION DERIVATIVE                         %
    %====================================================================%

    dr_ECEF = v_ECEF; % Position derivative is the velocity in ECEF frame

    %====================================================================%
    %                        VELOCITY DERIVATIVE                         %
    %====================================================================%

    dv_ECEF = g_ECEF + a_cor_ECEF + a_centr_ECEF + R_ECEF_to_B' * (F_aero_B + F_prop_B) / m; % Velocity derivative in ECEF frame

    %====================================================================%
    %                       QUATERNION DERIVATIVE                        %
    %====================================================================%

    omega_BI = J_B \ H_B; % Angular velocity of body frame relative to inertial frame in body frame [rad/s]
    omega_BE = omega_BI - R_ECEF_to_B * OmegaE_ECEF; % Angular velocity of body frame relative to ECEF in body frame [rad/s]

    dq_ECEF_to_B = -0.5 * quatmultiply([0, omega_BE(:).'], q_ECEF_to_B(:).'); % Quaternion derivative q̇ = -½ [0; ω_BE] ⊗ q_EB

    %====================================================================%
    %        INERTIAL ANGULAR MOMENTUM DERIVATIVE IN BODY FRAME          %
    %====================================================================%

    M_flux = [0; 0; 0]; % Additional moment due to propellant flux (if any) [N*m]
    dH_B = M_aero_B + M_prop_B + M_flux - cross(omega_BI, H_B); % Angular momentum derivative in body frame

    %====================================================================%
    %                          MASS DERIVATIVE                           %
    %====================================================================%

    dm = -m_dot_prop; % Mass derivative due to propellant consumption [kg/s]

    %====================================================================%

    dx = [dr_ECEF(:); dv_ECEF(:); dq_ECEF_to_B(:); dH_B(:); dm]; % Time derivative of the state vector

    % Auxiliary outputs for debugging or analysis
    aux.alpha = alpha; % Angle of attack [rad]
    aux.beta  = beta;  % Sideslip angle [rad]
    aux.Ma    = Ma;    % Mach number [-]  

    % Store forces, moments, and accelerations in auxiliary structure
    aux.loads = struct('F_aero_B', F_aero_B, 'M_aero_B', M_aero_B, ...
                       'F_prop_B', F_prop_B, 'M_prop_B', M_prop_B, ...
                       'g_ECEF', g_ECEF, 'a_cor_ECEF', a_cor_ECEF, ...
                       'a_centr_ECEF', a_centr_ECEF, ...
                       'a_aero_B', F_aero_B / m, 'a_prop_B', F_prop_B / m);

    aux.acc  = dv_ECEF; % Total acceleration in ECEF frame [m/s^2]
    aux.qdyn = qdyn;    % Dynamic pressure [Pa]

end % dynamics_6dof_ECEF
