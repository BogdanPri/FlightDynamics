function dx = dynamics_6dof_ECEF(t, x, u, constants)
%DYNAMICS_6DOF_ECEF Six-degree-of-freedom spacecraft dynamics in ECEF.
%
%   dx = DYNAMICS_6DOF_ECEF(t, x, u, constants) evaluates the time
%   derivative of the 14-element spacecraft state vector.
%
%   INPUTS:
%       t         - Simulation time [s]. Retained for compatibility
%                   with numerical ODE solvers; currently unused.
%
%       x         - State vector (14-by-1), comprising:
%                   x(1:3)   - ECEF position [m].
%                   x(4:6)   - ECEF velocity [m/s].
%                   x(7:10)  - Attitude quaternion [-].
%                   x(11:13) - Angular momentum [kg*m^2/s].
%                   x(14)    - Spacecraft mass [kg].
%
%       u         - Control input passed to the propulsion model.
%                   Its dimensions and interpretation are defined
%                   by the supplied model.
%
%       constants - Structure containing vehicle properties,
%                   environmental models, propulsion models and
%                   physical constants.
%
%   OUTPUTS:
%       dx        - State derivative vector (14-by-1), with elements
%                   corresponding to the ordering of x:
%                   dx(1:3)   - Position derivative [m/s].
%                   dx(4:6)   - Velocity derivative [m/s^2].
%                   dx(7:10)  - Quaternion derivative [1/s].
%                   dx(11:13) - Angular momentum derivative [N*m].
%                   dx(14)    - Mass derivative [kg/s].
%
%   REFERENCE FRAMES:
%       ECEF      - Earth-Centred, Earth-Fixed reference frame.
%       B         - Spacecraft body-fixed reference frame.
%       I         - Inertial reference frame.
%
%   CONVENTIONS:
%       SI units are used throughout.
%       Attitude is represented using a scalar-first quaternion
%       under the Hamilton convention.
%
%   DEPENDENCIES:
%       quat2rotm
%       quatmultiply
%       eul2rotm
%       User-supplied model function handles in constants.
%
%   AUTHORS:
%       Name:        Bogdan Pricope
%       Affiliation: Aerospace Centre of Excellence,
%                    Department of Mechanical and Aerospace Engineering,
%                    University of Strathclyde, Glasgow, UK
%       Email:       bogdan.pricope@strath.ac.uk
%
%   COPYRIGHT:
%       Copyright (c) 2026, University of Strathclyde and authors.
%       All rights reserved.
%
%   See also QUAT2ROTM, QUATMULTIPLY, EUL2ROTM, ODE45, ODE113.

    %====================================================================%
    %                           INPUT UNPACKING                          %
    %====================================================================%

    % Unpack state inputs
    r_ECEF      = x(1:3);   % Position of CG in ECEF frame [m]
    v_ECEF      = x(4:6);   % Velocity of CG in ECEF frame [m/s]
    q_ECEF_to_B = x(7:10);  % Quaternion from ECEF to BODY frame (Hamilton convention)
    H_B         = x(11:13); % Angular momentum about CG in BODY frame [kg*m^2/s]
    m           = x(14);    % Mass of the spacecraft [kg]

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

    M_additional = [0; 0; 0]; % Additional aerodynamic moments (e.g., from control surfaces) [N*m]
    M_aero_B     = cross((vehicle.CP - vehicle.CG), F_aero_B) + M_additional; % Aerodynamic moment about CG

    %====================================================================%
    %              GRAVITATIONAL ACCELERATION IN ECEF FRAME              %
    %====================================================================%

    g_ECEF = models.gravity(r_ECEF, constants); % Gravitational acceleration in ECEF frame [m/s^2]

    %====================================================================%
    %               PROPULSION-INDUCED FORCES AND MOMENTS                %
    %====================================================================%

    [F_prop_B, M_prop_B, m_dot] = models.prop(u, atmov, vehicle); % Propulsion force mass flow rate [N, kg/s]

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

    J_B = vehicle.J(m);  % Inertia tensor in body frame [kg*m^2]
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

    dm = -m_dot; % Mass derivative due to propellant consumption [kg/s]

    %====================================================================%

    dx = [dr_ECEF(:); dv_ECEF(:); dq_ECEF_to_B(:); dH_B(:); dm]; % Time derivative of the state vector

end % dynamics_6dof_ECEF
