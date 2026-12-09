function [F_prop_B, m_dot_prop] = prop_template(x, u, atmov)
% PROP_TEMPLATE2  Propulsion model: thrust magnitude and mass flow for an engine cluster.
%
%   [T, m_dot_prop] = PROP_TEMPLATE2(x, u, atmov)
%   computes the total thrust magnitude and propellant mass flow rate for a
%   cluster of identical engines operating at a common throttle setting.
%   Thrust varies linearly with ambient pressure and with throttle. Thrust
%   direction, gimbal effects and moments are not modelled here.
%
%   Inputs:
%     x       [n x 1] Vehicle state vector. Not used by this function; kept
%             so the signature matches the other propulsion models.
%     u       [3 x 1] Control vector. Only u(3) is used:
%               u(3) = tau  Throttle command, 0 (off) to 1 (full) [-]
%             (u(1) and u(2) are the gimbal angles, ignored here.)
%     atmov   [k x 1] Atmospheric conditions. Only atmov(1), the ambient
%             static pressure [Pa], is used.
%
%   Outputs:
%     T          [1 x 1] Total thrust magnitude, summed over all engines.
%                Always >= 0 [N]
%     m_dot_prop [1 x 1] Total propellant mass flow rate, positive for
%                mass leaving the vehicle [kg/s]
%
%   Engine parameters (hard-coded):
%     n_eng      8       Number of engines                       [-]
%     Ae         0.2     Nozzle exit area per engine             [m^2]
%     T_vac      100e3   Vacuum thrust per engine, full throttle [N]
%     m_dot_max  37.5    Maximum mass flow rate per engine       [kg/s]
%
%   Model:
%     T          = n_eng * tau * (T_vac - p_atm * Ae); clipped so T >= 0
%     m_dot_prop = n_eng * tau * m_dot_max
%
%   Assumptions and limitations:
%     - All engines share one throttle setting.
%     - The pressure correction is -p_atm*Ae per engine, scaled by tau,
%       which assumes a fixed exit area and ignores nozzle flow separation.
%     - Thrust is clipped at zero, so there is no reverse thrust.
%     - Mass flow does not depend on atmospheric pressure.
%
%   Example:
%     u         = [0; 0; 0.8];     % 80% throttle (gimbal angles unused)
%     atmov     = 101325;          % sea-level pressure [Pa]
%     [T, mdot] = prop_template2([], u, atmov);
%
%   See also: MAX.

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

    % Engline parameters
    n_eng     = 10;     % Number of engines                         [-]
    Ae        = 0.2;   % Exit area of the engine                    [m^2]
    T_vac     = 85e3; % Vacuum thrust per engine                    [N]
    m_dot_max = 35;    % Maximum mass flow rate per engine          [kg/s]

    % Unpack control (gimbal angles, throttle) 
    dy  = u(1); % Gimbal angle in y-axis (pitch) [rad]
    dz  = u(2); % Gimbal angle in z-axis (yaw)
    tau = u(3); % Throttle command (0 to 1)                          [-]

    % Engine gimbal rotation matrix (body frame)
    R_ENG_to_B = eul2rotm([dz, dy, 0], "ZYX");  

    % Unpack atmospheric conditions
    p_atm = atmov(1); % Atmospheric pressure                         [Pa] 

    % Calculate thrust and mass flow rate
    T = n_eng * tau * (T_vac - p_atm * Ae); % Total thrust magnitude [N]
    T = max(T, 0);                          % Ensure thrust is non-negative

    % Propulsion force in body frame [N]
    F_prop_B = R_ENG_to_B * [T; 0; 0];

    m_dot_prop = n_eng * tau * m_dot_max;   % Total mass flow rate   [kg/s]
end
