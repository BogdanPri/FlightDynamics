function [F, M, m_dot] = prop_template(u, atmov, vehicle)
    % PROP_TEMPLATE Template function for propulsion-induced forces and moments
    %   [F, M, m_dot] = prop_template(u, atmov, vehicle) computes the propulsion-induced
    %   forces (F), moments (M), and mass flow rate (m_dot) based on the control inputs (u),
    %   atmospheric properties (atmov), and vehicle parameters (vehicle).
    %
    %   Inputs:
    %       u      - Control inputs (e.g., throttle, propeller pitch)
    %       atmov  - Atmospheric properties [p, T, rho, a]
    %       vehicle - Vehicle parameters structure
    %
    %   Outputs:
    %       F      - Propulsion-induced force in body frame [N]
    %       M      - Propulsion-induced moment in body frame [N*m]
    %       m_dot  - Mass flow rate due to propulsion [kg/s]

    % Placeholder implementation: Replace with actual propulsion model
    F_vac     = 100e3;  % No propulsion force
    m_dot_max = 200;      % No mass flow rate

    dy  = u(1); % pitch-inducing TVC deflection angle (rad)
    dz  = u(1); % yaw-inducing TVC deflection angle (rad)
    tau = u(3); % Throttle input (0 to 1)

    R = eul2rotm([dz, dy, 0], "ZYX"); % Rotation matrix for TVC deflection

    p_atm = atmov(1); % Atmospheric pressure (Pa)

    T = (F_vac*tau + p_atm * vehicle.Ae); % Thrust magnitude (N)
    T = max(T, 0); % Ensure thrust is non-negative

    F = R * [T; 0; 0]; % Propulsion force in body frame
    M = cross(vehicle.CG - vehicle.TVC, F); % Propulsion moment about
    m_dot = m_dot_max * tau; % Mass flow rate due to propulsion
end
