function [qflux, Tw] = thermo_template(x, u, atmov, vehicle, const)

    R_nose  = vehicle.R_nose;  % Nose radius [m]
    epsilon = vehicle.epsilon; % Emissivity [-]
    % k       = vehicle.k;       % Thermal conductivity [W/m·K]
    T_atm   = atmov(2);        % Atmospheric temperature [K]
    rho     = atmov(3);        % Atmospheric density [kg/m^3]
    kB      = const.kB;        % Boltzmann constant [J/K]
    sb      = const.sb;        % Stefan-Boltzmann constant [W/m^2·K^4]
    v_ECEF  = x(4:6);          % Vehicle velocity in ECEF frame [m/s]

    qflux = kB * sqrt(rho / R_nose) * norm(v_ECEF)^3;  % Convective heat flux [W/m^2]
    Tw    = ( T_atm^4 + qflux / (sb * epsilon) )^0.25; % Wall temperature [K]

end
