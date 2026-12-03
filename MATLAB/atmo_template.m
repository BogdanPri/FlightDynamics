function atmov = atmo_template(r_ECEF)

    % Constants
    Re    = 6371000;    % Earth radius [m]
    g0    = 9.80665;    % Gravity [m/s^2]
    R     = 287.05;     % Specific gas constant [J/(kg K)]
    gamma = 1.4;       % Ratio of specific heats
    T0    = 288.15;    % Sea-level temperature [K]
    p0    = 101325;    % Sea-level pressure [Pa]
    L     = 0.0065;    % Temperature lapse rate [K/m]

    % Approximate altitude
    h = max(norm(r_ECEF) - Re, 0);

    % Atmospheric properties
    if h <= 11000
        T = T0 - L*h;
        p = p0 * (T/T0)^(g0/(R*L));
    else
        T = T0 - L*11000;
        p11 = p0 * (T/T0)^(g0/(R*L));
        p = p11 * exp(-g0*(h-11000)/(R*T));
    end

    % Density
    rho = p/(R*T);

    % Speed of sound
    a = sqrt(gamma*R*T);

    atmov = [p, T, rho, a];

end
