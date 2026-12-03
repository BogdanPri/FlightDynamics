function g_ECEF = gravity_J4_ECEF(r_ECEF, const)
%GRAVITY_J4 Gravitational acceleration in ECEF through J4.
%
% Inputs:
%   r_ECEF : Position vector in ECEF [m]
%   const  : Structure containing mu, rE, J2, J3, J4
%
% Output:
%   g_ECEF : Gravitational acceleration in ECEF [m/s^2]

    % Ensure r_ECEF is a column vector
    r_ECEF = r_ECEF(:);

    % Geocentric distance
    r = norm(r_ECEF);

    % Geocentric latitude
    sin_phi = r_ECEF(3) / r;
    cos_phi = hypot(r_ECEF(1), r_ECEF(2)) / r;

    % Unpack constants
    J2 = const.J2;
    J3 = const.J3;
    J4 = const.J4;
    mu = const.mu;

    % Reference radius ratio
    k = const.rE / r;

    % Radial acceleration magnitude (inward)
    gr = mu / r^2 * ( ...
        1 ...
        - 1.5 * J2 * (3 * sin_phi^2 - 1) * k^2 ...
        - 2 * J3 * sin_phi * (5 * sin_phi^2 - 3) * k^3 ...
        - (5/8) * J4 * ...
        (35 * sin_phi^4 - 30 * sin_phi^2 + 3) * k^4);

    % Northward transverse acceleration
    gt = -3 * mu * cos_phi * k^2 / r^2 * ( ...
        sin_phi * (J2 ...
        + (5/6) * J4 * (7 * sin_phi^2 - 3) * k^2) ...
        + 0.5 * J3 * (5 * sin_phi^2 - 1) * k);

    % Unit radial vector
    er = r_ECEF / r;

    % Unit northward vector
    if cos_phi > 1e-12
        en = [-sin_phi * r_ECEF(1) / (r * cos_phi);
              -sin_phi * r_ECEF(2) / (r * cos_phi);
              cos_phi];
    else
        % At the poles, transverse acceleration is zero
        en = [0; 0; 0];
    end

    % Gravitational acceleration in ECEF
    g_ECEF = -gr * er + gt * en;

end
