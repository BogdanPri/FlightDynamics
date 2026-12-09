function g_ECEF = gravity_J4_ECEF(r_ECEF, const)
% GRAVITY_J4_ECEF  Gravitational acceleration with zonal harmonics J2, J3 and J4.
%
%   g_ECEF = GRAVITY_J4_ECEF(r_ECEF, const)
%   returns the gravitational acceleration at position r_ECEF, from the
%   point-mass term plus the J2, J3 and J4 zonal harmonics of the Earth's
%   potential. The result is gravitation only: it does NOT include the
%   centrifugal acceleration due to Earth rotation.
%
%   Inputs:
%     r_ECEF   [3 x 1] Position in ECEF (row or column) [m]
%     const    struct with fields:
%                mu   Gravitational parameter GM          [m^3/s^2]
%                rE   Reference (equatorial) radius       [m]
%                J2   Second zonal harmonic coefficient   [-]
%                J3   Third zonal harmonic coefficient    [-]
%                J4   Fourth zonal harmonic coefficient   [-]
%
%   Outputs:
%     g_ECEF   [3 x 1] Gravitational acceleration in ECEF [m/s^2]
%
%   Model:
%     U      = mu/r * (1 - sum_{n=2..4} Jn * k^n * Pn(sin_phi)),  k = rE/r
%     g_ECEF = -gr * er + gt * en
%     gr     = mu/r^2 * (1 - 1.5*J2*(3*sin_phi^2 - 1)*k^2
%                          - 2*J3*sin_phi*(5*sin_phi^2 - 3)*k^3
%                          - (5/8)*J4*(35*sin_phi^4 - 30*sin_phi^2 + 3)*k^4)
%     gt     = -3*mu*cos_phi*k^2/r^2 * (sin_phi*(J2 + (5/6)*J4*(7*sin_phi^2 - 3)*k^2)
%                                       + 0.5*J3*(5*sin_phi^2 - 1)*k)
%     where er is the unit radial vector, en the unit northward vector, and
%     phi the geocentric latitude.
%
%   Conventions:
%     - Latitude is geocentric (sin_phi = z/r), not geodetic.
%     - The coefficients follow the sign convention of the potential above,
%       so J2 is positive (about 1.08263e-3 for Earth), while J3 and J4 are
%       negative (about -2.5327e-6 and -1.6196e-6). Check that your values
%       match this convention.
%     - gr is the inward magnitude; the radial part of g_ECEF is -gr * er.
%     - Zonal harmonics are axisymmetric about the polar axis, so no Earth
%       rotation angle is needed and ECEF and ECI components are identical.
%
%   Assumptions and limitations:
%     - Tesseral and sectorial harmonics (longitude dependence) are ignored.
%     - At the poles (cos_phi <= 1e-12) the northward direction is undefined
%       and the transverse term is set to zero, which is correct there since
%       it scales with cos_phi.
%     - Not defined at r = 0.
%
%   Example:
%     const.mu = 3.986004418e14;   const.rE = 6378137;
%     const.J2 = 1.08263e-3;       const.J3 = -2.5327e-6;   const.J4 = -1.6196e-6;
%     g = gravity_J4_ECEF([const.rE; 0; 0], const);   % equator, surface
%
%   See also: DYNAMICS_6DOF_ECEF, NORM, HYPOT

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
