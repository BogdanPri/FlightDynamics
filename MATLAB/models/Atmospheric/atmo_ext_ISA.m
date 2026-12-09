function out = atmo_ext_ISA(x, u, const)
% function out = atmo_ext_ISA(h, const)
%ATMO_EXT_ISA Evaluate the extended International Standard Atmosphere model.
%
%   out = ATMO_EXT_ISA(h, const) evaluates atmospheric properties at the
%   specified altitude h using an extended International Standard
%   Atmosphere (ISA) model.
%
%   out = ATMO_EXT_ISA(h) uses the default physical constants returned by
%   LOADCONSTANTS.
%
%   Inputs
%   ------
%   h : scalar
%       Altitude above sea level [m]. The altitude is interpreted directly
%       by the atmospheric model and should be supplied in the required
%       geometric or geopotential form by the calling function.
%
%   const : struct, optional
%       Physical constants used by the atmospheric model:
%           g0    : Standard gravitational acceleration [m/s^2].
%           M     : Molar mass of Earth's air [kg/mol].
%           R_gas : Universal gas constant [J/(mol K)].
%           R_sp  : Specific gas constant for air [J/(kg K)].
%           gamma : Ratio of specific heats for air.
%
%   Outputs
%   -------
%   out : numeric vector
%       Atmospheric properties evaluated at altitude h:
%           out(1) : Static pressure [Pa].
%           out(2) : Static temperature [K].
%           out(3) : Atmospheric density [kg/m^3].
%           out(4) : Speed of sound [m/s].
%
%   Notes
%   -----
%   Atmospheric properties are evaluated using piecewise ISA layers from
%   sea level to 84.852 km. Below sea level, standard sea-level pressure
%   and temperature are used. Above the highest atmospheric layer, pressure
%   is set to zero and temperature is held constant at 186.87 K.
%
%   Atmospheric layer data are stored as persistent variables to avoid
%   repeated initialisation between function calls.
%
%   The function operates directly on altitude and does not interpret the
%   vehicle state vector or coordinate system. Conversion from Cartesian,
%   geodetic, or other state representations should therefore be performed
%   by the calling dynamics model.
%
%   See also LOADCONSTANTS

    if nargin < 2
        const = loadconstants(); % Load default physical constants if not provided
    end


    % Define persistent variables to store atmospheric layer data (avoids re-defining them on each function call)
    persistent base_atmo_layers base_stand_temp base_static_pres base_lapse_rate

    if isempty(base_atmo_layers)
        % Define the base atmospheric layers, static pressures, temperatures, and lapse rates
        base_atmo_layers = [0 11000 20000 32000 47000 51000 71000 84852];
        base_static_pres = [101325 22632.1 5474.89 868.02 110.91 66.94 3.96 0.3734];
        base_stand_temp  = [288.15 216.65 216.65 228.65 270.65 270.65 214.65 186.87];
        base_lapse_rate  = [-0.0065 0 0.001 0.0028 0 -0.0028 -0.002 0];
    end

    r_ECEF = x(1:3); % Extract the position vector in ECEF coordinates from the state vector

    lla = ecef2lla(r_ECEF.'); % Convert ECEF coordinates to latitude, longitude, and altitude
    h = lla(3); % Extract the altitude (in meters) from the LLA coordinates
    % h = norm(r_ECEF) - const.rE; % Calculate altitude above sea level using the Earth's radius
    % h = const.rE * h / (const.rE + h); % geopotential altitude [m]

    if h < base_atmo_layers(1)
        % Below the lowest defined atmospheric layer, use standard sea level conditions
        p   = 101325.0; % Pressure at sea level [Pa]
        T   = 288.15;   % Temperature at sea level [K]
    elseif h > base_atmo_layers(end)
        p = 0.0;    % Pressure at altitudes above the defined layers 
        T = 186.87; % Temperature at altitudes above the defined layers
    else

        % Determine the atmospheric layer based on altitude
        i = find(base_atmo_layers <= h, 1, 'last');

        % Retrieve the base values for the current atmospheric layer
        Hb = base_atmo_layers(i); % Base altitude of the current layer
        Tb = base_stand_temp(i);  % Base temperature of the current layer
        pb = base_static_pres(i); % Base pressure of the current layer
        L  = base_lapse_rate(i);  % Lapse rate of the current layer 

        % Precompute the constant g0*M/R for efficiency
        g0_M_over_R = const.g0 * const.M_air / const.R_gas;

        % Calculate the difference in altitude from the base of the layer
        delta_h = h - Hb; 

        T = Tb + L * delta_h; % Temperature at altitude

        if L == 0
            % Isothermal layer
            p = pb * exp(-g0_M_over_R * delta_h / Tb);
        else 
            % Non-isothermal layer
            p = pb * (Tb / T)^(g0_M_over_R / L);
        end
    end

    rho = p / (const.R_sp * T);           % Density at altitude
    a   = sqrt(const.gamma * const.R_sp * T); % Speed of sound at altitude

    out = [p; T; rho; a]; % Return the results as a vector
end
