function Const = loadconstants()
%LOADCONSTANTS Load universal physical, gravitational, and astronomical constants.
%
%   const = LOADCONSTANTS() returns a struct containing physical,
%   gravitational, astronomical, and atmospheric constants.
%
%   Outputs
%   -------
%   const : struct
%       Structure containing the following physical constants:
%
%       Earth ellipsoidal model (WGS-84):
%           aE    : Equatorial radius [m].
%           flatE : Flattening, 1/298.257223563 [-].
%           bE    : Polar radius [m].
%           eE    : First eccentricity, [-].
%           wE    : Angular rotation rate [rad/s].
%           rE    : Mean radius [m].
%
%       Gravitational:
%           g0 : Standard gravitational acceleration [m/s^2].
%           mu : Standard gravitational parameter, mu = GM [m^3/s^2].
%           J2 : Second zonal harmonic [-].
%           J3 : Third zonal harmonic [-].
%           J4 : Fourth zonal harmonic [-].
%
%       Astronomical:
%           AU : Astronomical unit [m].
%
%       Physical:
%           c     : Speed of light in vacuum [m/s].
%           T_abs : Absolute temperature offset (0 deg C in K) [K].
%           R_gas : Universal gas constant [J/(mol K)].
%           kB    : Boltzmann constant [J/K].
%           sb    : Stefan-Boltzmann constant [W/(m^2 K^4)].
%           NA    : Avogadro constant [1/mol].
%
%       Air:
%           R_sp  : Specific gas constant for dry air [J/(kg K)].
%           M     : Molar mass of dry air [kg/mol].
%           gamma : Ratio of specific heats for air [-].
%
%   Notes
%   -----
%   Physical constants are initialised once and cached using a persistent
%   variable to avoid repeated initialisation between function calls.
%   The cache is cleared when the function is removed from memory, e.g.,
%   using CLEAR LOADCONSTANTS.
%
%   The astronomical unit (AU) follows the IAU 2012 definition. The
%   superseded IAU 2009 value (149597870.691e3 m) is retained as a
%   comment in the implementation for reference.
%
%   The eccentricity (eE) and flattening (flatE) are derivable from the
%   equatorial and polar radii (aE, bE), but are explicitly defined
%   using their WGS-84 values for consistency.
%
%   References
%   ----------
%   [1] WGS-84: World Geodetic System 1984.
%   [2] IERS: IERS Numerical Standards.
%   [3] IAU: IAU 2012 System of Astronomical Constants.
%   [4] IUPAC: IUPAC recommended values.
%   [5] CODATA: CODATA recommended values.

persistent C

if isempty(C)
    C = struct();

    %%%%%%%%%%%%%% - CONSTANTS FOR EARTH ELLIPSOIDAL MODEL - %%%%%%%%%%%%%%

    % WGS-84 ellipsoidal model constants for Earth
    C.aE    = 6378137.00;           % Equatorial radius [m] [1]
    C.flatE = 1.0 / 298.257223563;  % Earth flattening [1]
    C.wE    = 7.292115e-5;          % Angular rotation [rad/s] [1]
    C.rE    = 6375253.0;            % Mean radius [m]

    % Derived constants for Earth ellipsoidal model 
    C.bE    = C.aE * (1 - C.flatE);        % Polar radius [m] [1]
    C.eE    = sqrt(2*C.flatE - C.flatE^2); % Eccentricity: sqrt(1-(bE/aE)²) [1]

    %%%%%%%%%%%%%%%%%%%%% - GRAVITATIONAL CONSTANTS - %%%%%%%%%%%%%%%%%%%%%

    C.g0 = 9.80665;         % Gravity at sea level [m/s²]
    C.mu = 3.986004418e14;  % Std. Grav. Param. (μ=GM) [m³/s²] [2]
    C.J2 = 1.0826359e-3;    % Second zonal harmonic [2]
    C.J3 = 2.532153e-7;     % Third zonal harmonic [2]
    C.J4 = 1.6109876e-7;    % Fourth zonal harmonic [2]

    %%%%%%%%%%%%%%%%%%%%% - ASTRONOMICAL CONSTANTS - %%%%%%%%%%%%%%%%%%%%%%

    % C.AU = 149597870.691e3;  % Astronomical Unit [m] (IAU 2009)
    C.AU = 149597870700.0;     % Astronomical Unit [m] (IAU 2012) [3]

    %%%%%%%%%%%%%%%%%%%%%%% - PHYSICAL CONSTANTS - %%%%%%%%%%%%%%%%%%%%%%%%

    C.c     = 299792458.0;    % Speed of light [m/s]
    C.T_abs = 273.15;         % Absolute temperature [K] [4]
    C.kB    = 1.3806488e-23;  % Boltzmann constant [J/K] [5]
    C.sb    = 5.670373e-8;    % Stefan-Boltzmann constant [W/(m²·K⁴)] [5]
    C.NA    = 6.02214076e23;  % Avogadro's number [1/mol]
    C.R_gas = C.NA * C.kB;    % Universal gas constant [J/(K·mol)] [4]

    %%%%%%%%%%%%%%%%%%%%% - AIR PHYSICAL CONSTANTS - %%%%%%%%%%%%%%%%%%%%%%

    C.M_air = 0.0289644;         % Molar mass of Earth's air [kg/mol]
    C.gamma = 1.4;               % Heat capacity ratio for air [-]
    C.R_sp  = C.R_gas / C.M_air; % Specific gas constant for dry air [J/(kg·K)]

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end

Const = C;
