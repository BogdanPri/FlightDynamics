function Const = loadconstants_imperial()
%LOADCONSTANTS_IMPERIAL Load physical constants in coherent imperial units.
%   Uses feet, seconds, slugs, pounds-force, degrees Rankine, and lb-moles.
%   Requires loadconstants from the Constants folder on the MATLAB path.
%
%   aE, bE, rE, AU  Length [ft]
%   wE              Earth rotation rate [rad/s]
%   g0              Standard gravity [ft/s^2]
%   mu              Earth gravitational parameter [ft^3/s^2]
%   c               Speed of light [ft/s]
%   T_abs           Absolute temperature at 0 deg C [deg R]
%   kB              Boltzmann constant [ft*lbf/deg R]
%   sb              Stefan-Boltzmann constant [ft*lbf/(s*ft^2*deg R^4)]
%   NA              Avogadro constant [1/lbmol]
%   R_gas           Universal gas constant [ft*lbf/(lbmol*deg R)]
%   M_air           Molar mass of dry air [slug/lbmol]
%   R_sp            Specific gas constant for dry air [ft*lbf/(slug*deg R)]
%   flatE, eE, J2, J3, J4, gamma are dimensionless.

persistent C

if isempty(C)
    si = loadconstants();
    ft_per_m = 1 / 0.3048;
    degR_per_K = 9 / 5;
    kg_per_lbm = 0.45359237;
    mol_per_lbmol = 1000 * kg_per_lbm;
    N_per_lbf = kg_per_lbm * si.g0;
    kg_per_slug = N_per_lbf * ft_per_m;
    ftlbf_per_J = ft_per_m / N_per_lbf;

    C = si;
    C.aE = si.aE * ft_per_m;
    C.bE = si.bE * ft_per_m;
    C.rE = si.rE * ft_per_m;
    C.g0 = si.g0 * ft_per_m;
    C.mu = si.mu * ft_per_m^3;
    C.AU = si.AU * ft_per_m;
    C.c = si.c * ft_per_m;
    C.T_abs = si.T_abs * degR_per_K;
    C.kB = si.kB * ftlbf_per_J / degR_per_K;
    C.sb = si.sb * ftlbf_per_J / (ft_per_m^2 * degR_per_K^4);
    C.NA = si.NA * mol_per_lbmol;
    C.R_gas = C.NA * C.kB;
    C.M_air = si.M_air * mol_per_lbmol / kg_per_slug;
    C.R_sp = C.R_gas / C.M_air;
end

Const = C;
end
