function [J_B, CG] = inertia_template(m, vehicle)
% This function calculates the inertia tensor and center of gravity of a
% vehicle based on its current mass.

    m0  = vehicle.gtow; % Total mass of the vehicle at launch [kg]
    mf  = vehicle.m0;   % Mass of the vehicle after fuel consumption [kg]
    I0  = vehicle.I0;   % Inertia tensor of the vehicle at launch [kg*m^2]
    If  = vehicle.If;   % Inertia tensor of the vehicle after fuel consumption [kg*m^2]
    CG0 = vehicle.CG0;  % Center of gravity of the vehicle at launch [m]
    CGf = vehicle.CGf;  % Center of gravity of the vehicle after fuel consumption [m]

    mass_fraction = (m - mf) / (m0 - mf); % Fraction of mass remaining

    J_B = If + mass_fraction * (I0  - If);
    CG  = CGf + mass_fraction * (CG0 - CGf);
end
