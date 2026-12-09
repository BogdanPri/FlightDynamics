run config

% Falling sphere test case

function [F, m_dot] = prop_none(~, ~, ~)
    F = zeros(3,1);
    m_dot = 0;
end

function [J, CG] = inertia_constant(~, ~)
    J = diag([3.6, 3.6, 3.6]); % Inertia tensor [slug-ft^2]
    CG = [0; 0; 0];            % Center of gravity [ft]
end

function [CD, CY, CL] = aero_constant(~, ~, ~, ~)
    CD = 0.1;
    CY = 0.0;
    CL = 0.0;
end

models.dynamics = @dynamics_6dof_ECEF;
models.atmo     = @atmo_ext_ISA;
models.aero     = @aero_constant;
models.gravity  = @gravity_J4_ECEF;
models.wind     = @wind_template;
models.prop     = @prop_none;
models.inertia  = @inertia_constant;

vehicle.CP   = [0; 0; 0];  % Center of pressure [ft]
vehicle.rEng = [0; 0; 0];  % Thrust vector control point [ft]
vehicle.S_ref = 0.1963495; % Reference surface area  [ft^2]

constants = loadconstants_imperial();

constants.vehicle = vehicle; 
constants.models  = models;

constants.wE = 0; % Non-rotating Earth [rad/s]

u = [0; 0; 0]; % Control vector (δy, δz, τ) [rad, rad, -]

h   = 30e3; % Initial altitude [ft] 
lat = 0;   % Initial latitude [rad]
lon = 0;   % Initial longitude [rad]

R_ENU_to_ECEF = [ ...
    -sin(lon), -sin(lat)*cos(lon),  cos(lat)*cos(lon); ...
     cos(lon), -sin(lat)*sin(lon),  cos(lat)*sin(lon); ...
     0,        cos(lat),            sin(lat)];

wgs84 = wgs84Ellipsoid('foot');
[X,Y,Z] = geodetic2ecef(lat, lon, h, wgs84);
r_E0 = [X,Y,Z];
v_E0 = [0; 0; 0]; % Initial velocity [ft/s]

q_EB0 = rotm2quat(R_ENU_to_ECEF');
q_EB0 = q_EB0 / norm(q_EB0); % Normalize quaternion

H_B0 = [0; 0; 0]; % Initial angular momentum [slug-ft^2/s]
m0   = 1;         % Initial mass [slug]

x0 = [r_E0(:); v_E0(:); q_EB0(:); H_B0(:); m0(:)];

dynamics = @(t, x) dynamics_6dof_ECEF(t, x, u, constants);

[t, x] = ode45(dynamics, [0 30], x0);

n_int = size(t,1);

r = x(:, 1:3);
v = x(:, 4:6); 
q = x(:, 7:10);
H = x(:, 11:13);
m = x(:, 14);

V   = zeros(n_int, 1);
h   = zeros(n_int, 1);
lat = zeros(n_int, 1);
lon = zeros(n_int, 1);

J_B{n_int} = {};
CG  = zeros(n_int, 3);

roll  = zeros(n_int, 1);
pitch = zeros(n_int, 1);
yaw   = zeros(n_int, 1);

for i = 1:n_int
    [lat(i), lon(i), h(i)] = ecef2geodetic(r(i,1), r(i,2), r(i,3), wgs84);
    V(i) = norm(v(i,:));
    [I, CGi] = models.inertia(m(i), vehicle);
    CG(i,:) = CGi;
    J_B{i} = I;

    R_ECEF_to_B = quat2rotm(q(i,:));
    R_B_to_ENU  = R_ENU_to_ECEF';
    
    eul = rotm2eul(R_B_to_ENU, "ZYX");

    roll(i)  = rad2deg(eul(3));
    pitch(i) = rad2deg(eul(2));
    yaw(i)   = rad2deg(eul(1));
end
