run config

models.atmo    = @atmo_ext_ISA;
models.aero    = @aero_template;
models.gravity = @gravity_J4_ECEF;
models.wind    = @wind_template;
models.prop    = @prop_template;
models.inertia = @inertia_template;


m_max = 50e3; % Maximum mass [kg]
m_min = 25e3; % Minimum mass [kg]
L     = 20;   % Vehicle length [m]
R     = 1;    % Vehicle radius [m]

vehicle.gtow = m_max;
vehicle.m0   = m_min;    
vehicle.L    = L;
vehicle.R    = R;

vehicle.CG0 = [-10; 0; 0]; % Initial center of gravity [m]
vehicle.CGf = [-7; 0; 0];  % Final center of gravity [m]

vehicle.I0  = diag([ ...
    0.5 * m_max * R^2; ...        % Ixx
    m_max/12 * (3*R^2 + L^2); ... % Iyy
    m_max/12 * (3*R^2 + L^2)]);   % Izz

vehicle.If  = diag([ ...
    0.5 * m_min * R^2; ...        % Ixx
    m_min/12 * (3*R^2 + L^2); ... % Iyy
    m_min/12 * (3*R^2 + L^2)]);   % Izz

vehicle.CP   = [-12; 0; 0];                             % Center of pressure [m]
vehicle.rEng = [-15; 0; 0];                             % Thrust vector control point [m]

vehicle.S_ref = 2.5; % Reference surface area  [m^2]
vehicle.Ae    = 0.5; % Nozzle exit area [m^2]

constants         = loadconstants();
constants.models  = models;
constants.vehicle = vehicle;

u = [0; 0; 1]; % Control vector (δy, δz, τ) [rad, rad, -]

phi0 = 0; % Initial latitude [rad]
lambda0 = 0; % Initial longitude [rad]

R_ENU_to_ECEF = [ ...
    -sin(lambda0), -sin(phi0)*cos(lambda0),  cos(phi0)*cos(lambda0); ...
     cos(lambda0), -sin(phi0)*sin(lambda0),  cos(phi0)*sin(lambda0); ...
     0,             cos(phi0),               sin(phi0)];

R_ENU_to_BODY = [ ... % Rocket pointing up
    0, 0, 1; ...
    0, 1, 0; ...
   -1, 0, 0];

q_EB0 = rotm2quat(R_ENU_to_BODY * R_ENU_to_ECEF');
q_EB0 = q_EB0 / norm(q_EB0); % Normalize quaternion

r_E0  = [6378237; 0; 0];
v_E0  = [100; 0; 0];
H_B0  = [0; 0; 0];
m0    = 50e3;

x0 = [r_E0(:); v_E0(:); q_EB0(:); H_B0(:); m0(:)];

dynamics = @(t, x) dynamics_6dof_ECEF(t, x, u, constants);

[t, x] = ode45(dynamics, [0 100], x0);

n_int = size(t,1);

r = x(:, 1:3);
v = x(:, 4:6); 
q = x(:, 7:10);
H = x(:, 11:13);
m = x(:, 14);

V = zeros(n_int, 1);
h = zeros(n_int, 1);

J_B{n_int} = {};
CG  = zeros(n_int, 3);

roll  = zeros(n_int, 1);
pitch = zeros(n_int, 1);
yaw   = zeros(n_int, 1);

for i = 1:n_int
    lla = ecef2lla(r(i,:));
    h(i) = lla(3);
    V(i) = norm(v(i,:));
    [I, CGi] = models.inertia(m(i), vehicle);
    CG(i,:) = CGi;
    J_B{i} = I;

    R_ECEF_to_B = quat2rotm(q(i,:));
    R_B_to_ENU  = (R_ECEF_to_B * R_ENU_to_ECEF).';
    
    eul = rotm2eul(R_B_to_ENU, "ZYX");

    roll(i)  = rad2deg(eul(3));
    pitch(i) = rad2deg(eul(2));
    yaw(i)   = rad2deg(eul(1));
end
