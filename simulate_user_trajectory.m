function user_traj = simulate_user_trajectory(params)
%SIMULATE_USER_TRAJECTORY  Generates realistic 3D user motion in ECEF.
%
%  USER MOTION MODEL:
%  The user moves on the Earth's surface with:
%    - Constant speed in horizontal plane (tangent to Earth)
%    - Slowly varying heading (smooth turns)
%    - Fixed altitude (ground vehicle)
%
%  LOCAL COORDINATE FRAME (ENU → ECEF):
%  At each position (lat, lon), the local East-North-Up unit vectors are:
%    e_East  = [-sin(lon),        cos(lon),       0          ]
%    e_North = [-sin(lat)cos(lon), -sin(lat)sin(lon), cos(lat)]
%    e_Up    = [ cos(lat)cos(lon),  cos(lat)sin(lon), sin(lat)]
%
%  Velocity in ECEF:
%    v_ecef = v_e * e_East + v_n * e_North
%  where v_e = speed*sin(heading), v_n = speed*cos(heading)
%
%  OUTPUT:
%    user_traj  struct with fields:
%      .pos_true  [N_steps x 3]  True ECEF position [m]
%      .vel_true  [N_steps x 3]  True ECEF velocity [m/s]
%      .LLA       [N_steps x 3]  [lat(deg), lon(deg), h(m)]

N_steps = params.N_steps;
dt      = params.dt;
speed   = params.user_speed;
heading_rate = params.user_heading_rate;

% Preallocate
pos_true = zeros(N_steps, 3);
vel_true = zeros(N_steps, 3);
LLA_true = zeros(N_steps, 3);

% Initial state
lat = deg2rad(params.user_LLA0(1));
lon = deg2rad(params.user_LLA0(2));
h   = params.user_LLA0(3);
heading = pi/4;   % initial heading: NE

for ti = 1:N_steps
    % ── Convert LLA → ECEF ───────────────────────────────────────────────
    % WGS-84 ellipsoid parameters
    a_wgs = 6378137.0;           % semi-major axis [m]
    f_wgs = 1/298.257223563;     % flattening
    b_wgs = a_wgs*(1-f_wgs);    % semi-minor axis [m]
    e2    = 1 - (b_wgs/a_wgs)^2; % eccentricity squared

    N_phi = a_wgs / sqrt(1 - e2*sin(lat)^2);  % radius of curvature

    X = (N_phi + h) * cos(lat) * cos(lon);
    Y = (N_phi + h) * cos(lat) * sin(lon);
    Z = (N_phi*(1 - e2) + h) * sin(lat);
    pos_true(ti, :) = [X, Y, Z];
    LLA_true(ti, :) = [rad2deg(lat), rad2deg(lon), h];

    % ── Local ENU basis vectors ───────────────────────────────────────────
    e_E = [-sin(lon),             cos(lon),            0        ];
    e_N = [-sin(lat)*cos(lon), -sin(lat)*sin(lon),  cos(lat)  ];
    % e_U = [ cos(lat)*cos(lon),  cos(lat)*sin(lon),  sin(lat) ];  % unused

    % ── Velocity in ECEF ─────────────────────────────────────────────────
    v_e = speed * sin(heading);   % East component
    v_n = speed * cos(heading);   % North component
    vel_true(ti, :) = v_e * e_E + v_n * e_N;

    % ── Propagate state (Euler integration) ──────────────────────────────
    if ti < N_steps
        % Update heading with sinusoidal variation (realistic turning)
        heading = heading + heading_rate * sin(0.01 * params.t_vec(ti));

        % Advance position along the surface
        % Using small-angle arc approximation:
        %   d_lat = (v_n / (N_phi + h)) * dt
        %   d_lon = (v_e / ((N_phi + h)*cos(lat))) * dt
        d_lat = (v_n / (N_phi + h)) * dt;
        d_lon = (v_e / ((N_phi + h) * cos(lat + d_lat/2) + 1e-10)) * dt;

        lat = lat + d_lat;
        lon = lon + d_lon;
    end
end

user_traj.pos_true = pos_true;
user_traj.vel_true = vel_true;
user_traj.LLA      = LLA_true;
end
