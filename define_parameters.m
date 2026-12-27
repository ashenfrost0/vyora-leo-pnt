function params = define_parameters()
%DEFINE_PARAMETERS  Returns all simulation configuration parameters.
%
%  OUTPUT:
%    params  struct containing all system, orbit, noise, filter parameters

%% ── Physical Constants ───────────────────────────────────────────────────
params.c          = 299792458;       % Speed of light [m/s]
params.mu         = 3.986004418e14;  % Earth gravitational parameter [m^3/s^2]
params.R_earth    = 6371000;         % Earth mean radius [m]

%% ── Satellite Constellation ──────────────────────────────────────────────
params.N_sat      = 20;              % Number of LEO satellites
params.alt_mean   = 550e3;           % Mean orbital altitude [m] (Starlink-like)
params.alt_std    = 50e3;            % Altitude variation std [m]
params.f_carrier  = 11.7e9;         % Ku-band downlink carrier [Hz]
params.lambda     = params.c / params.f_carrier;  % Wavelength [m]
params.elev_mask  = 10;             % Elevation mask angle [deg]

%% ── Simulation Time ──────────────────────────────────────────────────────
params.T_total    = 300;            % Total simulation duration [s]
params.dt         = 1.0;            % Time step [s]
params.t_vec      = (0:params.dt:params.T_total)';
params.N_steps    = length(params.t_vec);

%% ── User Dynamics ────────────────────────────────────────────────────────
% User starts at KCT campus, Coimbatore (approx ECEF)
lat0 = 11.024;   lon0 = 76.932;   h0 = 400;  % deg, deg, m
params.user_LLA0  = [lat0, lon0, h0];
params.user_ECEF0 = lla2ecef_custom(lat0, lon0, h0);
params.user_speed = 15;            % User ground speed [m/s] (vehicle)
params.user_heading_rate = 0.005; % Heading change rate [rad/s]

%% ── Measurement Noise ────────────────────────────────────────────────────
% Doppler noise budget:
%   Receiver phase noise: ~0.5 Hz
%   Multipath:            ~1.0 Hz
%   Atmospheric:          ~0.3 Hz
%   Total RSS:            ~1.2 Hz (1-sigma)
params.sigma_doppler  = 1.5;       % Doppler measurement noise std [Hz]
params.sigma_pos_init = 500;       % Initial position uncertainty [m]
params.sigma_vel_init = 10;        % Initial velocity uncertainty [m/s]

%% ── Ephemeris Error Model ────────────────────────────────────────────────
% Satellite position/velocity errors from TLE propagation
params.sigma_eph_pos  = 10;        % Satellite position error std [m]
params.sigma_eph_vel  = 0.05;      % Satellite velocity error std [m/s]

%% ── Extended Kalman Filter ───────────────────────────────────────────────
% State vector: x = [px, py, pz, vx, vy, vz]  (ECEF, m and m/s)
params.Q_pos      = 0.1^2;         % Process noise: position [m^2]
params.Q_vel      = 0.5^2;         % Process noise: velocity [m^2/s^2]
params.R_doppler  = params.sigma_doppler^2;  % Measurement noise variance [Hz^2]

%% ── Least Squares ────────────────────────────────────────────────────────
params.ls_max_iter   = 10;         % Maximum LS iterations
params.ls_conv_thr   = 0.01;       % Convergence threshold [m]

%% ── Monte Carlo ──────────────────────────────────────────────────────────
params.mc_runs    = 100;           % Number of Monte Carlo trials

fprintf('  Parameters loaded: %d sats | %.0fs sim | %.1fHz Doppler noise\n', ...
    params.N_sat, params.T_total, params.sigma_doppler);
end
