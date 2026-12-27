function [sat_pos, sat_vel] = generate_satellite_ephemeris(params)
%GENERATE_SATELLITE_EPHEMERIS  Propagates 20 LEO satellites using Keplerian
%  orbital mechanics with added ephemeris errors to simulate TLE-quality data.
%
%  ORBITAL MECHANICS:
%  For a circular orbit, the mean motion (angular velocity) is:
%    n = sqrt(mu / a^3)   [rad/s]
%  where a = R_earth + altitude is the semi-major axis.
%
%  Satellite ECEF position from orbital elements:
%    r_orb = [a*cos(M), a*sin(M), 0]  (in orbital plane)
%  Then rotated by: inclination (i), RAAN (Omega), and argument of perigee (w)
%  using standard 3D rotation matrices R_z and R_x.
%
%  ECEF frame accounts for Earth rotation:
%    theta_GAST = omega_earth * t  (Greenwich Apparent Sidereal Time approx)
%
%  OUTPUT:
%    sat_pos  [N_steps x 3 x N_sat]  ECEF positions [m]  (with eph error)
%    sat_vel  [N_steps x 3 x N_sat]  ECEF velocities [m/s] (with eph error)

N_sat   = params.N_sat;
N_steps = params.N_steps;
t_vec   = params.t_vec;
mu      = params.mu;
Re      = params.R_earth;
omega_e = 7.2921150e-5;  % Earth rotation rate [rad/s]

sat_pos = zeros(N_steps, 3, N_sat);
sat_vel = zeros(N_steps, 3, N_sat);

% ── Generate diverse orbital elements for each satellite ──────────────────
rng(42);  % reproducible constellation for single run

for k = 1:N_sat
    % Semi-major axis (altitude variation)
    alt_k = params.alt_mean + params.alt_std * randn();
    alt_k = max(alt_k, 300e3);  % floor at 300 km
    a_k   = Re + alt_k;

    % Mean motion [rad/s]
    n_k   = sqrt(mu / a_k^3);

    % Orbital plane orientation (distributed across sky)
    inc_k   = deg2rad(50 + 10*randn());          % inclination ~50 deg
    RAAN_k  = deg2rad(mod((k-1)*18 + 5*randn(), 360));  % evenly spaced RAAN
    omega_k = deg2rad(360*rand());               % random argument of perigee
    M0_k    = deg2rad(360*rand());               % random initial mean anomaly

    % ── Propagate each time step ─────────────────────────────────────────
    for ti = 1:N_steps
        t = t_vec(ti);

        % Mean anomaly at time t
        M_t = M0_k + n_k * t;

        % Position in orbital plane (circular orbit => M = true anomaly)
        r_op = a_k * [cos(M_t); sin(M_t); 0];

        % Velocity in orbital plane (tangential, magnitude = n*a)
        v_speed = n_k * a_k;  % orbital speed [m/s]
        v_op    = v_speed * [-sin(M_t); cos(M_t); 0];

        % Rotation matrices (Euler 3-1-3 sequence: RAAN, inc, omega)
        % R = Rz(-RAAN) * Rx(-inc) * Rz(-omega)
        Rz_RAAN  = rot_z(-RAAN_k);
        Rx_inc   = rot_x(-inc_k);
        Rz_omega = rot_z(-omega_k);
        R_orb2eci = Rz_RAAN * Rx_inc * Rz_omega;

        % ECI position and velocity
        r_eci = R_orb2eci * r_op;
        v_eci = R_orb2eci * v_op;

        % ECI → ECEF rotation (Earth spins at omega_e)
        theta = omega_e * t;
        Rz_earth = rot_z(theta);
        r_ecef = Rz_earth * r_eci;

        % Velocity in ECEF: v_ecef = Rz*v_eci + omega_e × r_ecef
        omega_vec = [0; 0; omega_e];
        v_ecef = Rz_earth * v_eci - cross(omega_vec, r_ecef);

        % ── Add ephemeris errors (TLE-like uncertainty) ───────────────────
        pos_err = params.sigma_eph_pos * randn(3,1);
        vel_err = params.sigma_eph_vel * randn(3,1);

        sat_pos(ti, :, k) = r_ecef' + pos_err';
        sat_vel(ti, :, k) = v_ecef' + vel_err';
    end
end
end

%% ── Helper: Rotation Matrices ────────────────────────────────────────────
function R = rot_z(angle)
%ROT_Z  Rotation matrix about Z-axis by angle [rad]
c = cos(angle); s = sin(angle);
R = [c, -s, 0;
     s,  c, 0;
     0,  0, 1];
end

function R = rot_x(angle)
%ROT_X  Rotation matrix about X-axis by angle [rad]
c = cos(angle); s = sin(angle);
R = [1, 0,  0;
     0, c, -s;
     0, s,  c];
end
