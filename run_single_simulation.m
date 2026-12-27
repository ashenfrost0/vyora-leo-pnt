function [results, sat_traj, user_traj] = run_single_simulation(params, seed)
%RUN_SINGLE_SIMULATION  Runs one complete LEO-PNT simulation trial.
%
%  PIPELINE:
%    1. Generate satellite ephemerides (20 LEO orbits)
%    2. Simulate user 3D trajectory
%    3. Compute Doppler measurements + noise
%    4. Least Squares position estimation
%    5. EKF refinement
%    6. Compute accuracy statistics
%
%  INPUTS:
%    params  simulation parameter struct
%    seed    (optional) RNG seed for Monte Carlo reproducibility
%
%  OUTPUTS:
%    results   struct with estimates and metrics
%    sat_traj  struct with satellite positions/velocities
%    user_traj struct with true user trajectory

if nargin < 2, seed = 42; end
rng(seed);

% ── Step 1: Satellite Ephemeris ───────────────────────────────────────────
fprintf('    Generating satellite ephemerides... ');
tic;
[sat_pos, sat_vel] = generate_satellite_ephemeris(params);
fprintf('done (%.1fs)\n', toc);

sat_traj.sat_pos = sat_pos;
sat_traj.sat_vel = sat_vel;

% ── Step 2: User Trajectory ───────────────────────────────────────────────
fprintf('    Simulating user trajectory...       ');
tic;
user_traj = simulate_user_trajectory(params);
fprintf('done (%.1fs)\n', toc);

% ── Step 3: Doppler Measurements ─────────────────────────────────────────
fprintf('    Generating Doppler measurements...  ');
tic;
[doppler_meas, doppler_true, vis_mask, geometry] = ...
    generate_doppler_measurements(sat_pos, sat_vel, user_traj, params);
fprintf('done (%.1fs)\n', toc);

% Visibility report
n_vis_avg = mean(sum(vis_mask, 2));
fprintf('    Avg visible satellites: %.1f / %d\n', n_vis_avg, params.N_sat);

% ── Step 4: Least Squares ─────────────────────────────────────────────────
fprintf('    Running Least Squares estimator...  ');
tic;
[pos_ls, vel_ls, ls_valid, GDOP] = ...
    least_squares_estimator(doppler_meas, sat_pos, sat_vel, vis_mask, params);
fprintf('done (%.1fs)\n', toc);

% ── Step 5: Extended Kalman Filter ────────────────────────────────────────
fprintf('    Running Extended Kalman Filter...   ');
tic;
[pos_ekf, vel_ekf, P_hist] = ...
    extended_kalman_filter(doppler_meas, sat_pos, sat_vel, vis_mask, pos_ls, params);
fprintf('done (%.1fs)\n', toc);

% ── Step 6: Statistics ────────────────────────────────────────────────────
stats = compute_statistics(user_traj.pos_true, pos_ls, pos_ekf, GDOP, vis_mask, params);

% ── Package results ───────────────────────────────────────────────────────
results.pos_ls       = pos_ls;
results.vel_ls       = vel_ls;
results.pos_ekf      = pos_ekf;
results.vel_ekf      = vel_ekf;
results.P_hist       = P_hist;
results.doppler_meas = doppler_meas;
results.doppler_true = doppler_true;
results.vis_mask     = vis_mask;
results.geometry     = geometry;
results.GDOP         = GDOP;
results.ls_valid     = ls_valid;
results.stats        = stats;
end
