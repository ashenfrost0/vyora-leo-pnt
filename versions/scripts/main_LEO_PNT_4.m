%% =========================================================================
%  COGNITIVE OPPORTUNISTIC LEO-PNT NAVIGATION SYSTEM
%  Main Simulation Script
%
%  SYSTEM OVERVIEW:
%  This simulation models a passive positioning system that exploits
%  Doppler shift measurements from commercial LEO satellites
%  (Starlink/OneWeb/Kuiper-like) without requiring satellite cooperation.
%
%  SIGNAL MODEL:
%  Observed Doppler shift:
%    f_d = -f_c/c * dot(v_rel, los_hat) + noise
%  where:
%    f_c   = carrier frequency (Hz)
%    c     = speed of light (m/s)
%    v_rel = relative velocity vector (sat - user) [m/s]
%    los_hat = unit line-of-sight vector from user to satellite
%
%  POSITIONING:
%    1. Least Squares (LS) — linearized Doppler observation equations
%    2. Extended Kalman Filter (EKF) — recursive state estimation
%
%  Author: Cognitive LEO-PNT Simulation Framework
%  Compatible: MATLAB R2020b+
% =========================================================================

clear; clc; close all;

fprintf('==============================================\n');
fprintf('  COGNITIVE OPPORTUNISTIC LEO-PNT SIMULATOR  \n');
fprintf('==============================================\n\n');

%% ── SIMULATION PARAMETERS ────────────────────────────────────────────────
params = define_parameters();

%% ── SINGLE RUN (Full Visual Output) ─────────────────────────────────────
fprintf('[1/3] Running single detailed simulation...\n');
[results_single, sat_traj, user_traj] = run_single_simulation(params);
plot_all_results(results_single, sat_traj, user_traj, params);

%% ── MONTE CARLO SIMULATION ───────────────────────────────────────────────
fprintf('\n[2/3] Running Monte Carlo simulation (%d runs)...\n', params.mc_runs);
mc_results = run_monte_carlo(params);

%% ── STATISTICS & REPORT ──────────────────────────────────────────────────
fprintf('\n[3/3] Computing accuracy statistics...\n');
print_statistics(results_single, mc_results, params);
plot_monte_carlo_results(mc_results, params);

fprintf('\n✓ Simulation complete.\n');
