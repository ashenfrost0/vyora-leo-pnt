function stats = compute_statistics(pos_true, pos_ls, pos_ekf, GDOP, vis_mask, params)
%COMPUTE_STATISTICS  Calculates positioning accuracy metrics.
%
%  METRICS:
%  ─────────────────────────────────────────────────────────────────────────
%  Position Error (3D):
%    err(t) = ||pos_est(t) - pos_true(t)||_2   [m]
%
%  RMSE:
%    RMSE = sqrt( (1/N) * sum_{t=1}^{N} ||pos_est(t) - pos_true(t)||^2 )
%
%  CEP (Circular Error Probable, 50th percentile of 3D error):
%    CEP50 = median(err)
%
%  CEP95 = 95th percentile of 3D error
%
%  GDOP (Geometric Dilution of Precision):
%    GDOP = sqrt(trace(inv(H_pos' * H_pos)))
%    Interpreted as: sigma_position = GDOP * sigma_measurement
%    Good: GDOP < 3 | Moderate: 3-6 | Poor: > 6
%
%  Visibility statistics:
%    avg_sats = mean number of visible satellites per epoch

% ── Valid epochs ──────────────────────────────────────────────────────────
N_steps = params.N_steps;
valid   = 5:N_steps;  % skip first few epochs (EKF convergence transient)

% ── 3D position errors ────────────────────────────────────────────────────
err_ls  = zeros(N_steps,1);
err_ekf = zeros(N_steps,1);

for ti = 1:N_steps
    err_ls(ti)  = norm(pos_ls(ti,:)  - pos_true(ti,:));
    err_ekf(ti) = norm(pos_ekf(ti,:) - pos_true(ti,:));
end

% ── RMSE ──────────────────────────────────────────────────────────────────
stats.RMSE_ls  = sqrt(mean(err_ls(valid).^2));
stats.RMSE_ekf = sqrt(mean(err_ekf(valid).^2));

% ── CEP50, CEP95 ─────────────────────────────────────────────────────────
stats.CEP50_ls  = median(err_ls(valid));
stats.CEP50_ekf = median(err_ekf(valid));
stats.CEP95_ls  = prctile(err_ls(valid), 95);
stats.CEP95_ekf = prctile(err_ekf(valid), 95);

% ── Max error ─────────────────────────────────────────────────────────────
stats.max_err_ls  = max(err_ls(valid));
stats.max_err_ekf = max(err_ekf(valid));

% ── GDOP statistics ───────────────────────────────────────────────────────
gdop_valid = GDOP(~isnan(GDOP));
if ~isempty(gdop_valid)
    stats.GDOP_mean = mean(gdop_valid);
    stats.GDOP_min  = min(gdop_valid);
    stats.GDOP_max  = max(gdop_valid);
else
    stats.GDOP_mean = NaN;
    stats.GDOP_min  = NaN;
    stats.GDOP_max  = NaN;
end

% ── Satellite visibility ──────────────────────────────────────────────────
n_vis_per_epoch   = sum(vis_mask, 2);
stats.avg_sats    = mean(n_vis_per_epoch);
stats.min_sats    = min(n_vis_per_epoch);
stats.max_sats    = max(n_vis_per_epoch);

% ── EKF improvement factor ────────────────────────────────────────────────
stats.improvement = stats.RMSE_ls / max(stats.RMSE_ekf, 0.001);

% Store error vectors for plotting
stats.err_ls  = err_ls;
stats.err_ekf = err_ekf;
end

%% ─────────────────────────────────────────────────────────────────────────
function print_statistics(results, mc_results, params)
%PRINT_STATISTICS  Formatted console output of accuracy report.

s = results.stats;

fprintf('\n╔══════════════════════════════════════════╗\n');
fprintf('║    COGNITIVE LEO-PNT ACCURACY REPORT     ║\n');
fprintf('╠══════════════════════════════════════════╣\n');
fprintf('║  SIMULATION PARAMETERS                   ║\n');
fprintf('║  %-20s  %8d       ║\n', 'Satellites:', params.N_sat);
fprintf('║  %-20s  %8.0f s     ║\n', 'Duration:', params.T_total);
fprintf('║  %-20s  %8.1f Hz    ║\n', 'Doppler noise σ:', params.sigma_doppler);
fprintf('║  %-20s  %8.0f m     ║\n', 'Eph. pos error σ:', params.sigma_eph_pos);
fprintf('╠══════════════════════════════════════════╣\n');
fprintf('║  SATELLITE GEOMETRY                      ║\n');
fprintf('║  %-20s  %8.1f       ║\n', 'Avg visible sats:', s.avg_sats);
fprintf('║  %-20s  %8.1f       ║\n', 'GDOP mean:', s.GDOP_mean);
fprintf('║  %-20s  %8.2f–%-5.2f  ║\n', 'GDOP range:', s.GDOP_min, s.GDOP_max);
fprintf('╠══════════════════════════════════════════╣\n');
fprintf('║  LEAST SQUARES PERFORMANCE               ║\n');
fprintf('║  %-20s  %8.1f m     ║\n', 'RMSE:', s.RMSE_ls);
fprintf('║  %-20s  %8.1f m     ║\n', 'CEP50:', s.CEP50_ls);
fprintf('║  %-20s  %8.1f m     ║\n', 'CEP95:', s.CEP95_ls);
fprintf('║  %-20s  %8.1f m     ║\n', 'Max error:', s.max_err_ls);
fprintf('╠══════════════════════════════════════════╣\n');
fprintf('║  EKF PERFORMANCE                         ║\n');
fprintf('║  %-20s  %8.1f m     ║\n', 'RMSE:', s.RMSE_ekf);
fprintf('║  %-20s  %8.1f m     ║\n', 'CEP50:', s.CEP50_ekf);
fprintf('║  %-20s  %8.1f m     ║\n', 'CEP95:', s.CEP95_ekf);
fprintf('║  %-20s  %8.1f m     ║\n', 'Max error:', s.max_err_ekf);
fprintf('║  %-20s  %8.1fx      ║\n', 'Improvement vs LS:', s.improvement);
fprintf('╠══════════════════════════════════════════╣\n');

if ~isempty(mc_results)
    fprintf('║  MONTE CARLO (%3d runs)                  ║\n', params.mc_runs);
    fprintf('║  %-20s  %8.1f m     ║\n', 'RMSE mean (EKF):', mean(mc_results.RMSE_ekf));
    fprintf('║  %-20s  %8.1f m     ║\n', 'RMSE std:', std(mc_results.RMSE_ekf));
    fprintf('║  %-20s  %8.1f m     ║\n', 'CEP95 mean:', mean(mc_results.CEP95_ekf));
    fprintf('╠══════════════════════════════════════════╣\n');
end
fprintf('╚══════════════════════════════════════════╝\n');
end
