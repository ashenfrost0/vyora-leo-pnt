function mc_results = run_monte_carlo(params)
%RUN_MONTE_CARLO  Executes N_runs independent simulations with varied noise seeds.
%
%  Each run uses a different RNG seed, creating statistically independent
%  noise realizations for:
%    - Satellite ephemeris errors
%    - Doppler measurement noise
%    - User trajectory perturbations
%
%  Statistics collected per run:
%    - RMSE (LS and EKF)
%    - CEP50, CEP95
%    - Mean GDOP
%    - Avg visible satellites

N_runs = params.mc_runs;

mc_results.RMSE_ls    = zeros(N_runs,1);
mc_results.RMSE_ekf   = zeros(N_runs,1);
mc_results.CEP50_ekf  = zeros(N_runs,1);
mc_results.CEP95_ekf  = zeros(N_runs,1);
mc_results.GDOP_mean  = zeros(N_runs,1);
mc_results.avg_sats   = zeros(N_runs,1);
mc_results.improvement = zeros(N_runs,1);

% Progress bar
fprintf('    [');
prog_step = max(1, floor(N_runs/20));

for run = 1:N_runs
    if mod(run, prog_step) == 0
        fprintf('=');
    end

    try
        % Run simulation with unique seed
        [results_r, ~, ~] = run_single_simulation(params, run*137);

        s = results_r.stats;
        mc_results.RMSE_ls(run)    = s.RMSE_ls;
        mc_results.RMSE_ekf(run)   = s.RMSE_ekf;
        mc_results.CEP50_ekf(run)  = s.CEP50_ekf;
        mc_results.CEP95_ekf(run)  = s.CEP95_ekf;
        mc_results.GDOP_mean(run)  = s.GDOP_mean;
        mc_results.avg_sats(run)   = s.avg_sats;
        mc_results.improvement(run) = s.improvement;

    catch ME
        warning('MC run %d failed: %s', run, ME.message);
        mc_results.RMSE_ekf(run) = NaN;
    end
end
fprintf('] done\n');

% Remove failed runs
valid_runs = ~isnan(mc_results.RMSE_ekf);
fn = fieldnames(mc_results);
for fi = 1:length(fn)
    mc_results.(fn{fi}) = mc_results.(fn{fi})(valid_runs);
end

fprintf('    Valid runs: %d / %d\n', sum(valid_runs), N_runs);
end

%% ─────────────────────────────────────────────────────────────────────────
function plot_monte_carlo_results(mc_results, params)
%PLOT_MONTE_CARLO_RESULTS  Visualises Monte Carlo distribution of errors.

figure('Name','LEO-PNT: Monte Carlo Analysis','Position',[400,100,1100,600]);

% ── RMSE distribution ─────────────────────────────────────────────────────
subplot(2,3,1);
histogram(mc_results.RMSE_ls, 20, 'FaceColor','r','FaceAlpha',0.6,...
          'DisplayName','LS'); hold on;
histogram(mc_results.RMSE_ekf, 20, 'FaceColor','g','FaceAlpha',0.6,...
          'DisplayName','EKF');
xlabel('RMSE [m]'); ylabel('Count');
title(sprintf('RMSE Distribution\n(μ_{EKF}=%.1fm, σ=%.1fm)', ...
    mean(mc_results.RMSE_ekf), std(mc_results.RMSE_ekf)));
legend; grid on;

% ── CEP95 distribution ────────────────────────────────────────────────────
subplot(2,3,2);
histogram(mc_results.CEP95_ekf, 20, 'FaceColor','steelblue','FaceAlpha',0.8);
xlabel('CEP95 [m]'); ylabel('Count');
title(sprintf('CEP95 Distribution (EKF)\nμ=%.1fm', mean(mc_results.CEP95_ekf)));
grid on;

% ── GDOP distribution ────────────────────────────────────────────────────
subplot(2,3,3);
histogram(mc_results.GDOP_mean, 20, 'FaceColor','orange','FaceAlpha',0.8);
xlabel('Mean GDOP'); ylabel('Count');
title(sprintf('GDOP Distribution\nμ=%.2f', mean(mc_results.GDOP_mean)));
xline(3,'r--','Good'); xline(6,'r-','Poor'); grid on;

% ── RMSE vs GDOP scatter ─────────────────────────────────────────────────
subplot(2,3,4);
scatter(mc_results.GDOP_mean, mc_results.RMSE_ekf, 40, ...
        mc_results.improvement, 'filled');
colorbar; xlabel('Mean GDOP'); ylabel('EKF RMSE [m]');
title('RMSE vs GDOP (colored by improvement)'); grid on;

% ── Improvement factor ────────────────────────────────────────────────────
subplot(2,3,5);
histogram(mc_results.improvement, 20, 'FaceColor','purple','FaceAlpha',0.7);
xlabel('EKF/LS Improvement Factor'); ylabel('Count');
title(sprintf('EKF Improvement over LS\nMedian = %.1fx', ...
    median(mc_results.improvement)));
xline(1,'k--','No improvement'); grid on;

% ── Visible satellites ────────────────────────────────────────────────────
subplot(2,3,6);
histogram(mc_results.avg_sats, 15, 'FaceColor','teal','FaceAlpha',0.7);
xlabel('Avg Visible Satellites'); ylabel('Count');
title(sprintf('Satellite Visibility\nμ=%.1f / %d', ...
    mean(mc_results.avg_sats), params.N_sat));
grid on;

sgtitle(sprintf('Monte Carlo Results — %d Runs | %d LEO Sats | σ_d=%.1fHz', ...
    length(mc_results.RMSE_ekf), params.N_sat, params.sigma_doppler), ...
    'FontSize', 13, 'FontWeight', 'bold');
end
