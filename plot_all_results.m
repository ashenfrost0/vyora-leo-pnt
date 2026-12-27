function plot_all_results(results, sat_traj, user_traj, params)
%PLOT_ALL_RESULTS  Generates all diagnostic and results plots.
%
%  PLOTS:
%   Fig 1: 3D Satellite Constellation + User Path
%   Fig 2: Estimated vs True Path (ECEF XY projection)
%   Fig 3: Position Error over Time (LS vs EKF)
%   Fig 4: Doppler Residuals
%   Fig 5: GDOP over Time
%   Fig 6: Satellite Visibility Sky Plot
%   Fig 7: Position Uncertainty (EKF P-diagonal)

t      = params.t_vec;
stats  = results.stats;

%% ── Figure 1: 3D Satellite Constellation ────────────────────────────────
fig1 = figure('Name','LEO-PNT: Satellite Constellation','Color','k',...
              'Position',[50,50,900,700]);
ax = axes('Color','k','XColor','w','YColor','w','ZColor','w'); hold on;

% Earth sphere
[xe,ye,ze] = sphere(40);
Re = params.R_earth;
surf(xe*Re, ye*Re, ze*Re, 'FaceColor',[0.1 0.2 0.5], ...
     'EdgeColor','none','FaceAlpha',0.6);

% Satellite tracks (first 5 sats for clarity)
colors = lines(5);
for k = 1:min(5, params.N_sat)
    px = squeeze(sat_traj.sat_pos(:,1,k));
    py = squeeze(sat_traj.sat_pos(:,2,k));
    pz = squeeze(sat_traj.sat_pos(:,3,k));
    plot3(px, py, pz, '-', 'Color', colors(k,:), 'LineWidth', 1.2);
    % Mark current position
    plot3(px(end), py(end), pz(end), 'o', ...
          'Color', colors(k,:), 'MarkerSize', 8, 'MarkerFaceColor', colors(k,:));
end

% All satellite endpoints
for k = 1:params.N_sat
    px = squeeze(sat_traj.sat_pos(:,1,k));
    py = squeeze(sat_traj.sat_pos(:,2,k));
    pz = squeeze(sat_traj.sat_pos(:,3,k));
    plot3(px(end),py(end),pz(end),'w.','MarkerSize',6);
end

% User path
plot3(user_traj.pos_true(:,1), user_traj.pos_true(:,2), ...
      user_traj.pos_true(:,3), 'r-', 'LineWidth', 3);
plot3(user_traj.pos_true(1,1), user_traj.pos_true(1,2), ...
      user_traj.pos_true(1,3), 'r^', 'MarkerSize', 12, 'MarkerFaceColor','r');

title('LEO Satellite Constellation + User Path','Color','w','FontSize',14);
xlabel('X [m]','Color','w'); ylabel('Y [m]','Color','w'); zlabel('Z [m]','Color','w');
axis equal; grid on; grid minor;
view(30, 20);
legend({'Sat 1-5 tracks','','','','','','All satellites','User path'}, ...
       'TextColor','w','Color','k','Location','NW');


%% ── Figure 2: Estimated vs True Path (local ENU projection) ─────────────
figure('Name','LEO-PNT: Path Comparison','Position',[100,100,900,600]);

% Convert ECEF → local East/North displacement for clarity
p0 = user_traj.pos_true(1,:)';
lat0 = deg2rad(user_traj.LLA(1,1));
lon0 = deg2rad(user_traj.LLA(1,2));
e_E = [-sin(lon0); cos(lon0); 0];
e_N = [-sin(lat0)*cos(lon0); -sin(lat0)*sin(lon0); cos(lat0)];

% Project all positions
N_steps = params.N_steps;
east_true = zeros(N_steps,1); north_true = zeros(N_steps,1);
east_ls   = zeros(N_steps,1); north_ls   = zeros(N_steps,1);
east_ekf  = zeros(N_steps,1); north_ekf  = zeros(N_steps,1);

for ti = 1:N_steps
    dp_true = user_traj.pos_true(ti,:)' - p0;
    dp_ls   = results.pos_ls(ti,:)'   - p0;
    dp_ekf  = results.pos_ekf(ti,:)'  - p0;
    east_true(ti)  = dot(dp_true, e_E);  north_true(ti)  = dot(dp_true, e_N);
    east_ls(ti)    = dot(dp_ls,   e_E);  north_ls(ti)    = dot(dp_ls,   e_N);
    east_ekf(ti)   = dot(dp_ekf,  e_E);  north_ekf(ti)   = dot(dp_ekf,  e_N);
end

hold on; box on; grid on;
plot(east_true, north_true, 'b-',  'LineWidth', 2.5, 'DisplayName', 'True Path');
plot(east_ls,   north_ls,   'r--', 'LineWidth', 1.5, 'DisplayName', ...
     sprintf('Least Squares (RMSE=%.1fm)', stats.RMSE_ls));
plot(east_ekf,  north_ekf,  'g-',  'LineWidth', 2,   'DisplayName', ...
     sprintf('EKF (RMSE=%.1fm)', stats.RMSE_ekf));

% Start/end markers
plot(east_true(1),   north_true(1),   'bs', 'MarkerSize',12,'MarkerFaceColor','b');
plot(east_true(end), north_true(end), 'b^', 'MarkerSize',12,'MarkerFaceColor','b');

xlabel('East displacement [m]','FontSize',12);
ylabel('North displacement [m]','FontSize',12);
title('Navigation Path: True vs Estimated (Local ENU Frame)','FontSize',13);
legend('Location','best','FontSize',11);
axis equal;


%% ── Figure 3: Position Error over Time ───────────────────────────────────
figure('Name','LEO-PNT: Position Error','Position',[150,150,900,450]);

subplot(2,1,1);
semilogy(t, stats.err_ls, 'r', 'LineWidth', 1.5); hold on;
semilogy(t, stats.err_ekf,'g', 'LineWidth', 2);
yline(stats.RMSE_ls,  'r--', sprintf('LS RMSE=%.1fm',  stats.RMSE_ls),  'LineWidth',1.2);
yline(stats.RMSE_ekf, 'g--', sprintf('EKF RMSE=%.1fm', stats.RMSE_ekf), 'LineWidth',1.2);
xlabel('Time [s]'); ylabel('3D Error [m] (log)');
title('Position Error Over Time'); legend('LS','EKF','Location','NE');
grid on; ylim([0.1, max(stats.err_ls)*2]);

subplot(2,1,2);
improvement_ratio = stats.err_ls ./ max(stats.err_ekf, 0.01);
plot(t, improvement_ratio, 'm-', 'LineWidth', 1.5);
xlabel('Time [s]'); ylabel('LS error / EKF error');
title('EKF Improvement Factor over Least Squares');
yline(1,'k--','Break-even'); grid on;


%% ── Figure 4: Doppler Residuals ──────────────────────────────────────────
figure('Name','LEO-PNT: Doppler Residuals','Position',[200,200,900,550]);

% Compute residuals for visible satellites
residuals_all = [];
for ti = 1:N_steps
    vis = find(results.vis_mask(ti,:));
    for k = vis
        if ~isnan(results.doppler_meas(ti,k))
            residual = results.doppler_meas(ti,k) - results.doppler_true(ti,k);
            residuals_all(end+1) = residual; %#ok<AGROW>
        end
    end
end

subplot(1,2,1);
plot(residuals_all, 'b.', 'MarkerSize', 3);
xlabel('Measurement index'); ylabel('Residual [Hz]');
title('Doppler Residuals vs Index');
yline(params.sigma_doppler, 'r--','+1σ');
yline(-params.sigma_doppler,'r--','-1σ'); grid on;

subplot(1,2,2);
nbins = min(50, round(sqrt(length(residuals_all))*3));
histogram(residuals_all, nbins, 'FaceColor','steelblue','Normalization','pdf');
hold on;
x_pdf = linspace(-4*params.sigma_doppler, 4*params.sigma_doppler, 200);
y_pdf = normpdf(x_pdf, 0, params.sigma_doppler);
plot(x_pdf, y_pdf, 'r-', 'LineWidth', 2);
xlabel('Doppler Residual [Hz]'); ylabel('PDF');
title(sprintf('Residual Distribution (σ=%.2f Hz, actual σ=%.2f Hz)', ...
    params.sigma_doppler, std(residuals_all)));
legend('Measured','N(0,σ²)'); grid on;


%% ── Figure 5: GDOP over Time ─────────────────────────────────────────────
figure('Name','LEO-PNT: GDOP','Position',[250,250,900,400]);

subplot(2,1,1);
yyaxis left;
plot(t, results.GDOP, 'b-', 'LineWidth', 1.5);
ylabel('GDOP'); ylim([0, min(20, max(results.GDOP(~isnan(results.GDOP)))*1.3)]);
yline(3,'g--','Good (GDOP<3)');
yline(6,'r--','Poor (GDOP>6)');

yyaxis right;
n_vis = sum(results.vis_mask, 2);
stairs(t, n_vis, 'r-', 'LineWidth', 1);
ylabel('Visible Satellites');
xlabel('Time [s]'); title('GDOP and Satellite Visibility');
grid on;

subplot(2,1,2);
pos_unc = sqrt(sum(results.P_hist(:,1:3), 2));  % position std [m]
semilogy(t, pos_unc, 'g-', 'LineWidth', 2);
xlabel('Time [s]'); ylabel('Position Uncertainty 1σ [m]');
title('EKF Position Uncertainty (sqrt trace of P)');
grid on;


%% ── Figure 6: Satellite Sky Plot ─────────────────────────────────────────
figure('Name','LEO-PNT: Sky Plot','Position',[300,300,600,600]);
ax = polaraxes;
ax.ThetaZeroLocation = 'top';
ax.ThetaDir = 'clockwise';
hold(ax, 'on');

% Plot at midpoint in time
ti_mid = round(N_steps/2);
colors6 = hsv(params.N_sat);
for k = 1:params.N_sat
    elev_k = results.geometry.elevations(ti_mid,k);
    if elev_k < 0, continue; end

    % Azimuth from LOS vector
    r_u = user_traj.pos_true(ti_mid,:)';
    lat_u = deg2rad(user_traj.LLA(ti_mid,1));
    lon_u = deg2rad(user_traj.LLA(ti_mid,2));
    los_k = results.geometry.los_vectors(ti_mid,:,k)';
    e_E = [-sin(lon_u); cos(lon_u); 0];
    e_N = [-sin(lat_u)*cos(lon_u); -sin(lat_u)*sin(lon_u); cos(lat_u)];
    az_k = atan2d(dot(los_k,e_E), dot(los_k,e_N));
    if az_k < 0, az_k = az_k + 360; end

    r_plot = 90 - elev_k;  % radial = 0 at zenith
    if results.vis_mask(ti_mid,k)
        polarplot(ax, deg2rad(az_k), r_plot, 'o', ...
                  'MarkerSize', 12, 'MarkerFaceColor', colors6(k,:), ...
                  'MarkerEdgeColor','k', 'LineWidth', 1.5);
    else
        polarplot(ax, deg2rad(az_k), r_plot, 'x', ...
                  'MarkerSize', 8, 'Color', [0.5,0.5,0.5], 'LineWidth', 1.5);
    end
end
ax.RLim = [0, 90]; ax.RTick = [0,30,60,90];
ax.RTickLabel = {'90°','60°','30°','0°'};
title('Satellite Sky Plot (mid-simulation)');


%% ── Figure 7: Component Errors ───────────────────────────────────────────
figure('Name','LEO-PNT: Component Errors','Position',[350,50,1000,400]);

% ECEF component errors
comp_names = {'X','Y','Z'};
comp_units = 'ECEF [m]';
for ci = 1:3
    subplot(1,3,ci);
    err_ls_c  = results.pos_ls(:,ci)  - user_traj.pos_true(:,ci);
    err_ekf_c = results.pos_ekf(:,ci) - user_traj.pos_true(:,ci);
    plot(t, err_ls_c,  'r', 'LineWidth', 1, 'DisplayName','LS'); hold on;
    plot(t, err_ekf_c, 'g', 'LineWidth', 1.5, 'DisplayName','EKF');
    xlabel('Time [s]'); ylabel(sprintf('Δ%s %s', comp_names{ci}, comp_units));
    title(sprintf('%s-component Error', comp_names{ci}));
    legend; grid on;
end

fprintf('  ✓ All 7 figures generated.\n');
end
