%% =========================================================================
%  COGNITIVE OPPORTUNISTIC LEO-PNT NAVIGATION SYSTEM
%  Single-File Simulation (v2 — all bugs fixed)
%
%  SIGNAL MODEL:
%    f_d = -(f_c/c) * dot(v_sat - v_user, los_hat) + noise
%
%  Run this file directly. All functions are defined at the bottom.
%  Compatible: MATLAB R2020b+
% =========================================================================

clear; clc; close all;

fprintf('==============================================\n');
fprintf('  COGNITIVE OPPORTUNISTIC LEO-PNT SIMULATOR  \n');
fprintf('==============================================\n\n');

%% ── PARAMETERS ───────────────────────────────────────────────────────────
p.c           = 299792458;
p.mu          = 3.986004418e14;
p.R_earth     = 6371000;
p.N_sat       = 20;
p.alt_mean    = 550e3;
p.alt_std     = 30e3;
p.f_carrier   = 11.7e9;
p.elev_mask   = 5;            % degrees — lowered for better visibility
p.T_total     = 300;
p.dt          = 1.0;
p.t_vec       = (0:p.dt:p.T_total)';
p.N_steps     = length(p.t_vec);
p.user_lat0   = 11.024;       % Coimbatore
p.user_lon0   = 76.932;
p.user_h0     = 400;
p.user_speed  = 15;
p.sigma_doppler  = 1.5;
p.sigma_pos_init = 500;
p.sigma_vel_init = 10;
p.sigma_eph_pos  = 10;
p.sigma_eph_vel  = 0.05;
p.Q_pos       = 0.1^2;
p.Q_vel       = 0.5^2;
p.R_doppler   = p.sigma_doppler^2;
p.ls_max_iter = 10;
p.ls_conv_thr = 0.01;
p.mc_runs     = 100;
p.user_ECEF0  = lla2ecef_fn(p.user_lat0, p.user_lon0, p.user_h0);

fprintf('Parameters: %d sats | %.0fs | %.1fHz Doppler noise | %.0fdeg elev mask\n\n',...
    p.N_sat, p.T_total, p.sigma_doppler, p.elev_mask);

%% ── SINGLE RUN ───────────────────────────────────────────────────────────
fprintf('[1/3] Single simulation run...\n');
[res, sat_traj, user_traj] = run_simulation(p, 42);
plot_results(res, sat_traj, user_traj, p);

%% ── MONTE CARLO ──────────────────────────────────────────────────────────
fprintf('\n[2/3] Monte Carlo (%d runs)...\n    [', p.mc_runs);
mc = run_mc(p);
fprintf('] done\n');

%% ── STATISTICS ───────────────────────────────────────────────────────────
fprintf('\n[3/3] Statistics...\n');
print_stats(res.stats, mc, p);
plot_mc(mc, p);

fprintf('\n✓ Complete.\n');


%% =========================================================================
%  FUNCTION: run_simulation
% =========================================================================
function [res, sat_traj, user_traj] = run_simulation(p, seed)
rng(seed);

fprintf('  Satellite ephemeris...   '); tic;
[sat_pos, sat_vel] = gen_ephemeris(p);
fprintf('done (%.1fs)\n', toc);

fprintf('  User trajectory...       '); tic;
user_traj = gen_user_traj(p);
fprintf('done (%.1fs)\n', toc);

fprintf('  Doppler measurements...  '); tic;
[d_meas, d_true, vis, geom] = gen_doppler(sat_pos, sat_vel, user_traj, p);
fprintf('done (%.1fs)\n', toc);
fprintf('  Avg visible sats: %.1f / %d\n', mean(sum(vis,2)), p.N_sat);

fprintf('  Least Squares...         '); tic;
[pos_ls, ~, ~, GDOP] = ls_estimator(d_meas, sat_pos, sat_vel, vis, p);
fprintf('done (%.1fs)\n', toc);

fprintf('  Extended Kalman Filter... '); tic;
[pos_ekf, ~, P_hist] = ekf_estimator(d_meas, sat_pos, sat_vel, vis, pos_ls, p);
fprintf('done (%.1fs)\n', toc);

stats = calc_stats(user_traj.pos_true, pos_ls, pos_ekf, GDOP, vis);

res.pos_ls    = pos_ls;
res.pos_ekf   = pos_ekf;
res.P_hist    = P_hist;
res.d_meas    = d_meas;
res.d_true    = d_true;
res.vis       = vis;
res.geom      = geom;
res.GDOP      = GDOP;
res.stats     = stats;
sat_traj.sat_pos = sat_pos;
sat_traj.sat_vel = sat_vel;
end


%% =========================================================================
%  FUNCTION: gen_ephemeris  — Keplerian orbit propagation
% =========================================================================
function [sat_pos, sat_vel] = gen_ephemeris(p)
% Each satellite propagated using circular Keplerian orbit.
% Orbital plane defined by: inclination, RAAN, argument of perigee.
% ECI → ECEF via Earth rotation: theta = omega_e * t
%
% Orbital velocity:  v = sqrt(mu/a)
% Mean motion:       n = sqrt(mu/a^3)   [rad/s]

N  = p.N_sat;
Nt = p.N_steps;
omega_e = 7.2921150e-5;   % Earth rotation rate [rad/s]

sat_pos = zeros(Nt, 3, N);
sat_vel = zeros(Nt, 3, N);

for k = 1:N
    alt_k = p.alt_mean + p.alt_std * randn();
    alt_k = max(alt_k, 400e3);
    a_k   = p.R_earth + alt_k;
    n_k   = sqrt(p.mu / a_k^3);
    v_k   = sqrt(p.mu / a_k);      % orbital speed [m/s]

    % Spread satellites across different orbital planes
    inc_k  = deg2rad(45 + 20*rand());
    RAAN_k = deg2rad((k-1) * (360/N));
    w_k    = deg2rad(360 * rand());
    M0_k   = deg2rad(360 * rand());

    for ti = 1:Nt
        t   = p.t_vec(ti);
        M_t = M0_k + n_k * t;

        % Position in orbital plane (circular: true anomaly = mean anomaly)
        r_op = a_k * [cos(M_t); sin(M_t); 0];
        v_op = v_k * [-sin(M_t); cos(M_t); 0];

        % Rotate to ECI: R = Rz(-RAAN) * Rx(-inc) * Rz(-w)
        R = Rz(-RAAN_k) * Rx(-inc_k) * Rz(-w_k);
        r_eci = R * r_op;
        v_eci = R * v_op;

        % ECI → ECEF (Earth rotation)
        th = omega_e * t;
        Re_mat = Rz(th);
        r_ecef = Re_mat * r_eci;

        % Velocity in ECEF: subtract Earth rotation component
        om_vec = [0; 0; omega_e];
        v_ecef = Re_mat * v_eci - cross(om_vec, r_ecef);

        % Add TLE-quality ephemeris errors
        sat_pos(ti,:,k) = r_ecef' + (p.sigma_eph_pos * randn(1,3));
        sat_vel(ti,:,k) = v_ecef' + (p.sigma_eph_vel * randn(1,3));
    end
end
end

function R = Rz(a), c=cos(a); s=sin(a); R=[c,-s,0; s,c,0; 0,0,1]; end
function R = Rx(a), c=cos(a); s=sin(a); R=[1,0,0; 0,c,-s; 0,s,c]; end


%% =========================================================================
%  FUNCTION: gen_user_traj  — Ground vehicle trajectory (WGS-84)
% =========================================================================
function ut = gen_user_traj(p)
% User moves on Earth surface at constant speed with slowly varying heading.
% Position integrated in geodetic coords, converted to ECEF at each step.
%
% ENU → ECEF velocity:
%   v_ecef = v_e*eE + v_n*eN
% where eE = [-sinL, cosL, 0], eN = [-sinB*cosL, -sinB*sinL, cosB]

Nt = p.N_steps;
dt = p.dt;

pos  = zeros(Nt,3);
vel  = zeros(Nt,3);
LLA  = zeros(Nt,3);

lat = deg2rad(p.user_lat0);
lon = deg2rad(p.user_lon0);
h   = p.user_h0;
hdg = pi/4;   % NE initial heading

a_wgs = 6378137.0;
f_wgs = 1/298.257223563;
e2    = 2*f_wgs - f_wgs^2;

for ti = 1:Nt
    N_phi = a_wgs / sqrt(1 - e2*sin(lat)^2);
    X = (N_phi + h)*cos(lat)*cos(lon);
    Y = (N_phi + h)*cos(lat)*sin(lon);
    Z = (N_phi*(1-e2) + h)*sin(lat);
    pos(ti,:) = [X, Y, Z];
    LLA(ti,:) = [rad2deg(lat), rad2deg(lon), h];

    eE = [-sin(lon),              cos(lon),            0       ];
    eN = [-sin(lat)*cos(lon), -sin(lat)*sin(lon), cos(lat)];

    v_e = p.user_speed * sin(hdg);
    v_n = p.user_speed * cos(hdg);
    vel(ti,:) = v_e*eE + v_n*eN;

    if ti < Nt
        hdg = hdg + 0.005*sin(0.01*p.t_vec(ti));
        dlat = (v_n / (N_phi + h)) * dt;
        dlon = (v_e / ((N_phi + h)*max(cos(lat),1e-6))) * dt;
        lat = lat + dlat;
        lon = lon + dlon;
    end
end

ut.pos_true = pos;
ut.vel_true = vel;
ut.LLA      = LLA;
end


%% =========================================================================
%  FUNCTION: gen_doppler  — Doppler measurements with elevation masking
% =========================================================================
function [d_meas, d_true, vis, geom] = gen_doppler(sat_pos, sat_vel, ut, p)
% Doppler:  f_d = -(f_c/c) * dot(v_rel, los)
% Elevation computed using up vector: eU = [cosB*cosL, cosB*sinL, sinB]
% FIX: clamp dot product before asin to avoid NaN from floating point

Nt  = p.N_steps;
N   = p.N_sat;
f_c = p.f_carrier;
c   = p.c;
elev_min = deg2rad(p.elev_mask);

d_true  = zeros(Nt, N);
d_meas  = NaN(Nt, N);
vis     = false(Nt, N);
los_v   = zeros(Nt, 3, N);
ranges  = zeros(Nt, N);
elevs   = zeros(Nt, N);

for ti = 1:Nt
    r_u = ut.pos_true(ti,:)';
    v_u = ut.vel_true(ti,:)';

    lat_u = deg2rad(ut.LLA(ti,1));
    lon_u = deg2rad(ut.LLA(ti,2));

    % Up unit vector in ECEF (outward normal to ellipsoid)
    eU = [cos(lat_u)*cos(lon_u);
          cos(lat_u)*sin(lon_u);
          sin(lat_u)];

    for k = 1:N
        r_s = sat_pos(ti,:,k)';
        v_s = sat_vel(ti,:,k)';

        dv = r_s - r_u;
        rng = norm(dv);
        if rng < 1e3, continue; end
        los = dv / rng;

        ranges(ti,k)  = rng;
        los_v(ti,:,k) = los';

        % Elevation angle — clamp dot product to [-1,1] to avoid asin(NaN)
        dot_val = max(-1, min(1, dot(los, eU)));
        elev = asin(dot_val);
        elevs(ti,k) = rad2deg(elev);

        if elev < elev_min, continue; end

        vis(ti,k) = true;

        v_rel   = v_s - v_u;
        rho_dot = -dot(v_rel, los);
        f_d     = -(f_c/c) * rho_dot;

        d_true(ti,k) = f_d;
        d_meas(ti,k) = f_d + p.sigma_doppler * randn();
    end
end

geom.los_vectors = los_v;
geom.ranges      = ranges;
geom.elevations  = elevs;
end


%% =========================================================================
%  FUNCTION: ls_estimator  — Iterative Weighted Least Squares
% =========================================================================
function [pos_ls, vel_ls, ls_valid, GDOP] = ls_estimator(d_meas, sat_pos, sat_vel, vis, p)
% Linearised Doppler observation:
%   f_d^k ≈ h(x̂) + H*Δx
% WLS update:
%   Δx = (H'WH)^{-1} H'W Δy
% Jacobian (position part):
%   dh/dp = (f_c/c) * v_rel' * (I - los*los') / range
% Jacobian (velocity part):
%   dh/dv = (f_c/c) * los'

Nt    = p.N_steps;
f_c   = p.f_carrier;
c     = p.c;
sig   = p.sigma_doppler;

pos_ls   = zeros(Nt,3);
vel_ls   = zeros(Nt,3);
ls_valid = false(Nt,1);
GDOP     = NaN(Nt,1);

x_hat = [p.user_ECEF0; zeros(3,1)];

for ti = 1:Nt
    vidx = find(vis(ti,:));
    nv   = numel(vidx);

    if nv < 4
        pos_ls(ti,:) = x_hat(1:3)';
        vel_ls(ti,:) = x_hat(4:6)';
        continue;
    end

    for iter = 1:p.ls_max_iter
        H = zeros(nv,6);
        y = zeros(nv,1);
        ph = x_hat(1:3);
        vh = x_hat(4:6);

        for j = 1:nv
            k   = vidx(j);
            rs  = sat_pos(ti,:,k)';
            vs  = sat_vel(ti,:,k)';
            dv  = rs - ph;
            rng = norm(dv);
            if rng < 1, continue; end
            los = dv/rng;
            vr  = vs - vh;

            rho_dot = -dot(vr, los);
            h_pred  = -(f_c/c)*rho_dot;

            % Jacobian
            dhdp = (f_c/c) * (vr' * (eye(3) - los*los') / rng);
            dhdv = (f_c/c) * los';
            H(j,:) = [dhdp, dhdv];
            y(j)   = d_meas(ti,k) - h_pred;
        end

        W      = eye(nv)/sig^2;
        HtWH   = H'*W*H;
        if rcond(HtWH) < 1e-12
            HtWH = HtWH + 1e-6*eye(6);
        end
        dx     = HtWH \ (H'*W*y);
        x_hat  = x_hat + dx;
        if norm(dx(1:3)) < p.ls_conv_thr, break; end
    end

    pos_ls(ti,:)  = x_hat(1:3)';
    vel_ls(ti,:)  = x_hat(4:6)';
    ls_valid(ti)  = true;

    Hp = H(:,1:3);
    HtH = Hp'*Hp;
    if rcond(HtH) > 1e-12
        GDOP(ti) = sqrt(trace(inv(HtH)));
    end
end
end


%% =========================================================================
%  FUNCTION: ekf_estimator  — Extended Kalman Filter
% =========================================================================
function [pos_ekf, vel_ekf, P_hist] = ekf_estimator(d_meas, sat_pos, sat_vel, vis, pos_ls, p)
% State: x = [px,py,pz,vx,vy,vz]  (ECEF)
%
% Predict:
%   x_pred = F*x,  P_pred = F*P*F' + Q
%   F = [I dt*I; 0 I]
%
% Update (sequential, Joseph form for stability):
%   K = P*H'/(H*P*H' + R)
%   x += K*(z - h(x))
%   P = (I-KH)*P*(I-KH)' + K*R*K'

Nt  = p.N_steps;
dt  = p.dt;
f_c = p.f_carrier;
c   = p.c;
R   = p.R_doppler;

F = [eye(3), dt*eye(3); zeros(3), eye(3)];
Q = blkdiag(p.Q_pos*eye(3), p.Q_vel*eye(3));

% Initialise from first valid LS estimate
x = zeros(6,1);
fi = find(any(vis,2), 1);
if ~isempty(fi)
    x(1:3) = pos_ls(fi,:)';
end
P = blkdiag(p.sigma_pos_init^2*eye(3), p.sigma_vel_init^2*eye(3));

pos_ekf = zeros(Nt,3);
vel_ekf = zeros(Nt,3);
P_hist  = zeros(Nt,6);

for ti = 1:Nt
    % Predict
    x = F*x;
    P = F*P*F' + Q;

    % Update
    vidx = find(vis(ti,:));
    for k = vidx
        z = d_meas(ti,k);
        if isnan(z), continue; end

        rs  = sat_pos(ti,:,k)';
        vs  = sat_vel(ti,:,k)';
        dv  = rs - x(1:3);
        rng = norm(dv);
        if rng < 1e3, continue; end
        los = dv/rng;
        vr  = vs - x(4:6);

        rho_dot = -dot(vr, los);
        h_pred  = -(f_c/c)*rho_dot;
        nu      = z - h_pred;

        dhdp = (f_c/c) * (vr'*(eye(3) - los*los')/rng);
        dhdv = (f_c/c) * los';
        H    = [dhdp, dhdv];

        S = H*P*H' + R;
        K = (P*H')/S;
        x = x + K*nu;

        % Joseph form
        IKH = eye(6) - K*H;
        P   = IKH*P*IKH' + K*R*K';
        P   = (P+P')/2;
    end

    pos_ekf(ti,:) = x(1:3)';
    vel_ekf(ti,:) = x(4:6)';
    P_hist(ti,:)  = diag(P)';
end
end


%% =========================================================================
%  FUNCTION: calc_stats
% =========================================================================
function s = calc_stats(pos_true, pos_ls, pos_ekf, GDOP, vis)
N = size(pos_true,1);
skip = min(10, N);   % skip early transient

err_ls  = sqrt(sum((pos_ls  - pos_true).^2, 2));
err_ekf = sqrt(sum((pos_ekf - pos_true).^2, 2));

v = skip:N;
s.RMSE_ls   = sqrt(mean(err_ls(v).^2));
s.RMSE_ekf  = sqrt(mean(err_ekf(v).^2));
s.CEP50_ls  = median(err_ls(v));
s.CEP50_ekf = median(err_ekf(v));
s.CEP95_ls  = prctile(err_ls(v), 95);
s.CEP95_ekf = prctile(err_ekf(v), 95);
s.max_ls    = max(err_ls(v));
s.max_ekf   = max(err_ekf(v));
s.improve   = s.RMSE_ls / max(s.RMSE_ekf, 0.001);

gv = GDOP(~isnan(GDOP));
if ~isempty(gv)
    s.GDOP_mean = mean(gv);
    s.GDOP_min  = min(gv);
    s.GDOP_max  = max(gv);
else
    s.GDOP_mean = NaN; s.GDOP_min = NaN; s.GDOP_max = NaN;
end

nvis = sum(vis,2);
s.avg_sats = mean(nvis);
s.min_sats = min(nvis);
s.err_ls   = err_ls;
s.err_ekf  = err_ekf;
end


%% =========================================================================
%  FUNCTION: run_mc  — Monte Carlo
% =========================================================================
function mc = run_mc(p)
N = p.mc_runs;
mc.RMSE_ls   = zeros(N,1);
mc.RMSE_ekf  = zeros(N,1);
mc.CEP95_ekf = zeros(N,1);
mc.GDOP_mean = zeros(N,1);
mc.avg_sats  = zeros(N,1);
mc.improve   = zeros(N,1);

step = max(1, floor(N/20));
for r = 1:N
    if mod(r,step)==0, fprintf('='); end
    try
        [res,~,~] = run_simulation(p, r*137);
        s = res.stats;
        mc.RMSE_ls(r)   = s.RMSE_ls;
        mc.RMSE_ekf(r)  = s.RMSE_ekf;
        mc.CEP95_ekf(r) = s.CEP95_ekf;
        mc.GDOP_mean(r) = s.GDOP_mean;
        mc.avg_sats(r)  = s.avg_sats;
        mc.improve(r)   = s.improve;
    catch
        mc.RMSE_ekf(r) = NaN;
    end
end

ok = ~isnan(mc.RMSE_ekf);
fn = fieldnames(mc);
for i=1:numel(fn), mc.(fn{i}) = mc.(fn{i})(ok); end
end


%% =========================================================================
%  FUNCTION: print_stats
% =========================================================================
function print_stats(s, mc, p)
fprintf('\n╔══════════════════════════════════════════╗\n');
fprintf('║     COGNITIVE LEO-PNT ACCURACY REPORT    ║\n');
fprintf('╠══════════════════════════════════════════╣\n');
fprintf('║  Satellites: %-5d   Duration: %-5.0fs   ║\n', p.N_sat, p.T_total);
fprintf('║  Doppler σ:  %-5.1fHz  Eph error: %-4.0fm   ║\n', p.sigma_doppler, p.sigma_eph_pos);
fprintf('╠══════════════════════════════════════════╣\n');
fprintf('║  GEOMETRY                                ║\n');
fprintf('║  Avg visible sats: %-6.1f                ║\n', s.avg_sats);
fprintf('║  GDOP  mean/min/max: %.1f / %.1f / %.1f       ║\n', s.GDOP_mean, s.GDOP_min, s.GDOP_max);
fprintf('╠══════════════════════════════════════════╣\n');
fprintf('║  LEAST SQUARES        EKF                ║\n');
fprintf('║  RMSE:   %7.1fm      %7.1fm          ║\n', s.RMSE_ls,  s.RMSE_ekf);
fprintf('║  CEP50:  %7.1fm      %7.1fm          ║\n', s.CEP50_ls, s.CEP50_ekf);
fprintf('║  CEP95:  %7.1fm      %7.1fm          ║\n', s.CEP95_ls, s.CEP95_ekf);
fprintf('║  Max:    %7.1fm      %7.1fm          ║\n', s.max_ls,   s.max_ekf);
fprintf('║  EKF improvement over LS: %.1fx           ║\n', s.improve);
fprintf('╠══════════════════════════════════════════╣\n');
fprintf('║  MONTE CARLO (%d runs)                   ║\n', numel(mc.RMSE_ekf));
fprintf('║  EKF RMSE  mean: %6.1fm  std: %5.1fm   ║\n', mean(mc.RMSE_ekf), std(mc.RMSE_ekf));
fprintf('║  EKF CEP95 mean: %6.1fm                 ║\n', mean(mc.CEP95_ekf));
fprintf('╚══════════════════════════════════════════╝\n');
end


%% =========================================================================
%  FUNCTION: plot_results  — All diagnostic figures
% =========================================================================
function plot_results(res, sat_traj, ut, p)
t  = p.t_vec;
s  = res.stats;
Nt = p.N_steps;

% ── ENU projection helper ─────────────────────────────────────────────────
lat0 = deg2rad(ut.LLA(1,1)); lon0 = deg2rad(ut.LLA(1,2));
p0   = ut.pos_true(1,:)';
eE   = [-sin(lon0); cos(lon0); 0];
eN   = [-sin(lat0)*cos(lon0); -sin(lat0)*sin(lon0); cos(lat0)];
proj = @(pos) [(pos - p0')*eE, (pos - p0')*eN];

enu_true = proj(ut.pos_true);
enu_ls   = proj(res.pos_ls);
enu_ekf  = proj(res.pos_ekf);

%% Fig 1: 3D Constellation
figure('Name','1: Constellation','Color','k','Position',[20,50,850,650]);
ax=axes('Color','k','XColor','w','YColor','w','ZColor','w'); hold on;
[xe,ye,ze]=sphere(30); Re=p.R_earth;
surf(xe*Re,ye*Re,ze*Re,'FaceColor',[0.08 0.15 0.4],'EdgeColor','none','FaceAlpha',0.7);
cols=lines(p.N_sat);
for k=1:p.N_sat
    px=squeeze(sat_traj.sat_pos(:,1,k));
    py=squeeze(sat_traj.sat_pos(:,2,k));
    pz=squeeze(sat_traj.sat_pos(:,3,k));
    plot3(px,py,pz,'-','Color',[cols(k,:),0.5],'LineWidth',0.8);
    plot3(px(end),py(end),pz(end),'o','Color',cols(k,:),'MarkerSize',7,'MarkerFaceColor',cols(k,:));
end
plot3(ut.pos_true(:,1),ut.pos_true(:,2),ut.pos_true(:,3),'r-','LineWidth',3);
plot3(ut.pos_true(1,1),ut.pos_true(1,2),ut.pos_true(1,3),'r^','MarkerSize',14,'MarkerFaceColor','r');
title('LEO Satellite Constellation + User Path','Color','w','FontSize',13);
xlabel('X [m]','Color','w'); ylabel('Y [m]','Color','w'); zlabel('Z [m]','Color','w');
axis equal; grid on; view(25,18);

%% Fig 2: Path Comparison
figure('Name','2: Path Comparison','Position',[50,100,800,550]);
hold on; grid on; box on; axis equal;
plot(enu_true(:,1), enu_true(:,2), 'b-',  'LineWidth',3,   'DisplayName','True Path');
plot(enu_ls(:,1),   enu_ls(:,2),   'r--', 'LineWidth',1.5, 'DisplayName',sprintf('LS  RMSE=%.1fm',s.RMSE_ls));
plot(enu_ekf(:,1),  enu_ekf(:,2),  'g-',  'LineWidth',2,   'DisplayName',sprintf('EKF RMSE=%.1fm',s.RMSE_ekf));
plot(enu_true(1,1),enu_true(1,2),'bs','MarkerSize',12,'MarkerFaceColor','b','HandleVisibility','off');
plot(enu_true(end,1),enu_true(end,2),'b^','MarkerSize',12,'MarkerFaceColor','b','HandleVisibility','off');
xlabel('East [m]'); ylabel('North [m]');
title('Navigation Path: True vs Estimated (Local ENU)','FontSize',13);
legend('Location','best'); 

%% Fig 3: Position Error
figure('Name','3: Position Error','Position',[100,100,900,480]);
subplot(2,1,1);
semilogy(t, max(s.err_ls,0.01),  'r-', 'LineWidth',1.5,'DisplayName','LS'); hold on;
semilogy(t, max(s.err_ekf,0.01), 'g-', 'LineWidth',2,  'DisplayName','EKF');
yline(s.RMSE_ls, 'r--', sprintf('LS RMSE=%.1fm', s.RMSE_ls), 'LineWidth',1);
yline(s.RMSE_ekf,'g--', sprintf('EKF RMSE=%.1fm',s.RMSE_ekf),'LineWidth',1);
xlabel('Time [s]'); ylabel('3D Error [m]'); title('Position Error (log scale)');
legend; grid on;

subplot(2,1,2);
plot(t, s.err_ls ./ max(s.err_ekf,0.01), 'm-','LineWidth',1.5);
yline(1,'k--','Break-even'); grid on;
xlabel('Time [s]'); ylabel('LS/EKF error ratio');
title('EKF Improvement Factor over Least Squares');

%% Fig 4: Doppler Residuals
res_all = [];
for ti=1:Nt
    for k=find(res.vis(ti,:))
        if ~isnan(res.d_meas(ti,k))
            res_all(end+1) = res.d_meas(ti,k) - res.d_true(ti,k); %#ok<AGROW>
        end
    end
end

figure('Name','4: Doppler Residuals','Position',[150,150,850,420]);
if numel(res_all) > 1
    subplot(1,2,1);
    plot(res_all,'b.','MarkerSize',3);
    yline(p.sigma_doppler,'r--','+1σ'); yline(-p.sigma_doppler,'r--','-1σ');
    xlabel('Measurement index'); ylabel('Residual [Hz]');
    title('Doppler Residuals'); grid on;

    subplot(1,2,2);
    nbins = max(10, min(50, round(numel(res_all)/20)));
    histogram(res_all, nbins, 'FaceColor',[0.27,0.51,0.71],'Normalization','pdf');
    hold on;
    xp = linspace(-4*p.sigma_doppler, 4*p.sigma_doppler, 200);
    plot(xp, normpdf(xp,0,p.sigma_doppler),'r-','LineWidth',2);
    xlabel('Residual [Hz]'); ylabel('PDF');
    title(sprintf('Residual Histogram (σ_{actual}=%.2fHz)',std(res_all)));
    legend('Measured','N(0,σ²)'); grid on;
else
    text(0.5,0.5,'No visible satellites — residuals unavailable',...
        'HorizontalAlignment','center','Units','normalized','FontSize',13);
    title('Doppler Residuals — No Data');
end

%% Fig 5: GDOP + Visibility
figure('Name','5: GDOP & Visibility','Position',[200,200,900,420]);
subplot(2,1,1);
nvis = sum(res.vis, 2);
yyaxis left;
gd = res.GDOP; gd(isinf(gd)|gd>50) = NaN;
plot(t, gd,'b-','LineWidth',1.5); ylabel('GDOP');
yline(3,'g--','Good'); yline(6,'r--','Poor');
yyaxis right;
stairs(t, nvis,'r-','LineWidth',1); ylabel('Visible Sats');
xlabel('Time [s]'); title('GDOP and Satellite Visibility'); grid on;

subplot(2,1,2);
pos_unc = sqrt(sum(res.P_hist(:,1:3),2));
semilogy(t, max(pos_unc,0.01),'g-','LineWidth',2);
xlabel('Time [s]'); ylabel('1σ Position Uncertainty [m]');
title('EKF Position Uncertainty'); grid on;

%% Fig 6: Sky Plot
figure('Name','6: Sky Plot','Position',[250,250,600,580]);
ax6 = polaraxes;
ax6.ThetaZeroLocation='top'; ax6.ThetaDir='clockwise';
hold(ax6,'on');
ti_mid = round(Nt/2);
lat_u  = deg2rad(ut.LLA(ti_mid,1));
lon_u  = deg2rad(ut.LLA(ti_mid,2));
eE6 = [-sin(lon_u); cos(lon_u); 0];
eN6 = [-sin(lat_u)*cos(lon_u); -sin(lat_u)*sin(lon_u); cos(lat_u)];
c6  = hsv(p.N_sat);
for k=1:p.N_sat
    elv = res.geom.elevations(ti_mid,k);
    if elv < 0, continue; end
    los_k = res.geom.los_vectors(ti_mid,:,k)';
    az = atan2d(dot(los_k,eE6), dot(los_k,eN6));
    if az<0, az=az+360; end
    r_p = 90 - elv;
    if res.vis(ti_mid,k)
        polarplot(ax6,deg2rad(az),r_p,'o','MarkerSize',11,...
            'MarkerFaceColor',c6(k,:),'MarkerEdgeColor','k');
    else
        polarplot(ax6,deg2rad(az),r_p,'x','MarkerSize',8,...
            'Color',[0.6,0.6,0.6],'LineWidth',1.5);
    end
end
ax6.RLim=[0,90]; ax6.RTick=[0,30,60,90];
ax6.RTickLabel={'90°','60°','30°','0°'};
title('Satellite Sky Plot (mid-run) — ● visible  × below mask');

%% Fig 7: ECEF Component Errors
figure('Name','7: Component Errors','Position',[300,60,1000,380]);
comps={'X','Y','Z'};
for ci=1:3
    subplot(1,3,ci);
    plot(t, res.pos_ls(:,ci)  - ut.pos_true(:,ci),'r','LineWidth',1,'DisplayName','LS'); hold on;
    plot(t, res.pos_ekf(:,ci) - ut.pos_true(:,ci),'g','LineWidth',1.5,'DisplayName','EKF');
    xlabel('Time [s]'); ylabel(sprintf('Δ%s [m]',comps{ci}));
    title(sprintf('%s Error',comps{ci})); legend; grid on;
end
sgtitle('ECEF Component-wise Position Errors');

fprintf('  ✓ 7 figures generated.\n');
end


%% =========================================================================
%  FUNCTION: plot_mc  — Monte Carlo figures
% =========================================================================
function plot_mc(mc, p)
figure('Name','MC: Monte Carlo Results','Position',[50,80,1100,580]);

subplot(2,3,1);
histogram(mc.RMSE_ls,20,'FaceColor','r','FaceAlpha',0.6,'DisplayName','LS'); hold on;
histogram(mc.RMSE_ekf,20,'FaceColor','g','FaceAlpha',0.6,'DisplayName','EKF');
xlabel('RMSE [m]'); ylabel('Count');
title(sprintf('RMSE  (EKF μ=%.1fm, σ=%.1fm)',mean(mc.RMSE_ekf),std(mc.RMSE_ekf)));
legend; grid on;

subplot(2,3,2);
histogram(mc.CEP95_ekf,20,'FaceColor',[0.27,0.51,0.71],'FaceAlpha',0.8);
xlabel('CEP95 [m]'); ylabel('Count');
title(sprintf('CEP95 EKF  μ=%.1fm',mean(mc.CEP95_ekf))); grid on;

subplot(2,3,3);
histogram(mc.GDOP_mean,20,'FaceColor',[1,0.5,0],'FaceAlpha',0.8);
xlabel('Mean GDOP'); ylabel('Count');
xline(3,'r--','Good'); xline(6,'r-','Poor');
title(sprintf('GDOP  μ=%.2f',mean(mc.GDOP_mean))); grid on;

subplot(2,3,4);
scatter(mc.GDOP_mean, mc.RMSE_ekf, 40, mc.improve,'filled');
colorbar; xlabel('GDOP'); ylabel('EKF RMSE [m]');
title('RMSE vs GDOP'); grid on;

subplot(2,3,5);
histogram(mc.improve,20,'FaceColor','m','FaceAlpha',0.7);
xline(1,'k--','No gain');
xlabel('Improvement factor'); ylabel('Count');
title(sprintf('EKF/LS Improvement  median=%.1fx',median(mc.improve))); grid on;

subplot(2,3,6);
histogram(mc.avg_sats,15,'FaceColor',[0,0.6,0.6],'FaceAlpha',0.8);
xlabel('Avg Visible Sats'); ylabel('Count');
title(sprintf('Visibility  μ=%.1f/%d',mean(mc.avg_sats),p.N_sat)); grid on;

sgtitle(sprintf('Monte Carlo: %d runs | %d LEO sats | σ_d=%.1fHz',...
    numel(mc.RMSE_ekf), p.N_sat, p.sigma_doppler),'FontSize',13,'FontWeight','bold');
end


%% =========================================================================
%  UTILITY: LLA → ECEF (WGS-84)
% =========================================================================
function ecef = lla2ecef_fn(lat_deg, lon_deg, h_m)
a  = 6378137.0;
f  = 1/298.257223563;
e2 = 2*f - f^2;
lat = deg2rad(lat_deg);
lon = deg2rad(lon_deg);
N_phi = a / sqrt(1 - e2*sin(lat)^2);
ecef = [(N_phi+h_m)*cos(lat)*cos(lon);
        (N_phi+h_m)*cos(lat)*sin(lon);
        (N_phi*(1-e2)+h_m)*sin(lat)];
end
