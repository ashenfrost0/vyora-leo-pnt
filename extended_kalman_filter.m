function [pos_ekf, vel_ekf, P_hist] = ...
    extended_kalman_filter(doppler_meas, sat_pos, sat_vel, ...
                           vis_mask, pos_ls, params)
%EXTENDED_KALMAN_FILTER  EKF for LEO-PNT Doppler-based navigation.
%
%  STATE VECTOR:  x = [px, py, pz, vx, vy, vz]'  (6x1, ECEF)
%
%  ── PREDICTION STEP ──────────────────────────────────────────────────────
%  State transition (constant velocity model):
%    x_k|k-1 = F * x_k-1|k-1
%
%  Transition matrix (dt = time step):
%    F = [I_3  dt*I_3]   ← position integrates velocity
%        [0_3     I_3]   ← velocity is constant
%
%  Process noise covariance (discrete-time):
%    Q = [q_p*I_3   0    ]   (no cross-correlation assumed)
%        [0      q_v*I_3]
%
%  Predicted covariance:
%    P_k|k-1 = F * P_k-1|k-1 * F' + Q
%
%  ── UPDATE STEP ──────────────────────────────────────────────────────────
%  For each visible satellite k:
%    Innovation:        ν^k = f_d^k(measured) - h^k(x_k|k-1)
%    Innovation cov:    S^k = H^k * P * H^k' + R
%    Kalman gain:       K^k = P * H^k' * (S^k)^{-1}
%    State update:      x  ← x  + K^k * ν^k
%    Covariance update: P  ← (I - K^k * H^k) * P
%
%  Joseph form used for numerical stability:
%    P ← (I - K*H) * P * (I - K*H)' + K*R*K'
%
%  OUTPUT:
%    pos_ekf  [N_steps x 3]  EKF position estimates [m]
%    vel_ekf  [N_steps x 3]  EKF velocity estimates [m/s]
%    P_hist   [N_steps x 6]  Diagonal of P (uncertainty evolution)

N_steps = params.N_steps;
dt      = params.dt;
f_c     = params.f_carrier;
c       = params.c;
R_meas  = params.R_doppler;

% ── State transition matrix ───────────────────────────────────────────────
F = [eye(3),    dt*eye(3);
     zeros(3),     eye(3)];

% ── Process noise ─────────────────────────────────────────────────────────
Q = blkdiag(params.Q_pos * eye(3), params.Q_vel * eye(3));

% ── Measurement noise ─────────────────────────────────────────────────────
R = R_meas;   % scalar (each Doppler obs independent)

% ── Initialization ────────────────────────────────────────────────────────
% Seed EKF with first valid LS estimate
x_hat = zeros(6, 1);
valid_init = find(any(vis_mask, 2), 1, 'first');
if ~isempty(valid_init)
    x_hat(1:3) = pos_ls(valid_init, :)';
end

% Initial covariance
P = blkdiag(params.sigma_pos_init^2 * eye(3), ...
            params.sigma_vel_init^2 * eye(3));

pos_ekf = zeros(N_steps, 3);
vel_ekf = zeros(N_steps, 3);
P_hist  = zeros(N_steps, 6);

for ti = 1:N_steps
    % ── Prediction ────────────────────────────────────────────────────────
    x_pred = F * x_hat;
    P_pred = F * P * F' + Q;

    % ── Update with all visible satellites ────────────────────────────────
    x_upd = x_pred;
    P_upd = P_pred;

    vis_idx = find(vis_mask(ti, :));

    for k = vis_idx
        r_s = sat_pos(ti,:,k)';
        v_s = sat_vel(ti,:,k)';

        p_hat = x_upd(1:3);
        v_hat = x_upd(4:6);

        % Predicted geometry
        diff  = r_s - p_hat;
        range = norm(diff);
        if range < 1e3, continue; end
        los   = diff / range;

        % Predicted Doppler
        v_rel    = v_s - v_hat;
        rho_dot  = -dot(v_rel, los);
        h_pred   = -(f_c/c) * rho_dot;

        % Innovation
        z_k = doppler_meas(ti, k);
        if isnan(z_k), continue; end
        nu_k = z_k - h_pred;

        % ── Jacobian H (1x6) ──────────────────────────────────────────────
        % Position partial (same derivation as LS):
        dlos_dp  = -(eye(3) - los*los') / range;
        drhodot_dp = -v_rel' * dlos_dp;     % 1x3
        dh_dp = (f_c/c) * drhodot_dp;       % note: sign via chain rule

        % Velocity partial:
        dh_dv = (f_c/c) * los';             % 1x3

        H_k = [dh_dp(:)', dh_dv(:)'];       % 1x6

        % ── Kalman update (scalar measurement — sequential) ───────────────
        S_k = H_k * P_upd * H_k' + R;
        K_k = (P_upd * H_k') / S_k;         % 6x1 gain

        x_upd = x_upd + K_k * nu_k;

        % Joseph-form covariance update (numerically stable)
        I_KH  = eye(6) - K_k * H_k;
        P_upd = I_KH * P_upd * I_KH' + K_k * R * K_k';

        % Symmetrize
        P_upd = (P_upd + P_upd') / 2;
    end

    x_hat = x_upd;
    P     = P_upd;

    pos_ekf(ti,:) = x_hat(1:3)';
    vel_ekf(ti,:) = x_hat(4:6)';
    P_hist(ti,:)  = diag(P)';
end
end
