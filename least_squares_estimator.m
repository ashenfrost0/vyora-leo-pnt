function [pos_ls, vel_ls, ls_valid, GDOP] = ...
    least_squares_estimator(doppler_meas, sat_pos, sat_vel, vis_mask, params)
%LEAST_SQUARES_ESTIMATOR  Iterative Weighted Least Squares Doppler positioning.
%
%  OBSERVATION MODEL:
%  For satellite k, the Doppler observation is linearized around estimate x̂:
%
%    f_d^k ≈ h^k(x̂) + H^k * Δx
%
%  where the measurement function is:
%    h^k(x) = (f_c/c) * dot(v_sat^k - v_user, los^k(x))
%
%  JACOBIAN (measurement matrix row for satellite k):
%  Differentiating h^k w.r.t. [pos; vel]:
%
%    ∂h/∂p = (f_c/c) * [(v_rel · los)/range] * los  - (f_c/c) * v_rel/range
%           = (f_c/c) * [I - los*los'] * v_rel / range  [1x3]
%
%    ∂h/∂v = -(f_c/c) * los'   [1x3]
%
%  Full Jacobian row: H^k = [∂h/∂p | ∂h/∂v]   [1x6]
%
%  WEIGHTED LEAST SQUARES:
%    Δx̂ = (H' W H)^{-1} H' W Δy
%  where W = diag(1/sigma_d^2) and Δy = y - h(x̂)
%
%  GDOP (Geometric Dilution of Precision):
%    GDOP = sqrt(trace((H'H)^{-1}))  [position submatrix]
%
%  OUTPUT:
%    pos_ls    [N_steps x 3]  LS position estimates [m]
%    vel_ls    [N_steps x 3]  LS velocity estimates [m/s]
%    ls_valid  [N_steps x 1]  Validity flag (enough visible sats)
%    GDOP      [N_steps x 1]  Geometric DOP

N_steps = params.N_steps;
f_c = params.f_carrier;
c   = params.c;
sigma_d = params.sigma_doppler;
min_sats = 4;  % minimum for 6-state (3 pos + 3 vel) solution

pos_ls   = zeros(N_steps, 3);
vel_ls   = zeros(N_steps, 3);
ls_valid = false(N_steps, 1);
GDOP     = NaN(N_steps, 1);

% Use true initial position as LS warm start (first step)
x_init = [params.user_ECEF0(:); zeros(3,1)];  % [pos; vel]

x_prev = x_init;

for ti = 1:N_steps
    vis_idx = find(vis_mask(ti, :));
    n_vis   = length(vis_idx);

    if n_vis < min_sats
        pos_ls(ti,:)  = x_prev(1:3)';
        vel_ls(ti,:)  = x_prev(4:6)';
        ls_valid(ti)  = false;
        continue;
    end

    % Initialize iteration
    x_hat = x_prev;

    for iter = 1:params.ls_max_iter
        H   = zeros(n_vis, 6);
        y   = zeros(n_vis, 1);
        h   = zeros(n_vis, 1);

        p_hat = x_hat(1:3);
        v_hat = x_hat(4:6);

        for j = 1:n_vis
            k   = vis_idx(j);
            r_s = sat_pos(ti,:,k)';
            v_s = sat_vel(ti,:,k)';

            % Geometry
            diff   = r_s - p_hat;
            range  = norm(diff);
            los    = diff / range;

            % Relative velocity
            v_rel = v_s - v_hat;

            % Predicted Doppler measurement
            rho_dot = -dot(v_rel, los);
            h(j) = -(f_c/c) * rho_dot;

            % ── Jacobian computation ─────────────────────────────────────
            % Partial w.r.t. position (3x1):
            % d(rho_dot)/d(p) = d/dp [-dot(v_rel, los)]
            %                 = -v_rel' * d(los)/d(p)
            % d(los)/d(p) = -(I - los*los') / range
            % => d(rho_dot)/d(p) = v_rel'*(I - los*los')/range
            % => d(h)/d(p) = -(f_c/c) * d(rho_dot)/d(p)
            %               = -(f_c/c) * v_rel'*(I - los*los')/range
            dlos_dp  = -(eye(3) - los*los') / range;
            drhodot_dp = v_rel' * (-dlos_dp);  % sign from chain rule
            dh_dp = -(f_c/c) * (-drhodot_dp);

            % Partial w.r.t. velocity (3x1):
            % d(rho_dot)/d(v_user) = d/dv[-dot(v_s - v_u, los)] = los
            % => d(h)/d(v) = -(f_c/c) * los'
            dh_dv = (f_c/c) * los';

            H(j,:) = [dh_dp(:)', dh_dv(:)'];

            % Measurement residual
            y(j) = doppler_meas(ti, k) - h(j);
        end

        % ── Weighted Least Squares update ─────────────────────────────────
        W     = eye(n_vis) / sigma_d^2;
        HtWH  = H' * W * H;

        % Regularize if ill-conditioned
        if rcond(HtWH) < 1e-12
            HtWH = HtWH + 1e-6 * eye(6);
        end

        delta_x = (HtWH \ (H' * W * y));
        x_hat   = x_hat + delta_x;

        % Check convergence
        if norm(delta_x(1:3)) < params.ls_conv_thr
            break;
        end
    end

    pos_ls(ti,:)  = x_hat(1:3)';
    vel_ls(ti,:)  = x_hat(4:6)';
    ls_valid(ti)  = true;
    x_prev        = x_hat;

    % ── GDOP computation ─────────────────────────────────────────────────
    % Using only position rows of H (first 3 columns)
    H_pos = H(:, 1:3);
    HtH   = H_pos' * H_pos;
    if rcond(HtH) > 1e-12
        Q_pos_cov = inv(HtH);
        GDOP(ti)  = sqrt(trace(Q_pos_cov));
    else
        GDOP(ti) = NaN;
    end
end
end
