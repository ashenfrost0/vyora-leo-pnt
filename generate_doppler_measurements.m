function [doppler_meas, doppler_true, vis_mask, geometry] = ...
    generate_doppler_measurements(sat_pos, sat_vel, user_traj, params)
%GENERATE_DOPPLER_MEASUREMENTS  Simulates Doppler frequency observations.
%
%  PHYSICS OF DOPPLER SHIFT:
%  The observed Doppler frequency shift from satellite k is:
%
%    f_d^k = -(f_c / c) * dot(v_rel^k, los_hat^k) + noise
%
%  where:
%    v_rel^k   = v_sat^k - v_user   (relative velocity [m/s])
%    los_hat^k = (r_sat^k - r_user) / |r_sat^k - r_user|  (LOS unit vector)
%    f_c       = carrier frequency [Hz]
%    c         = speed of light [m/s]
%    noise ~ N(0, sigma_d^2)
%
%  The negative sign convention: positive Doppler when satellite approaches.
%  This is the "range-rate" form:  f_d = -f_c * (rho_dot / c)
%  where rho_dot = d/dt|r_sat - r_user| = -dot(v_rel, los_hat)
%
%  ELEVATION ANGLE:
%  Satellites below elev_mask degrees are excluded (multipath/blockage).
%  Elevation computed from local ENU frame at user position.
%
%  OUTPUT:
%    doppler_meas  [N_steps x N_sat]  Noisy Doppler [Hz] (NaN if invisible)
%    doppler_true  [N_steps x N_sat]  True Doppler [Hz]
%    vis_mask      [N_steps x N_sat]  Visibility boolean
%    geometry      struct with LOS vectors, ranges, elevations

N_steps = params.N_steps;
N_sat   = params.N_sat;
f_c     = params.f_carrier;
c       = params.c;
elev_min = deg2rad(params.elev_mask);

doppler_true = zeros(N_steps, N_sat);
doppler_meas = NaN(N_steps, N_sat);
vis_mask     = false(N_steps, N_sat);
los_vectors  = zeros(N_steps, 3, N_sat);
ranges       = zeros(N_steps, N_sat);
elevations   = zeros(N_steps, N_sat);

for ti = 1:N_steps
    r_u = user_traj.pos_true(ti, :)';   % user ECEF position [3x1]
    v_u = user_traj.vel_true(ti, :)';   % user ECEF velocity [3x1]

    % Local ENU frame at user (for elevation computation)
    lat_u = deg2rad(user_traj.LLA(ti,1));
    lon_u = deg2rad(user_traj.LLA(ti,2));
    e_U = [cos(lat_u)*cos(lon_u); cos(lat_u)*sin(lon_u); sin(lat_u)];

    for k = 1:N_sat
        r_s = sat_pos(ti, :, k)';   % satellite ECEF position [3x1]
        v_s = sat_vel(ti, :, k)';   % satellite ECEF velocity [3x1]

        % ── Line-of-sight vector ──────────────────────────────────────────
        diff_r = r_s - r_u;
        range  = norm(diff_r);
        los    = diff_r / range;    % unit LOS vector (user → sat)

        ranges(ti, k)       = range;
        los_vectors(ti,:,k) = los';

        % ── Elevation angle ───────────────────────────────────────────────
        % elev = arcsin(dot(los, up_unit))
        elev = asin(dot(los, e_U));
        elevations(ti, k) = rad2deg(elev);

        if elev < elev_min
            continue;  % satellite below horizon mask
        end

        vis_mask(ti, k) = true;

        % ── True Doppler shift ────────────────────────────────────────────
        % Radial velocity (range rate): rho_dot = -dot(v_rel, los)
        % Doppler:  f_d = -f_c * rho_dot / c = (f_c/c) * dot(v_rel, los)
        v_rel = v_s - v_u;
        rho_dot = -dot(v_rel, los);       % range rate [m/s] (positive = opening)
        f_d_true = -(f_c / c) * rho_dot; % Doppler [Hz]

        doppler_true(ti, k) = f_d_true;

        % ── Add measurement noise ─────────────────────────────────────────
        noise = params.sigma_doppler * randn();
        doppler_meas(ti, k) = f_d_true + noise;
    end
end

geometry.los_vectors = los_vectors;
geometry.ranges      = ranges;
geometry.elevations  = elevations;
end
