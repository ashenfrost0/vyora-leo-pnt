# Cognitive Opportunistic LEO-PNT — MATLAB Simulation

## Overview

This framework simulates a **passive LEO Signals of Opportunity (SoOP) navigation system**
that exploits Doppler shift measurements from 20 commercial LEO satellites (Starlink/OneWeb/Kuiper-like)
to estimate a ground user's 3D position without satellite cooperation.

---

## File Structure

```
LEO_PNT_Simulation/
├── main_LEO_PNT.m                  ← RUN THIS FILE
├── define_parameters.m             ← All configurable parameters
├── generate_satellite_ephemeris.m  ← Keplerian orbit propagation + TLE errors
├── simulate_user_trajectory.m      ← 3D user motion on Earth surface
├── generate_doppler_measurements.m ← Doppler physics + noise + visibility
├── least_squares_estimator.m       ← Iterative WLS position solver
├── extended_kalman_filter.m        ← EKF recursive estimator
├── compute_statistics.m            ← RMSE, CEP, GDOP metrics
├── run_single_simulation.m         ← Single-run pipeline
├── run_monte_carlo.m               ← 100-run Monte Carlo + plot
├── plot_all_results.m              ← All 7 diagnostic figures
└── lla2ecef_custom.m               ← WGS-84 coordinate conversion
```

---

## Signal Model

```
Observed Doppler:
  f_d^k = -(f_c / c) · dot(v_sat^k - v_user, los^k) + ε

where:
  f_c     = 11.7 GHz (Ku-band carrier)
  c       = 299,792,458 m/s
  los^k   = unit vector from user to satellite k
  ε ~ N(0, σ_d²),   σ_d = 1.5 Hz
```

---

## Positioning Algorithms

### 1. Weighted Least Squares (WLS)
Linearizes the Doppler observation around current estimate x̂:
```
  Δx̂ = (H'WH)⁻¹ H'W Δy
```
- Iterates until ||Δp|| < 0.01 m
- Minimum 4 visible satellites required

### 2. Extended Kalman Filter (EKF)
6-state filter: x = [px, py, pz, vx, vy, vz]

**Predict:**
```
  x_k|k-1 = F · x_k-1
  P_k|k-1 = F · P · F' + Q
```

**Update (sequential per satellite):**
```
  K = P · H' · (H·P·H' + R)⁻¹
  x ← x + K · (z - h(x))
  P ← (I - KH)·P·(I - KH)' + K·R·K'   ← Joseph form
```

---

## Key Metrics

| Metric | Description |
|--------|-------------|
| RMSE | Root Mean Square 3D position error |
| CEP50 | 50th percentile 3D error (circular error probable) |
| CEP95 | 95th percentile 3D error |
| GDOP | Geometric Dilution of Precision |
| Improvement | RMSE_LS / RMSE_EKF ratio |

---

## Outputs

**7 Figures:**
1. 3D Satellite Constellation + User Path (black background)
2. Navigation Path: True vs LS vs EKF (ENU projection)
3. Position Error over Time (log scale + improvement ratio)
4. Doppler Residuals (time series + histogram vs Gaussian)
5. GDOP over Time + EKF Position Uncertainty
6. Satellite Sky Plot (polar, azimuth/elevation)
7. ECEF Component Errors (X, Y, Z separately)

**Monte Carlo Figure (6 subplots):**
- RMSE distribution comparison (LS vs EKF)
- CEP95 distribution
- GDOP distribution
- RMSE vs GDOP scatter
- Improvement factor histogram
- Visible satellite count distribution

---

## Configuration

Edit `define_parameters.m` to change:
- `N_sat`: number of satellites (default 20)
- `alt_mean`: orbital altitude (default 550 km)
- `f_carrier`: signal frequency (default 11.7 GHz Ku-band)
- `sigma_doppler`: Doppler noise (default 1.5 Hz)
- `sigma_eph_pos`: ephemeris error (default 10 m)
- `T_total`: simulation duration (default 300 s)
- `mc_runs`: Monte Carlo trials (default 100)

---

## References

1. Khalife, J. & Kassas, Z. (2021). *Opportunistic UAV Navigation with Doppler Measurements from Starlink LEO Satellites.* IEEE Trans. AES.
2. Morales, J. et al. (2019). *Simultaneous Tracking of Multiple LEO Satellites.* ION GNSS+.
3. Brown, R. & Hwang, P. (2012). *Introduction to Random Signals and Applied Kalman Filtering.* Wiley.
4. IS-GPS-200 (2022). *NAVSTAR GPS Space Segment / Navigation User Interfaces.*
