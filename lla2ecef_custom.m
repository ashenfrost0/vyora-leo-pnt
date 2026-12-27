function ecef = lla2ecef_custom(lat_deg, lon_deg, h_m)
%LLA2ECEF_CUSTOM  Converts geodetic LLA to ECEF using WGS-84.
%
%  WGS-84 ELLIPSOID MODEL:
%    a  = 6378137.0 m          (semi-major axis)
%    f  = 1/298.257223563      (flattening)
%    b  = a*(1-f)              (semi-minor axis)
%    e² = 1 - (b/a)²          (first eccentricity squared)
%
%  Radius of curvature in prime vertical:
%    N(φ) = a / sqrt(1 - e²·sin²φ)
%
%  ECEF coordinates:
%    X = (N + h) · cos(φ) · cos(λ)
%    Y = (N + h) · cos(φ) · sin(λ)
%    Z = (N·(1-e²) + h) · sin(φ)
%
%  INPUTS:
%    lat_deg, lon_deg  geodetic latitude and longitude [degrees]
%    h_m               ellipsoidal height [m]
%
%  OUTPUT:
%    ecef  [3x1] ECEF position vector [m]

a  = 6378137.0;
f  = 1 / 298.257223563;
b  = a * (1 - f);
e2 = 1 - (b/a)^2;

lat = deg2rad(lat_deg);
lon = deg2rad(lon_deg);
h   = h_m;

N_phi = a / sqrt(1 - e2 * sin(lat)^2);

X = (N_phi + h) * cos(lat) * cos(lon);
Y = (N_phi + h) * cos(lat) * sin(lon);
Z = (N_phi*(1-e2) + h)    * sin(lat);

ecef = [X; Y; Z];
end
