function xyz = geodetic_to_ecef(lat, lon, h)
%GEODETIC_TO_ECEF  WGS84 latitude/longitude (deg) and ellipsoid height (m) -> ECEF [x y z] (m).
%
%   xyz = geodetic_to_ecef(lat, lon, h)     % scalars -> 1 x 3, column vectors -> M x 3
%
%   MATLAB port of geoToEcef() from the GPS-Tutorial. The inverse of ecef_to_geodetic, used
%   to turn a known reference location (e.g. a phone fix) into ECEF for error checks.
%
%   N is the prime-vertical radius of curvature: the distance from the surface point along
%   its normal to the z-axis. It is a, stretched a little as latitude grows:
%       N = a / sqrt(1 - e^2 sin^2(lat))
%   then  x = (N+h) cos(lat) cos(lon),  y = (N+h) cos(lat) sin(lon),
%         z = ((1-e^2) N + h) sin(lat).
%
% See also ecef_to_geodetic, ecef_to_enu.

    a  = 6378137.0;                  % WGS84 semi-major axis, m
    f  = 1 / 298.257223563;          % WGS84 flattening
    e2 = f * (2 - f);                % eccentricity squared

    lat = lat(:) * pi / 180;
    lon = lon(:) * pi / 180;
    h   = h(:);

    N = a ./ sqrt(1 - e2 * sin(lat).^2);
    x = (N + h) .* cos(lat) .* cos(lon);
    y = (N + h) .* cos(lat) .* sin(lon);
    z = ((1 - e2) * N + h) .* sin(lat);
    xyz = [x y z];
end
