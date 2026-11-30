function dp = earth_rotation_correction(rec_pos, range_est)
%EARTH_ROTATION_CORRECTION  Receiver displacement caused by Earth rotation during signal flight.
%
%   dp = earth_rotation_correction(rec_pos, range_est)
%
%   MATLAB port of rotEarth() from the GPS-Tutorial (gpslib_tutorial.py).
%
% INPUTS
%   rec_pos    4-vector [c*t0, x, y, z], current receiver guess (ECEF, m)
%   range_est  1 x N geometric ranges to the satellites, m
%
% OUTPUT
%   dp         3 x N displacement [dx; dy; dz] (m) of the receiver for each satellite
%
% WHY THIS IS NEEDED (Sagnac effect)
%   Satellite positions come from the ephemeris in the ECEF frame AT THE TIME OF
%   TRANSMISSION. ECEF rotates with the Earth. During the flight time dt = range/c
%   (about 67-86 ms) the Earth turns by omega_e*dt, so in that frame the receiver has
%   moved relative to where the satellite "aimed". At the equator that is up to
%   465 m/s * 0.08 s ~ 35 m, and it differs per satellite, so it does NOT cancel in the
%   clock term. Without it the fix is off by tens of meters.
%
%   Velocity of a point rotating about the z-axis: v = omega x r = omega_e * [-y; x; 0].
%   Small displacement for satellite i:  dp_i = v * dt_i = v * range_i / c.
%   (Exact version would rotate the satellite position by angle omega_e*dt_i about z;
%   for angles ~6e-6 rad the linear form is equivalent to well under a millimeter.)
%
% See also gps_ls_position.

    GPS_C       = 2.99792458e8;      % speed of light, m/s
    OMEGA_EARTH = 7.292115147e-5;    % Earth rotation rate, rad/s (value used by the tutorial)

    dt = range_est(:).' / GPS_C;                          % 1 x N flight times, s
    v  = [-rec_pos(3) * OMEGA_EARTH;                      % -y * omega
           rec_pos(2) * OMEGA_EARTH;                      %  x * omega
           0];                                            % rotation is about z
    dp = v * dt;                                          % 3x1 * 1xN = 3 x N (outer product)
end
