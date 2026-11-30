function enu = ecef_to_enu(xyz, ref_lat, ref_lon, ref_xyz)
%ECEF_TO_ENU  ECEF points -> local East/North/Up offsets (m) around a reference point.
%
%   enu = ecef_to_enu(XYZ, ref_lat, ref_lon, ref_xyz)
%
%   XYZ      M x 3 ECEF points, m
%   ref_lat, ref_lon   reference latitude/longitude, degrees (geodetic)
%   ref_xyz  1 x 3 ECEF of the reference point, m
%   enu      M x 3 [east north up] in meters
%
%   Used to plot a cloud of fixes in meters ("how far from the true spot?"), which is much
%   easier to read than lat/lon in degrees. Replaces the tutorial's locDistFromLatLon().
%
%   The rotation matrix's rows are the local unit vectors expressed in ECEF:
%       east  = [-sin(lon)            cos(lon)            0       ]
%       north = [-sin(lat)cos(lon)   -sin(lat)sin(lon)    cos(lat)]
%       up    = [ cos(lat)cos(lon)    cos(lat)sin(lon)    sin(lat)]
%   so  enu = R * (p - p_ref)  is just a dot product with each direction.
%
% See also ecef_to_geodetic, geodetic_to_ecef.

    la = ref_lat * pi / 180;
    lo = ref_lon * pi / 180;
    R = [ -sin(lo),           cos(lo),          0;
          -sin(la)*cos(lo),  -sin(la)*sin(lo),  cos(la);
           cos(la)*cos(lo),   cos(la)*sin(lo),  sin(la) ];

    d   = xyz - ref_xyz(:).';        % M x 3 offsets (implicit expansion, R2016b+ / Octave)
    enu = (R * d.').';
end
