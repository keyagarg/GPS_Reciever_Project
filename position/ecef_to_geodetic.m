function [lat, lon, h] = ecef_to_geodetic(xyz)
%ECEF_TO_GEODETIC  ECEF (x,y,z) in meters -> WGS84 latitude, longitude (deg) and ellipsoid height (m).
%
%   [lat, lon, h] = ecef_to_geodetic([x y z])
%   [lat, lon, h] = ecef_to_geodetic(XYZ)      % XYZ is M x 3, one point per row -> M x 1 outputs
%
%   MATLAB port of ecefToGeo() from the GPS-Tutorial (gpslib_tutorial.py), which implements
%       K. Osen, "Accurate Conversion of Earth-Fixed Earth-Centered Coordinates to Geodetic
%       Coordinates", NTNU research report, 2017, hal-01704943v2.
%   Plain MATLAB, no Mapping Toolbox (it would be ecef2geodetic there).
%
% OUTPUTS
%   lat  geodetic latitude, degrees (-90..90), positive north
%   lon  longitude, degrees (-180..180), positive east
%   h    height above the WGS84 ELLIPSOID, meters. This is NOT height above sea level:
%        in Karlsruhe (the tutorial's site) the geoid is ~48 m above the ellipsoid, so
%        a phone/map "elevation" will be ~48 m lower than h there. In Charlottesville the
%        geoid is ~33 m BELOW the ellipsoid, so there h is ~33 m lower than map elevation.
%   Points too close to the Earth's centre (H < Hmin, inside ~ 50 km) return NaN.
%
% WHY NOT JUST lat = atan(z / sqrt(x^2+y^2))?
%   That is the GEOCENTRIC latitude (angle at the Earth's centre). The Earth is flattened
%   (polar radius 21 km shorter), so the line normal to the ellipsoid surface does not pass
%   through the centre. GEODETIC latitude (what maps use) is the angle of that surface
%   normal. They differ by up to 0.19 deg ~ 21 km. Finding geodetic latitude means solving
%   a quartic equation; the textbook way iterates (Bowring), Osen solves it in closed form
%   (Ferrari-style) and then does ONE Newton-Raphson polish step. Result is accurate to
%   ~ nanometers anywhere from the surface out to GPS orbit.
%
%   The variable names below follow Osen's paper / the tutorial so the two can be compared
%   line by line. The constants are written out from a and f instead of as 20-digit
%   literals; they agree with the tutorial's literals to double precision.
%
% See also geodetic_to_ecef, ecef_to_enu, gps_ls_position.

    % ---- WGS84 ellipsoid --------------------------------------------------------------------
    a   = 6378137.0;                 % semi-major axis (equatorial radius), m
    f   = 1 / 298.257223563;         % flattening
    e2  = f * (2 - f);               % first eccentricity squared, e^2 = (a^2-b^2)/a^2
                                     % (b = a(1-f) = polar radius, 6356752.3 m)

    % ---- derived constants (names as in Osen / tutorial) -------------------------------------
    invaa    = 1 / a^2;              % 1/(a^2)
    l      = e2 / 2;               % (e^2)/2
    p1mee    = 1 - e2;               % 1-(e^2)
    p1meedaa = (1 - e2) / a^2;       % (1-(e^2))/(a^2)
    Hmin     = e2^6 / 4;             % (e^12)/4
    ll4      = e2^2;                 % e^4
    ll       = e2^2 / 4;             % (e^4)/4
    invcbrt2 = 1 / 2^(1/3);          % 1/(2^(1/3))
    inv3     = 1 / 3;
    inv6     = 1 / 6;
    r2d      = 180 / pi;

    if isvector(xyz) && numel(xyz) == 3
        xyz = xyz(:).';              % single point -> 1 x 3
    end
    M = size(xyz, 1);
    lat = NaN(M, 1);  lon = NaN(M, 1);  h = NaN(M, 1);

    for k = 1:M
        x = xyz(k, 1);  y = xyz(k, 2);  z = xyz(k, 3);

        % Normalised squared distances from the rotation axis (m) and equator plane (n)
        ww  = x * x + y * y;         % w^2, squared distance from the z-axis
        m   = ww * invaa;
        n   = z * z * p1meedaa;
        mpn = m + n;

        % Coefficients of the resolvent cubic of the latitude quartic
        p = inv6 * (mpn - ll4);
        G = m * n * ll;
        H = 2 * p * p * p + G;
        if H < Hmin
            continue;                % too close to the centre, leave NaN (tutorial returns None)
        end

        % Cardano: one real root of the resolvent cubic
        C    = (H + G + 2 * sqrt(H * G))^inv3 * invcbrt2;
        i    = -ll - 0.5 * mpn;
        P    = p * p;
        beta = inv3 * i - C - P / C;
        k2   = ll * (ll - mpn);      % called k in the paper (renamed: k is the loop index)

        % Ferrari: split the quartic into two quadratics and pick the physical root t
        t1 = beta * beta - k2;
        t2 = sqrt(t1);
        t3 = t2 - 0.5 * (beta + i);
        t4 = sqrt(t3);
        t5 = abs(0.5 * (beta - i));  % abs(): may dip just below 0 from rounding near +-45.3 deg
        t6 = sqrt(t5);
        if m < n
            t7 = t6;
        else
            t7 = -t6;
        end
        t = t4 + t7;

        % One Newton-Raphson step on the quartic F(t) = t^4 + 2 i t^2 + 2 j t + k
        j    = l * (m - n);
        g    = 2 * j;
        tt   = t * t;
        ttt  = tt * t;
        tttt = tt * tt;
        F    = tttt + 2 * i * tt + g * t + k2;
        dFdt = 4 * ttt + 4 * i * t + g;
        dt   = -F / dFdt;

        % Latitude (range -pi/2..pi/2)
        u  = t + dt + l;
        v  = t + dt - l;
        w  = sqrt(ww);
        zu = z * u;
        wv = w * v;
        lat_rad = atan2(zu, wv);

        % Height: distance from the foot point on the ellipsoid, sign by inside/outside
        invuv = 1 / (u * v);
        dw = w - wv * invuv;
        dz = z - zu * p1mee * invuv;
        da = sqrt(dw * dw + dz * dz);
        if u < 1
            h(k) = -da;              % below the ellipsoid surface
        else
            h(k) = da;
        end

        % Longitude is easy: just the angle in the equatorial plane (range -pi..pi)
        lon_rad = atan2(y, x);

        lat(k) = r2d * lat_rad;
        lon(k) = r2d * lon_rad;
    end
end
