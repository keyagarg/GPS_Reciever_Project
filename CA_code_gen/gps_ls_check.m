function [x, res, llh] = gps_ls_check(S0, P, x0)
%GPS_LS_CHECK  Least-squares position/clock fix used to check pseudoranges.
%   [x, res, llh] = gps_ls_check(S0, P, x0)
%   S0 : nS x 3 satellite ECEF positions at their TRANSMIT times (m)
%   P  : nS x 1 pseudoranges (m)
%   x0 : optional start [x y z b] (default zeros)
%   x  : [x y z b], b = receiver clock bias in metres
%   res: pseudorange residuals (m); llh = [lat lon h] in deg, deg, m.
%   Each iteration rotates every satellite about the z axis by the Earth
%   rotation during its own signal travel time (range/c).

    we = 7.2921151467e-5;  c = 299792458;
    if nargin < 3 || isempty(x0), x0 = zeros(1, 4); end
    x = x0(:).';
    P = P(:);
    nS = size(S0, 1);
    for it = 1:20
        r0 = sqrt(sum((S0 - x(1:3)).^2, 2));
        th = we*r0/c;
        S  = [S0(:,1).*cos(th) + S0(:,2).*sin(th), -S0(:,1).*sin(th) + S0(:,2).*cos(th), S0(:,3)];
        d  = S - x(1:3);
        rg = sqrt(sum(d.^2, 2));
        H  = [-d./rg, ones(nS, 1)];
        dx = H \ (P - (rg + x(4)));
        x  = x + dx.';
        if norm(dx) < 1e-4, break; end
    end
    r0 = sqrt(sum((S0 - x(1:3)).^2, 2));  th = we*r0/c;
    S  = [S0(:,1).*cos(th) + S0(:,2).*sin(th), -S0(:,1).*sin(th) + S0(:,2).*cos(th), S0(:,3)];
    res = P - (sqrt(sum((S - x(1:3)).^2, 2)) + x(4));
    llh = ecef2llh(x(1:3));
end

function llh = ecef2llh(p)
    a = 6378137.0;  f = 1/298.257223563;  e2 = f*(2 - f);
    lon = atan2(p(2), p(1));
    rho = hypot(p(1), p(2));
    lat = atan2(p(3), rho*(1 - e2));
    for k = 1:8
        N = a/sqrt(1 - e2*sin(lat)^2);
        h = rho/cos(lat) - N;
        lat = atan2(p(3), rho*(1 - e2*N/(N + h)));
    end
    N = a/sqrt(1 - e2*sin(lat)^2);
    h = rho/cos(lat) - N;
    llh = [lat*180/pi, lon*180/pi, h];
end
