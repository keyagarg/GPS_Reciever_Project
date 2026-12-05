function [x, y, z, dtsv, parts] = sat_pos_time(eph, tsv)
%SAT_POS_TIME  Satellite ECEF position and clock correction (IS-GPS-200).
%   [x,y,z,dtsv,parts] = sat_pos_time(eph, tsv)
%   tsv  : SV time of week of transmission (s), scalar or vector, i.e. the
%          time the satellite's own clock/message says.
%   x,y,z: ECEF position at the TRANSMISSION time (frame of that instant,
%          not yet corrected for Earth rotation during the signal transit).
%   dtsv : total SV clock correction (s) = af0 + af1*dt + af2*dt^2 + dtr - TGD
%          (single-frequency L1 C/A form). True GPS time of transmission is
%          t = tsv - dtsv.
%   parts: .dtr (relativistic, s), .dtpoly (polynomial, s), .tgd (s), .E (rad)

    mu = 3.986005e14;  we = 7.2921151467e-5;  c = 299792458;
    tsv = tsv(:);
    A  = eph.sqrtA^2;
    n0 = sqrt(mu/A^3);
    F  = -2*sqrt(mu)/c^2;                         % -4.442807633e-10 s/sqrt(m)
    dtsv = zeros(size(tsv));
    for it = 1:3                                  % dtsv depends weakly on t itself
        t  = tsv - dtsv;
        tk = wrap(t - eph.toe);
        M  = eph.M0 + (n0 + eph.dn)*tk;
        E  = M;
        for k = 1:12, E = E - (E - eph.e*sin(E) - M)./(1 - eph.e*cos(E)); end
        dtr    = F*eph.e*eph.sqrtA*sin(E);        % relativistic correction
        tc     = wrap(t - eph.toc);
        dtpoly = eph.af0 + eph.af1*tc + eph.af2*tc.^2;
        dtsv   = dtpoly + dtr - eph.tgd;
    end
    nu  = atan2(sqrt(1 - eph.e^2)*sin(E), cos(E) - eph.e);
    Phi = nu + eph.w;
    s2 = sin(2*Phi);  c2 = cos(2*Phi);
    u   = Phi + eph.Cus*s2 + eph.Cuc*c2;
    r   = A*(1 - eph.e*cos(E)) + eph.Crs*s2 + eph.Crc*c2;
    inc = eph.i0 + eph.Cis*s2 + eph.Cic*c2 + eph.idot*tk;
    xp = r.*cos(u);  yp = r.*sin(u);
    Om = eph.Om0 + (eph.Omd - we)*tk - we*eph.toe;
    x = xp.*cos(Om) - yp.*cos(inc).*sin(Om);
    y = xp.*sin(Om) + yp.*cos(inc).*cos(Om);
    z = yp.*sin(inc);
    parts = struct('dtr', dtr, 'dtpoly', dtpoly, 'tgd', eph.tgd, 'E', E);
end

function t = wrap(t)
    t = mod(t + 302400, 604800) - 302400;        % week crossover
end
