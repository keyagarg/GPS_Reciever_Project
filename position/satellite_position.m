function [sat_xyz, sat_clock, sat_clock_relativistic] = satellite_position(eph, transmit_tow)
%SATELLITE_POSITION  Compute a GPS satellite position and clock correction.
%
% [sat_xyz, sat_clock, relativistic] = satellite_position(eph, transmit_tow)
%
% eph           ephemeris struct (the tutorial field names are accepted)
% transmit_tow  GPS time of week in seconds at satellite transmission
%
% sat_xyz       1 x 3 ECEF position in meters
% sat_clock     total satellite clock correction in seconds
% relativistic  relativistic part of the clock correction in seconds

MU = 3.986005e14;
OMEGA_E = 7.2921151467e-5;
% Kepler time and satellite-clock time use values at the same GPS week.
tk = transmit_tow - eph.Toe;
tk = gps_week_wrap(tk);
tk_clock = transmit_tow - eph.Toc;
tk_clock = gps_week_wrap(tk_clock);

a = eph.sqrtA^2;
n0 = sqrt(MU / a^3);
n = n0 + eph.deltaN;
Mk = eph.M0 + n * tk;
Mk = mod(Mk + pi, 2*pi) - pi;

Ek = Mk;
for k = 1:12
    E_next = Ek + (Mk - (Ek - eph.e*sin(Ek))) / (1 - eph.e*cos(Ek));
    if abs(E_next - Ek) < 1e-12
        Ek = E_next;
        break;
    end
    Ek = E_next;
end

vk = atan2(sqrt(1-eph.e^2)*sin(Ek), cos(Ek)-eph.e);
uk = vk + eph.omegaSmall;
duk = eph.Cuc*cos(2*uk) + eph.Cus*sin(2*uk);
drk = eph.Crc*cos(2*uk) + eph.Crs*sin(2*uk);
dik = eph.Cic*cos(2*uk) + eph.Cis*sin(2*uk);

u = uk + duk;
r = a*(1-eph.e*cos(Ek)) + drk;
i = eph.i0 + eph.IDOT*tk + dik;

Omega = eph.omegaBig + (eph.omegaDot-OMEGA_E)*tk - OMEGA_E*eph.Toe;
xp = r*cos(u);
yp = r*sin(u);

sat_xyz = [xp*cos(Omega) - yp*cos(i)*sin(Omega), ...
           xp*sin(Omega) + yp*cos(i)*cos(Omega), ...
           yp*sin(i)];

sat_clock_relativistic = -4.442807633e-10*eph.e*eph.sqrtA*sin(Ek);
sat_clock = eph.af0 + eph.af1*tk_clock + eph.af2*tk_clock^2 ...
    + sat_clock_relativistic - eph.Tgd;
end

function y = gps_week_wrap(y)
while y > 302400
    y = y - 604800;
end
while y < -302400
    y = y + 604800;
end
end
