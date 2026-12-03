
clear all; close all;
resultsfile='fix_results.mat';

% WGS84 ellipsoid:
a=6378137; % semi-major axis (m)
f=1/298.257223563; % flattening
e2=f*(2-f); % first eccentricity squared
N=@(lat) a./sqrt(1-e2*sind(lat).^2); % prime vertical radius of curvature
lla2ecef=@(lat,lon,h) [(N(lat)+h).*cosd(lat).*cosd(lon), (N(lat)+h).*cosd(lat).*sind(lon), (N(lat)*(1-e2)+h).*sind(lat)];

if exist(resultsfile,'file')
    load(resultsfile,'recpos','datafile');
    info=load(strrep(datafile,'.bin','_info.mat'));
    phonelat=info.phonelat;
    phonelon=info.phonelon;
else
    error('fix_results.mat not found.');
   
end

if isnan(phonelat) || isnan(phonelon)
    error('fill in phonelat/phonelon in _info.mat.');
end
% mean receiver position, ECEF -> latitude, longitude, ellipsoid height (iterative):
recmean=mean(recpos,1);
p=sqrt(recmean(1)^2+recmean(2)^2);
reclon=atan2d(recmean(2),recmean(1));
reclat=atan2d(recmean(3),p*(1-e2)); % first guess
for k=1:10
    rech=p/cosd(reclat)-N(reclat);
    reclat=atan2d(recmean(3),p*(1-e2*N(reclat)/(N(reclat)+rech)));
end

% phone fix in ECEF, put at the receiver's height (phone altitudes use another reference):
phonepos=lla2ecef(phonelat,phonelon,rech);

% offset of the receiver from the phone in local east/north/up:
R=[-sind(phonelon) cosd(phonelon) 0; -sind(phonelat)*cosd(phonelon) -sind(phonelat)*sind(phonelon) cosd(phonelat); cosd(phonelat)*cosd(phonelon) cosd(phonelat)*sind(phonelon) sind(phonelat)];
enu=(R*(recmean-phonepos).').';
dist=norm(enu(1:2)); % horizontal distance
disp(['Receiver: ',num2str(reclat,'%.6f'),' N, ',num2str(reclon,'%.6f'),' E (mean of ',num2str(size(recpos,1)),' fixes)']);
disp(['Phone:    ',num2str(phonelat,'%.6f'),' N, ',num2str(phonelon,'%.6f'),' E']);
disp(['Distance to phone fix: ',num2str(dist,'%.1f'),' m (',num2str(enu(1),'%.1f'),' m east, ',num2str(enu(2),'%.1f'),' m north)']);
if dist<100
    disp('PASS: within 100 m of the phone fix.');
else
    disp('FAIL: more than 100 m from the phone fix.');
end