
clear all; close all;
base='gps_20261205_170107'; % recording name, without .bin
prfile=fullfile('pr_plots',['pseudoranges_',base,'_out.mat']); % saved by gps_pseudoranges
infofile=fullfile('recordings',[base,'_info.mat']); % saved by record_outdoor_data

% phone position, used only if the recording's _info.mat is not on this computer:
phonelat=38.032696706394;
phonelon=-78.51060490294729;

% WGS84 ellipsoid:
a=6378137; % semi-major axis (m)
f=1/298.257223563; % flattening
e2=f*(2-f); % first eccentricity squared
N=@(lat) a./sqrt(1-e2*sind(lat).^2); % prime vertical radius of curvature
lla2ecef=@(lat,lon,h) [(N(lat)+h).*cosd(lat).*cosd(lon), (N(lat)+h).*cosd(lat).*sind(lon), (N(lat)*(1-e2)+h).*sind(lat)];
% receiver fixes: out.fix is [x y z clockbias] per epoch, ECEF in m

if ~exist(prfile,'file')
    error(['Not found: ',prfile,'. Run run_pseudoranges.m on this recording first.']);
end
load(prfile,'out');
recpos=out.fix(:,1:3);
recpos=recpos(~any(isnan(recpos),2),:); % drop epochs without a fix
if isempty(recpos)
    error('No position fixes in the results (fewer than 4 satellites?).');
end
% phone position from the recording's _info.mat if it is here:
if exist(infofile,'file')
    info=load(infofile);
    phonelat=info.phonelat;
    phonelon=info.phonelon;
    disp(['Phone position from ',infofile]);
else
    disp([infofile,' not found: using the phone position typed in at the top.']);
end
if isnan(phonelat) || isnan(phonelon)
    error('Phone position is missing.');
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
disp(['Satellites used: PRN ',num2str(out.prns)]);
disp(['Receiver: ',num2str(reclat,'%.6f'),' N, ',num2str(reclon,'%.6f'),' E (mean of ',num2str(size(recpos,1)),' fixes)']);
disp(['Phone:    ',num2str(phonelat,'%.6f'),' N, ',num2str(phonelon,'%.6f'),' E']);
disp(['Distance to phone fix: ',num2str(dist,'%.1f'),' m (',num2str(enu(1),'%.1f'),' m east, ',num2str(enu(2),'%.1f'),' m north)']);
if dist<100
    disp('PASS: within 100 m of the phone fix.');
else
    disp('FAIL: more than 100 m from the phone fix.');
end