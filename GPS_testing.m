% GPS L1 spectrum check: active antenna powered vs. unpowered
% release(rx) before each pause stops the radio, so old buffered samples
% from before the hardware change are not read back as the new capture.
clear all; close all;
fc=1575.42e6; % GPS L1 center frequency
fb=20e6; % baseband sampling rate, wide enough to see the antenna filter
nflush=5; % frames to throw away after the radio starts
rx = sdrrx('Pluto','RadioID','usb:0','CenterFrequency',fc,'GainSource','Manual','Gain',50,'BasebandSampleRate',fb,'SamplesPerFrame',2^20,'OutputDataType','double');
% receive data with antenna powered:
input('Connect the battery (antenna POWERED), then press Enter');
for k=1:nflush, rx(); end % throw away startup frames
rxon = rx();
release(rx); % stop streaming while hardware is changed
% receive data with antenna unpowered:
input('Disconnect the battery (antenna UNPOWERED), then press Enter');
for k=1:nflush, rx(); end
rxoff = rx();
release(rx);
% check for clipping (samples should stay well below 1):
disp(['Peak amplitude powered: ',num2str(max(abs(rxon))),'   unpowered: ',num2str(max(abs(rxoff)))]);
% spectrum of both captures:
[psdon,f] = pwelch(rxon,4096,2048,4096,fb,'centered','power');
[psdoff,f] = pwelch(rxoff,4096,2048,4096,fb,'centered','power');
f=f+fc;
figure(1);
clf;
plot(f/1e6,10*log10(psdon))
hold on;
plot(f/1e6,10*log10(psdoff))
xlabel('Frequency (MHz)')
ylabel('Rx PSD (dB/Hz)')
title('GPS L1 spectrum, antenna powered vs. unpowered')
legend('Powered','Unpowered')
% noise floor rise within 1 MHz of L1 (skipping the DC spike at the center):
mid=abs(f-fc)<1e6 & abs(f-fc)>50e3;
rise=median(10*log10(psdon(mid)))-median(10*log10(psdoff(mid)));
disp(['Noise floor rise near L1: ',num2str(rise),' dB']);
% save captures:
save('spectrum_check.mat','rxon','rxoff','fb','fc');
