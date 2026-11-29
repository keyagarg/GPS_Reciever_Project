% GPS L1 spectrum check: active antenna powered vs. unpowered
clear all; close all;
fc=1575.42e6; % GPS L1 center frequency
fb=20e6; % baseband sampling rate, wide enough to see the antenna filter
rx = sdrrx('Pluto','RadioID','usb:0','CenterFrequency',fc,'GainSource','Manual','Gain',50,'BasebandSampleRate',fb,'SamplesPerFrame',2^20,'OutputDataType','double');
% receive data with antenna powered:
input('Connect the battery (antenna POWERED), then press Enter');
rx(); % throw away first frame (startup transient)
rxon = rx();
% receive data with antenna unpowered:
input('Disconnect the battery (antenna UNPOWERED), then press Enter');
rx();
rxoff = rx();
% check for clipping (samples should stay well below 1):
disp(['Peak amplitude powered: ',num2str(max(abs(rxon))),'   unpowered: ',num2str(max(abs(rxoff)))]);
% spectrum of both captures:
[psdon,f] = pwelch(rxon,4096,2048,4096,rx.BasebandSampleRate,'centered','power');
[psdoff,f] = pwelch(rxoff,4096,2048,4096,rx.BasebandSampleRate,'centered','power');
f=f+rx.CenterFrequency;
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
rise=mean(10*log10(psdon(mid)))-mean(10*log10(psdoff(mid)));
disp(['Noise floor rise near L1: ',num2str(rise),' dB']);
% save captures:
save('spectrum_check.mat','rxon','rxoff','fb','fc');
release(rx);