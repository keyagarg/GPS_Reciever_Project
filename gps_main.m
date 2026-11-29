% GPS receiver main script (ECE 4710 GPS project)

clear all; close all;
fc=1575.42e6; % GPS L1 center frequency
fb=2.048e6; % baseband sampling rate (same as the tutorial's sample data)
gain=50; % manual RX gain (dB), checked with GPSR.m
trec=5; % capture length (s)
spf=2^18; % samples per frame (128 ms at 2.048 MS/s)

rx = sdrrx('Pluto','RadioID','usb:0','CenterFrequency',fc,'GainSource','Manual','Gain',gain,'BasebandSampleRate',fb,'SamplesPerFrame',spf,'OutputDataType','int16');
for k=1:5, rx(); end % throw away startup frames

% capture frames back to back and write them to disk as interleaved int16 I,Q:
if ~exist('recordings','dir'), mkdir('recordings'); end
tstart=datetime('now','TimeZone','UTC'); % approximate UTC time of the first sample
datafile=fullfile('recordings',['gps_',char(tstart,'yyyyMMdd_HHmmss'),'.bin']);
fid=fopen(datafile,'w');
nframes=ceil(trec*fb/spf);
ndropped=0; % frames where the radio reported lost samples
disp(['Capturing ',num2str(trec),' s to ',datafile,' ...']);
for k=1:nframes
    [rxdata,~,overflow]=rx();
    ndropped=ndropped+double(overflow);
    fwrite(fid,[real(rxdata).'; imag(rxdata).'],'int16'); % I1 Q1 I2 Q2 ...
end
fclose(fid);
release(rx);
save(strrep(datafile,'.bin','_info.mat'),'fc','fb','gain','trec','tstart','ndropped');
disp(['Frames with dropped samples: ',num2str(ndropped),' of ',num2str(nframes)]);

% spectrum of the last frame (antenna filter hump should be visible):
x=double(rxdata);
disp(['Peak amplitude: ',num2str(max(abs(x))),' of 2048 full scale']);
[psd,f]=pwelch(x,4096,2048,4096,fb,'centered','power');
figure(1);
clf;
plot((f+fc)/1e6,10*log10(psd))
xlabel('Frequency (MHz)')
ylabel('Rx PSD (dB/Hz)')
title('Captured GPS L1 spectrum')