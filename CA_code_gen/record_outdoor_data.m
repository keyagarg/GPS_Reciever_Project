
% Fill in phonelat/phonelon from a phone GPS app at the same spot and time
clear all; close all;

fc=1575.42e6; % GPS L1 center frequency
fb=2.048e6; % baseband sampling rate (matches the tutorial's sample data)
gain=50; % manual RX gain (dB), checked with GPSR.m
trec=200; % recording length
spf=2^18; % samples per frame - 128ms at 2.048 MS/s
phonelat=38.032696706394;


 % fill in from phone GPS at the recording loc
phonelon=-78.51060490294729; % fill in from phone GPS at the recording loc
location='Bench near Thorton D-wing by ramp'; % short text description of location


rx = sdrrx('Pluto','RadioID','usb:0','CenterFrequency',fc,'GainSource','Manual','Gain',gain,'BasebandSampleRate',fb,'SamplesPerFrame',spf,'OutputDataType','int16');
for k=1:5, rx(); end % throw away startup frames

% capture frames back to back and write them to disk as interleaved int16 I,Q:
if ~exist('recordings','dir'), mkdir('recordings'); end
tstart=datetime('now','TimeZone','UTC'); % approximate UTC time of the first sample
datafile=fullfile('recordings',['gps_',char(tstart,'yyyyMMdd_HHmmss'),'.bin']);
fid=fopen(datafile,'w');
nframes=ceil(trec*fb/spf);
ndropped=0; % frames where the radio reported lost samples
peak=0; % largest sample magnitude seen, to check for clipping
disp(['Recording ',num2str(trec),' s to ',datafile,' ...']);
for k=1:nframes
    [rxdata,~,overflow]=rx();
    ndropped=ndropped+double(overflow);
    peak=max(peak,max(abs(double(rxdata))));
    fwrite(fid,[real(rxdata).'; imag(rxdata).'],'int16'); % I1 Q1 I2 Q2 ...
end
fclose(fid);
release(rx);

%small check to make sure the file size matches rate*duration*4 bytes (I+Q, int16 each):

d=dir(datafile);
expectedbytes=nframes*spf*4;
disp(['File size: ',num2str(d.bytes),' bytes (expected ',num2str(expectedbytes),')']);
if d.bytes~=expectedbytes
    warning('File size does not match the expected size. Check the recording.');
end

% save the settings and ground truth next to the recording:
save(strrep(datafile,'.bin','_info.mat'),'fc','fb','gain','trec','tstart','spf','nframes','ndropped','peak','phonelat','phonelon','location');
disp(['Frames with dropped samples: ',num2str(ndropped),' of ',num2str(nframes)]);
disp(['Peak amplitude: ',num2str(peak),' of 2048 full scale']);
if ndropped>0
    warning('Samples were dropped: close other programs, use a USB 2.0 port, run on battery power, and record again.');
end
if peak>1500
    warning('Close to clipping: lower the gain and record again.');
end

fid=fopen(datafile,'r');
raw=fread(fid,[2,spf],'int16=>double');
fclose(fid);
x=complex(raw(1,:),raw(2,:)).';
[psd,f]=pwelch(x,4096,2048,4096,fb,'centered','power');
figure(1);
clf;
plot((f+fc)/1e6,10*log10(psd))
xlabel('Frequency (MHz)')
ylabel('Rx PSD (dB/Hz)')
title(['Recording spectrum: ',datafile],'Interpreter','none')