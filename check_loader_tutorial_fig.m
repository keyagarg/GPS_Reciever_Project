% CHECK_LOADER_TUTORIAL_FIG  Reproduce the tutorial's Example 3 and Example 4
% figures from samples read with load_gps_data.m, to show the loader works.
%
% Tutorial figures being reproduced (GPS-Tutorial.pdf):
%   page 12, Example 3: "Correlation for satellite PRN24 after demodulation"
%            with the Doppler slider at 0 Hz -> noise only, no peak.
%   page 16, Example 4: "Correlation PRN24" at Doppler -667.1 Hz
%            -> one sharp peak (about 83) at delay ~1370 above noise of ~20-30,
%            and "Amplitude PRN24": I(t) and Q(t) for 127 ms, noisy around 0
%            within +-0.06 (phase offset slider left at 0).
% If the loader reads the file correctly, the plots here should look the same.
%
% Like the tutorial, this uses the second block of samples it reads
% (readData(..., smpNo=2) skips one block first):
%   Example 3 reads blocks of 2048 samples      -> samples 2048 .. 4095
%   Example 4 reads blocks of 128*2048 samples  -> samples 262144 .. 524287
%
% Only plain MATLAB built-ins are used (fft, ifft, interp1, plot). The C/A
% code is generated here with the standard G1/G2 shift registers.

clear; close all;

datafile = 'tutorial_data/230914_data_24s.bin';
satNo = 24;            % PRN used in the tutorial figures
dopplerFreq = -667.1;  % Hz, Example 4's value for PRN24
codePhase = 1370;      % samples, Example 4's value for PRN24
codeSamples = 2048;    % samples per 1 ms C/A code period at 2.048 MS/s
fs = 2.048e6;

% C/A code resampled to 2048 samples per period, the same way the
% tutorial does it (each chip doubled, then linear interpolation to 2048).
ca = caCode(satNo);                        % 1023 chips of +-1
y = reshape([ca; ca], 1, []);              % 2046 points, each chip twice
xp = linspace(0, numel(y)-1, codeSamples); % 2048 points spread over them
caRes = interp1(0:numel(y)-1, y, xp).';    % column vector, 2048 samples

% ---------------- Example 3: Doppler 0 Hz, no peak expected ------------
x3 = load_gps_data(datafile, 'rtlsdr', codeSamples, codeSamples);
corr3 = abs(ifft(fft(x3).*conj(fft(caRes))));

% ---------------- Example 4: Doppler -667.1 Hz, peak expected ----------
NCopies = 128;
NGPS = NCopies*codeSamples;
x4 = load_gps_data(datafile, 'rtlsdr', NGPS, NGPS);
t = (1:NGPS).'/fs;                         % same time axis as the tutorial
h = x4.*exp(-1j*2*pi*dopplerFreq*t);       % remove the Doppler shift
corr4 = abs(ifft(fft(h(1:codeSamples)).*conj(fft(caRes))));
[pk, iPk] = max(corr4);
fprintf('Example 4 correlation peak: %.1f at delay %d (tutorial Python code: 82.9 at 1373)\n', pk, iPk-1);

% decodeData(): line up the code with the data, multiply, then average
% each 1 ms block to get one complex value per C/A period.
caRep = repmat(caRes, NCopies, 1);
d = circshift(h, -codePhase).*caRep;
amp = mean(reshape(d(1:(NCopies-1)*codeSamples), codeSamples, NCopies-1), 1);

% ---------------- Plots ------------------------------------------------
figure('Position', [100 100 1300 400]);
subplot(1,3,1);
plot(0:codeSamples-1, corr3);
ylim([0 100]); xlim([0 codeSamples]);
xlabel('Delay \tau'); ylabel('Correlation');
title(sprintf('Ex. 3: PRN%02d, Doppler 0 Hz', satNo));

subplot(1,3,2);
plot(0:codeSamples-1, corr4);
ylim([0 100]); xlim([0 codeSamples]);
xlabel('Delay \tau');
title(sprintf('Ex. 4: Correlation PRN%02d, %.1f Hz', satNo, dopplerFreq));

subplot(1,3,3);
plot(0:NCopies-2, real(amp)); hold on;
plot(0:NCopies-2, imag(amp));
ylim([-0.06 0.06]);
xlabel('time / ms'); legend('I(t)', 'Q(t)');
title(sprintf('Ex. 4: Amplitude PRN%02d', satNo));

% ======================================================================
function ca = caCode(prn)
% GPS C/A (Gold) code for one PRN, 1023 chips as +-1 (row vector).
% G1 and G2 are 10-stage shift registers starting at all ones.
% G1 feedback: stages 3,10. G2 feedback: stages 2,3,6,8,9,10.
% Each PRN picks two G2 stages (the phase selector taps) to add together.
taps = [2 6; 3 7; 4 8; 5 9; 1 9; 2 10; 1 8; 2 9; 3 10; 2 3; 3 4; 5 6; ...
        6 7; 7 8; 8 9; 9 10; 1 4; 2 5; 3 6; 4 7; 5 8; 6 9; 1 3; 4 6; ...
        5 7; 6 8; 7 9; 8 10; 1 6; 2 7; 3 8; 4 9];
g1 = ones(1,10); g2 = ones(1,10);
bits = zeros(1,1023);
for k = 1:1023
    bits(k) = mod(g1(10) + g2(taps(prn,1)) + g2(taps(prn,2)), 2);
    f1 = mod(g1(3) + g1(10), 2);
    f2 = mod(sum(g2([2 3 6 8 9 10])), 2);
    g1 = [f1 g1(1:9)];
    g2 = [f2 g2(1:9)];
end
ca = 2*bits - 1;   % bit 1 -> +1, bit 0 -> -1 (same sign as the tutorial's cacodes.py)
end
