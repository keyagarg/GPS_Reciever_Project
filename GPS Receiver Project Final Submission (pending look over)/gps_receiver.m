%GPS_RECEIVER  ECE 4710 GPS receiver: guided main script.
%
%   Run this file. It asks whether to
%     [1] record a new data set with the Pluto SDR and then process it, or
%     [2] process a recording that already exists (asks for the file).
%   It then runs every stage of the receiver, printing a summary and
%   showing the main figure after each one:
%     1 Record / load      2 C/A code          3 Acquisition
%     4 Tracking           5 Navigation decode 6 Satellite position & clock
%     7 Pseudoranges       8 Position solution 9 Validation vs. phone fix
%   All helper functions, including every plot, are in gps_helpers.m
%   (same folder). Every figure is saved as a PNG in <recording>_results/
%   next to the recording (stageN_*.png there, plus acq_plots/,
%   track_plots/ and pr_plots/ for the per-satellite figures).

clear; close all; clc;
H = gps_helpers();                       % struct of helper function handles

% ------------------------- receiver settings -------------------------
acqOpts = struct('offsetMs', 2000);      % skip the first 2 s (radio settling)
trkOpts = struct('nMs', 60000, 'fllMs', 200, 'pllBW', 25, 'dllBW', 2, ...
                 'spacing', 0.5, 'settleMs', 500);   % 60 s: enough for subframes 1-3
prOpts  = struct('epochStepSec', 1, 'startOffset', 0.068802);
defaults = struct('trec', 180, 'gain', 50, 'fs', 2.048e6);

fprintf('==============================================================\n');
fprintf('  ECE 4710 GPS receiver (ADALM-Pluto, GPS L1 C/A)\n');
fprintf('==============================================================\n');
fprintf('  [1] Full suite: record with the Pluto SDR, then process\n');
fprintf('  [2] Processing only: use an existing recording (.bin)\n');
choice = ask_number('Choose 1 or 2', 2);

phonelat = NaN; phonelon = NaN;
%% ================= Stage 1: record / load =================
banner(1, 'Record / load data');
if choice == 1
    trec = ask_number(sprintf('Recording length in s (needs > %d s)', ceil((acqOpts.offsetMs + trkOpts.nMs)/1e3) + 1), defaults.trec);
    gain = ask_number('Pluto RX gain in dB', defaults.gain);
    phonelat = ask_number('Phone GPS latitude at this spot (deg, blank to skip validation)', NaN);
    phonelon = ask_number('Phone GPS longitude at this spot (deg, blank to skip validation)', NaN);
    location = input('Short description of the location (optional): ', 's');
    recDir = fullfile(pwd, 'recordings');
    fprintf('Connect antenna -> bias tee -> Pluto, put the antenna outside with a clear sky view.\n');
    input('Press Enter to start recording... ', 's');
    datafile = H.record_gps_data(recDir, trec, gain, phonelat, phonelon, location);
else
    datafile = '';
    while isempty(datafile) || ~exist(datafile, 'file')
        if ~isempty(datafile), fprintf('Not found: %s\n', datafile); end
        datafile = strtrim(input('Path to the recording (.bin): ', 's'));
        datafile = strrep(strrep(datafile, '"', ''), '''', '');   % drop quotes from copy/paste
    end
end

[~, info] = H.load_gps_data(datafile, 'pluto', 0, 1);
[ddir, base] = fileparts(datafile);
if isempty(ddir), ddir = pwd; end
infofile = fullfile(ddir, [base '_info.mat']);
rec = struct();
if exist(infofile, 'file')
    rec = load(infofile);
else
    fprintf('No %s_info.mat next to the recording.\n', base);
end
% Sample rate: ask if the info file did not give one
if isnan(info.fs)
    info.fs = ask_number('Sample rate in Hz (blank = 2.048e6)', defaults.fs);
end
% Phone fix: use the info file, otherwise ask now (both modes)
if isnan(phonelat) && isfield(rec, 'phonelat') && ~isnan(rec.phonelat)
    phonelat = rec.phonelat; phonelon = rec.phonelon;
end
if isnan(phonelat) || isnan(phonelon)
    phonelat = ask_number('Phone GPS latitude (deg, blank to skip validation)', NaN);
    if ~isnan(phonelat)
        phonelon = ask_number('Phone GPS longitude (deg)', NaN);
    end
end
acqOpts.fs = info.fs;
durS = info.totalSamples/info.fs;
fprintf('File:          %s\n', datafile);
fprintf('Sample rate:   %.3f MS/s, int16 I/Q\n', info.fs/1e6);
fprintf('Length:        %.1f s (%d samples, %.0f MB)\n', durS, info.totalSamples, info.totalSamples*4/1e6);
if isfield(rec, 'tstart'),   fprintf('Recorded:      %s UTC\n', char(rec.tstart)); end
if isfield(rec, 'location') && ~isempty(rec.location), fprintf('Location:      %s\n', rec.location); end
if isfield(rec, 'gain'),     fprintf('RX gain:       %g dB\n', rec.gain); end
if isfield(rec, 'ndropped'), fprintf('Dropped frames: %d of %d\n', rec.ndropped, rec.nframes); end
if isfield(rec, 'peak'),     fprintf('Peak amplitude: %d of 2048 full scale\n', rec.peak); end
if ~isnan(phonelat),         fprintf('Phone fix:     %.6f N, %.6f E\n', phonelat, phonelon); end

% where the results go; tracking cannot run past the end of the file
outDir = fullfile(ddir, [base '_results']);
if ~exist(outDir, 'dir'), mkdir(outDir); end
tag = [base '_'];
acqOpts.outDir = fullfile(outDir, 'acq_plots');
trkOpts.outDir = fullfile(outDir, 'track_plots');
prOpts.outDir  = fullfile(outDir, 'pr_plots');
trkOpts.tag = tag;  prOpts.tag = tag;
maxMs = floor(durS*1e3 - acqOpts.offsetMs - 50);
if trkOpts.nMs > maxMs
    trkOpts.nMs = maxMs;
    fprintf('Recording is short: tracking %.1f s per satellite.\n', maxMs/1e3);
end
if trkOpts.nMs < 45000
    warning('Less than 45 s of tracking: some satellites may not give a full ephemeris (subframes 1-3).');
end

x1 = H.load_gps_data(datafile, 'pluto', round(acqOpts.offsetMs*1e-3*info.fs), round(0.1*info.fs));
fprintf('Signal level (100 ms after %g s): RMS %.4f, peak %.4f (full scale 1)\n', ...
    acqOpts.offsetMs/1e3, sqrt(mean(abs(x1).^2)), max(abs([real(x1); imag(x1)])));
H.plot_spectrum(x1, info.fs, outDir, tag);
fprintf('Results folder: %s\n', outDir);

%% ================= Stage 2: C/A code =================
banner(2, 'C/A code generation');
octal = zeros(1, 32);
for prn = 1:32
    c = H.ca_code(prn);
    b = (c(1:10) > 0);                               % +1 -> bit 1
    octal(prn) = str2double(dec2base(sum(b.*2.^(9:-1:0)), 8));
end
fprintf('Generated C/A codes for PRN 1-32 (1023 chips each, 1.023 Mchip/s).\n');
fprintf('First 10 chips in octal (check against IS-GPS-200 Table 3-Ia):\n');
fprintf('  PRN %2d: %04d   PRN %2d: %04d   PRN %2d: %04d   PRN %2d: %04d\n', [1:4; octal(1:4)], [5:8; octal(5:8)]);
c1 = H.ca_code(1);  c2 = H.ca_code(2);
ac = real(ifft(fft(c1).*conj(fft(c1))));
xc = real(ifft(fft(c1).*conj(fft(c2))));
fprintf('PRN 1 autocorrelation peak %d, largest side lobe %d; largest PRN 1 x PRN 2 value %d\n', ...
    round(ac(1)), round(max(abs(ac(2:end)))), round(max(abs(xc))));
H.plot_ca_correlation(outDir, tag);

%% ================= Stage 3: acquisition =================
banner(3, 'Acquisition (FFT search over code phase and Doppler)');
acq = H.gps_acquire(datafile, 'pluto', acqOpts);
fprintf('\nReceiver oscillator offset (from the strongest satellite): %+g Hz\n', acq.oscOffset);
fprintf('Detected %d satellites: %s\n', numel(acq.detected), mat2str(acq.detected));
if isempty(acq.detected), error('No satellites detected: check the antenna, bias tee and sky view.'); end
H.plot_acq_metrics(acq, outDir, tag);

%% ================= Stage 4: tracking =================
banner(4, 'Tracking (DLL + FLL/Costas PLL, 1 ms)');
fprintf('Tracking %d satellites for %.0f s each (this takes a while)...\n', numel(acq.detected), trkOpts.nMs/1e3);
tr = H.gps_track(datafile, 'pluto', acq, trkOpts);
fprintf('\n PRN  locked  Q/I    bit-edge agreement  nav bits\n');
for k = 1:numel(tr)
    fprintf(' %3d  %6d  %.2f  %17.0f%%  %8d\n', tr(k).prn, tr(k).locked, tr(k).qRatio, 100*tr(k).edgeFrac, numel(tr(k).bits));
end
locked = [tr([tr.locked]).prn];
fprintf('Locked: %d of %d satellites %s\n', numel(locked), numel(tr), mat2str(locked));
if numel(locked) < 4, warning('Fewer than 4 locked satellites: no position fix is possible.'); end
%% ================= Stage 5: navigation decode =================
banner(5, 'Navigation message decode (preamble, parity, subframes 1-3)');
fprintf(' PRN  subframes  IDs seen         first TOW(s)  ephemeris  sqrtA(m^0.5)  e        toe(s)  health\n');
for k = 1:numel(tr)
    if ~tr(k).locked, continue; end
    sf = H.nav_decode(tr(k).ch, tr(k).firstMs);
    eph = [];
    if ~isempty(sf), eph = H.nav_ephemeris(sf); end
    if isempty(sf)
        fprintf(' %3d  %9d\n', tr(k).prn, 0); continue;
    end
    ids = cellfun(@(s) s.id, sf);
    if isempty(eph)
        fprintf(' %3d  %9d  %-15s  %12d  missing\n', tr(k).prn, numel(sf), mat2str(ids), sf{1}.tsf);
    else
        fprintf(' %3d  %9d  %-15s  %12d  ok         %11.3f  %.5f  %6d  %d\n', tr(k).prn, numel(sf), ...
            mat2str(ids), sf{1}.tsf, eph.sqrtA, eph.e, eph.toe, eph.health);
    end
end

H.plot_nav_bits(tr, outDir, tag);

%% ================= Stages 6-7: satellite positions and pseudoranges =================
banner(6, 'Satellite position and clock correction  +  Stage 7: pseudoranges');
out = H.gps_pseudoranges(tr, prOpts);
fprintf('\nSatellite positions at the first epoch (ECEF, transmit time):\n');
fprintf(' PRN     x(km)      y(km)      z(km)   radius(km)  clock corr(us)\n');
for j = 1:numel(out.prns)
    s = reshape(out.S0(1, j, :), 1, 3);
    fprintf(' %3d  %9.1f  %9.1f  %9.1f  %10.1f  %13.2f\n', out.prns(j), s/1e3, norm(s)/1e3, out.dtsv(1, j)*1e6);
end
H.plot_sat_positions(out, outDir, tag);

%% ================= Stage 8: position =================
banner(8, 'Position solution (least squares, x/y/z + clock bias)');
ok = ~any(isnan(out.fix), 2);
if ~any(ok), error('No position fix: fewer than 4 satellites with ephemeris.'); end
fprintf('%d fixes from %d satellites (PRN %s)\n', sum(ok), numel(out.prns), num2str(out.prns));
fprintf('Mean position: %.6f deg N, %.6f deg E, %.0f m ellipsoid height\n', mean(out.llh(ok, :), 1));
fprintf('Spread of single fixes: %.1f m north, %.1f m east, %.1f m height (1 sigma)\n', ...
    std(out.llh(ok,1))*111320, std(out.llh(ok,2))*111320*cosd(mean(out.llh(ok,1))), std(out.llh(ok,3)));
fprintf('Receiver clock bias (first fix): %.3f ms\n', out.fix(find(ok, 1), 4)/299792458*1e3);
if numel(out.prns) > 4
    fprintf('LS residual RMS: %.1f m\n', sqrt(mean(out.fixRes(ok, :).^2, 'all')));
end
fprintf('\nSky view from the mean position:\n');
sky = H.sky_summary(out, mean(out.fix(ok, 1:3), 1));
H.plot_position_map(out, phonelat, phonelon, outDir, tag);

%% ================= Stage 9: validation =================
banner(9, 'Validation against the phone GPS fix');
val = [];
if isnan(phonelat) || isnan(phonelon)
    fprintf('No phone fix: validation skipped.\n');
else
    val = H.validate_position(out, phonelat, phonelon);
end

save(fullfile(outDir, [base '_receiver_results.mat']), 'acq', 'out', 'sky', 'val', 'info');
pngs = [dir(fullfile(outDir, '*.png')); dir(fullfile(outDir, '*', '*.png'))];
fprintf('\nDone. %d figures (PNG), CSV files and results are in %s\n', numel(pngs), outDir);
for k = 1:numel(pngs)
    fprintf('  %s\n', strrep(fullfile(pngs(k).folder, pngs(k).name), [outDir filesep], ''));
end

%% ------------------------- small UI helpers -------------------------
function banner(n, name)
    fprintf('\n--------------------------------------------------------------\n');
    fprintf(' Stage %d: %s\n', n, name);
    fprintf('--------------------------------------------------------------\n');
end

function v = ask_number(prompt, default)
    % Blank answer -> default. Repeats until a number is typed.
    while true
        if isnan(default), s = input([prompt ': '], 's');
        else, s = input(sprintf('%s [%g]: ', prompt, default), 's'); end
        s = strtrim(s);
        if isempty(s), v = default; return; end
        v = str2double(s);
        if ~isnan(v), return; end
        fprintf('Please type a number.\n');
    end
end