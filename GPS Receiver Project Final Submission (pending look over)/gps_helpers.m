function H = gps_helpers()
%GPS_HELPERS  All helper functions of the ECE 4710 GPS receiver, in one file.
%   H = gps_helpers() returns a struct of function handles, one per helper,
%   so the main script calls e.g. H.gps_acquire(...). Inside this file the
%   functions call each other directly by name.
%   Every plot is made here, shown on screen and saved as a PNG. For the
%   per-satellite figures (acquisition surface, tracking) only the
%   strongest satellite is shown; the others are saved only.
%
%   Sections (receiver stages, in order):
%     1. RECORD / LOAD                   record_gps_data, load_gps_data, plot_spectrum
%     2. C/A CODE                        ca_code, ca_sample, plot_ca_correlation
%     3. ACQUISITION                     acq_search, gps_acquire, gps_acquire_samples, plot_acq_metrics
%     4. TRACKING                        track_channel, gps_track
%     5. NAVIGATION DECODE               nav_parity, nav_subframe, nav_decode, nav_ephemeris, plot_nav_bits
%     6. SATELLITE POSITION AND CLOCK    sat_pos_time, plot_sat_positions
%     7. PSEUDORANGES                    gps_pseudoranges
%     8. POSITION SOLUTION               gps_ls_check, sky_summary, plot_position_map
%     9. VALIDATION                      validate_position
%     PLOT UTILITY                       save_png
%
%   Main file: gps_receiver.m

    H = struct();
    H.record_gps_data = @record_gps_data;
    H.load_gps_data = @load_gps_data;
    H.plot_spectrum = @plot_spectrum;
    H.ca_code = @ca_code;
    H.ca_sample = @ca_sample;
    H.plot_ca_correlation = @plot_ca_correlation;
    H.acq_search = @acq_search;
    H.gps_acquire = @gps_acquire;
    H.gps_acquire_samples = @gps_acquire_samples;
    H.plot_acq_metrics = @plot_acq_metrics;
    H.track_channel = @track_channel;
    H.gps_track = @gps_track;
    H.nav_parity = @nav_parity;
    H.nav_subframe = @nav_subframe;
    H.nav_decode = @nav_decode;
    H.nav_ephemeris = @nav_ephemeris;
    H.plot_nav_bits = @plot_nav_bits;
    H.sat_pos_time = @sat_pos_time;
    H.plot_sat_positions = @plot_sat_positions;
    H.gps_pseudoranges = @gps_pseudoranges;
    H.gps_ls_check = @gps_ls_check;
    H.sky_summary = @sky_summary;
    H.plot_position_map = @plot_position_map;
    H.validate_position = @validate_position;
    H.save_png = @save_png;
end


%% ==================================================================
%% 1. RECORD / LOAD
%% ==================================================================

function datafile = record_gps_data(outDir, trec, gain, phonelat, phonelon, location)
%RECORD_GPS_DATA  Record GPS L1 samples from the Pluto SDR to disk.
%   datafile = record_gps_data(outDir, trec, gain, phonelat, phonelon, location)
%   outDir    folder for the recording (created if missing)
%   trec      recording length (s)
%   gain      manual RX gain (dB)
%   phonelat, phonelon  phone GPS fix at the same spot and time (deg)
%   location  short text description of the location
%   Writes <outDir>/gps_<UTC date>_<time>.bin (interleaved int16 I,Q at
%   2.048 MS/s) and a matching _info.mat with the settings and phone fix.
%   Needs the ADALM-PLUTO support package (sdrrx).

fc=1575.42e6; % GPS L1 center frequency
fb=2.048e6; % baseband sampling rate (2048 samples per 1 ms C/A code period)
spf=2^18; % samples per frame - 128ms at 2.048 MS/s

rx = sdrrx('Pluto','RadioID','usb:0','CenterFrequency',fc,'GainSource','Manual','Gain',gain,'BasebandSampleRate',fb,'SamplesPerFrame',spf,'OutputDataType','int16');
for k=1:5, rx(); end % throw away startup frames

% capture frames back to back and write them to disk as interleaved int16 I,Q:
if ~exist(outDir,'dir'), mkdir(outDir); end
tstart=datetime('now','TimeZone','UTC'); % approximate UTC time of the first sample
datafile=fullfile(outDir,['gps_',char(tstart,'yyyyMMdd_HHmmss'),'.bin']);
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
figure('Name','Stage 1: Record / load / Live capture spectrum','NumberTitle','off');
clf;
plot((f+fc)/1e6,10*log10(psd))
xlabel('Frequency (MHz)')
ylabel('Rx PSD (dB/Hz)')
title(['Recording spectrum: ',datafile],'Interpreter','none')
end

function [x, info] = load_gps_data(datafile, format, offset, nsamp)
%LOAD_GPS_DATA  Read complex baseband samples from a Pluto GPS capture file.
%
%   x = load_gps_data(datafile, format)                 reads the whole file
%   x = load_gps_data(datafile, format, offset, nsamp)  reads a subset
%   [x, info] = load_gps_data(...)                      also returns file info
%
% Inputs
%   datafile  path to the .bin file
%   format    'pluto'  : files written by record_gps_data. Signed 16-bit
%                        little-endian, interleaved I1 Q1 I2 Q2 ...
%                        The Pluto ADC is 12 bits, so values are divided
%                        by 2048 to land in [-1, 1).
%   offset    number of complex samples to skip from the start of the
%             file (default 0). At 2.048 MS/s, 1 ms = 2048 samples.
%   nsamp     number of complex samples to read (default Inf = to the end
%             of the file). If the file ends early, fewer samples are
%             returned and info.nRead says how many.
%
% Outputs
%   x     column vector of complex double samples, I + jQ
%   info  struct with fields:
%           format, bytesPerSample, totalSamples (in the whole file),
%           offset, nRead, fs (sample rate in Hz, or NaN if unknown)
%         fs is read from the matching _info.mat file that
%         record_gps_data saves, if present.
%
% Examples
%   % 1 s starting at t = 5 s of a Pluto capture:
%   [x, info] = load_gps_data('recordings/gps_20261130_120000.bin', 'pluto', 5*2.048e6, 2.048e6);
%
% Uses only fopen/fseek/fread (no toolboxes).
% ---------------------------------------------------------------------
% How the files are laid out
%   One complex sample is stored as two numbers back to back,
%   first the in-phase part I, then the quadrature part Q:
%       I1 Q1 I2 Q2 I3 Q3 ...
%   'pluto' : 2 bytes per number -> 4 bytes per complex sample
%   Because every sample takes the same number of bytes, we can jump
%   straight to sample k by moving to byte k*bytesPerSample. That is what
%   lets us read a small piece of a large recording without loading all
%   of it.
% ---------------------------------------------------------------------

% --- Fill in defaults for the optional inputs -------------------------
if nargin < 2
    error('load_gps_data: give the file name and the format (''pluto'').');
end
if nargin < 3 || isempty(offset), offset = 0; end   % start at the first sample
if nargin < 4 || isempty(nsamp), nsamp = Inf; end   % read to the end

% --- Choose the number type for this format ---------------------------
% fread's precision string 'A=>B' means "read numbers stored as type A
% and return them as type B". We always return double so the math below
% (and in the rest of the receiver) works without integer overflow.
switch lower(format)
    case 'pluto'
        precision = 'int16=>double';   % signed 16-bit, Pluto uses -2048..2047
        bytesPerValue = 2;
    otherwise
        error('load_gps_data: unknown format ''%s'' (use ''pluto'').', format);
end
bytesPerSample = 2*bytesPerValue; % one I value + one Q value

% --- Check the subset request -----------------------------------------
% offset and nsamp count complex samples (not bytes), so they must be
% whole numbers. nsamp may be Inf, meaning "everything after offset".
if offset < 0 || offset ~= floor(offset)
    error('load_gps_data: offset must be a nonnegative whole number of samples.');
end
if nsamp < 0 || (isfinite(nsamp) && nsamp ~= floor(nsamp))
    error('load_gps_data: nsamp must be a nonnegative whole number or Inf.');
end

% --- Open the file ----------------------------------------------------
% 'ieee-le' = little-endian byte order (low byte first). The Pluto int16
% files are written that way on any PC, and saying it explicitly means
% the result does not depend on the computer reading the file.
fid = fopen(datafile, 'r', 'ieee-le');
if fid < 0
    error('load_gps_data: cannot open %s', datafile);
end
% onCleanup closes the file automatically when the function exits, even
% if an error happens part way through, so no file handles are leaked.
cleanup = onCleanup(@() fclose(fid));

% --- Find out how many samples the file holds -------------------------
% Move to the end of the file; ftell then gives the file size in bytes.
% Dividing by bytesPerSample gives the number of complex samples. floor()
% drops a half sample if the file was cut off in the middle of one.
fseek(fid, 0, 'eof');
totalSamples = floor(ftell(fid)/bytesPerSample);
if offset > totalSamples
    error('load_gps_data: offset %d is past the end of the file (%d samples).', offset, totalSamples);
end
% Never ask for more than what is left after the offset.
nToRead = min(nsamp, totalSamples - offset);

% --- Read the raw numbers ---------------------------------------------
% Jump to the first requested sample (byte position = sample index times
% bytes per sample), then read. Asking fread for a [2, N] matrix fills it
% column by column, so the interleaved stream I1 Q1 I2 Q2 ... becomes
%     raw = [ I1 I2 I3 ... ;     <- row 1: all I values
%             Q1 Q2 Q3 ... ]     <- row 2: all Q values
% which splits I and Q apart with no loop.
fseek(fid, offset*bytesPerSample, 'bof');
raw = fread(fid, [2, nToRead], precision);
nRead = size(raw, 2);   % can be less than nToRead only if the read stops early

% --- Turn the raw numbers into complex samples ------------------------
% x = I + jQ, as a column vector (.' is a plain transpose, no conjugate).
switch lower(format)
    case 'pluto'
        % The Pluto's ADC is 12 bits, so its int16 values run from
        % -2048 to 2047 and are already centered on zero. Dividing by
        % 2048 scales them to -1..+1 for the rest of the receiver.
        x = (raw(1,:).' + 1j*raw(2,:).')/2048;
        % record_gps_data saves the capture settings next to the data as
        % <name>_info.mat. If that file is there, take the sample rate
        % (variable fb) from it; otherwise report NaN (unknown).
        fs = NaN;
        [p, n] = fileparts(datafile);
        infofile = fullfile(p, [n, '_info.mat']);
        if exist(infofile, 'file')
            s = load(infofile, 'fb');
            if isfield(s, 'fb'), fs = s.fb; end
        end
end

% --- Report what was read ---------------------------------------------
info = struct('format', lower(format), 'bytesPerSample', bytesPerSample, ...
    'totalSamples', totalSamples, 'offset', offset, 'nRead', nRead, 'fs', fs);
end

function plot_spectrum(x, fs, outDir, tag)
%PLOT_SPECTRUM  Averaged spectrum of a block of samples around GPS L1.
%   plot_spectrum(x, fs, outDir, tag)   saves <outDir>/stage1_<tag>spectrum.png
%   GPS is far below the noise, so the spectrum should look like flat noise
%   shaped by the Pluto's filters.

    nfft = 4096;  nseg = floor(numel(x)/nfft);
    X = fftshift(fft(reshape(x(1:nseg*nfft), nfft, nseg)), 1);
    psd = mean(abs(X).^2, 2)/(nfft*fs);
    fax = ((-nfft/2:nfft/2-1)*fs/nfft + 1575.42e6)/1e6;
    fig = figure('Name', 'Stage 1: Record / load / Recording spectrum', 'NumberTitle', 'off');
    plot(fax, 10*log10(psd)); grid on;
    xlabel('Frequency (MHz)'); ylabel('PSD (dB/Hz)');
    title('Recording spectrum around GPS L1 (signal is below the noise floor)');
    save_png(fig, outDir, ['stage1_' tag 'spectrum.png']);
end


%% ==================================================================
%% 2. C/A CODE
%% ==================================================================

function code = ca_code(prn)
%CA_CODE  GPS C/A Gold code for PRN 1-32, built from the G1/G2 shift registers.
%   code = ca_code(prn) returns a 1x1023 row vector of +1/-1 chips
%   (bit 1 -> +1, bit 0 -> -1, same convention as cacodes.py).
%
%   G1: x^10 + x^3 + 1                       feedback from stages 3, 10
%   G2: x^10+x^9+x^8+x^6+x^3+x^2 + 1         feedback from stages 2,3,6,8,9,10
%   Both registers start as all ones. The G1 output is stage 10; the G2
%   output is the XOR of two stages (the "phase selector") that depends on PRN.
%   Chip = G1 out XOR G2 out.

    if ~isscalar(prn) || prn < 1 || prn > 32 || prn ~= round(prn)
        error('ca_code:badPRN', 'PRN must be an integer from 1 to 32.');
    end

    % G2 phase-selector stages [a b] for PRN 1..32 (IS-GPS-200)
    taps = [ 2  6;  3  7;  4  8;  5  9;  1  9;  2 10;  1  8;  2  9;
             3 10;  2  3;  3  4;  5  6;  6  7;  7  8;  8  9;  9 10;
             1  4;  2  5;  3  6;  4  7;  5  8;  6  9;  1  3;  4  6;
             5  7;  6  8;  7  9;  8 10;  1  6;  2  7;  3  8;  4  9];
    a = taps(prn, 1);
    b = taps(prn, 2);

    g1 = ones(1, 10);
    g2 = ones(1, 10);
    bits = zeros(1, 1023);

    for k = 1:1023
        bits(k) = mod(g1(10) + g2(a) + g2(b), 2);

        fb1 = mod(g1(3) + g1(10), 2);
        fb2 = mod(g2(2) + g2(3) + g2(6) + g2(8) + g2(9) + g2(10), 2);

        g1 = [fb1, g1(1:9)];      % shift toward stage 10
        g2 = [fb2, g2(1:9)];
    end

    code = 2*bits - 1;
end

function x = ca_sample(prn, fs, nSamples, codePhase)
%CA_SAMPLE  Sample the C/A code of a PRN at an arbitrary sample rate.
%   x = ca_sample(prn, fs, nSamples)
%   x = ca_sample(prn, fs, nSamples, codePhase)
%
%   prn        satellite PRN, 1-32
%   fs         sample rate in Hz (any positive value, need not be a multiple
%              of the 1.023 Mchip/s chip rate)
%   nSamples   number of samples to return (default: 1 ms = round(fs*1e-3))
%   codePhase  starting offset in chips (default 0, may be fractional or
%              negative). The code repeats every 1023 chips.
%
%   Sample n (n = 0..nSamples-1) takes the chip that is active at time n/fs:
%       chipIndex = floor(codePhase + n*fchip/fs)  mod 1023
%   Returns a 1 x nSamples row vector of +1/-1.

    fchip = 1.023e6;
    if nargin < 3 || isempty(nSamples), nSamples = round(fs*1e-3); end
    if nargin < 4 || isempty(codePhase), codePhase = 0; end
    if fs <= 0, error('ca_sample:badFs', 'fs must be positive.'); end

    code = ca_code(prn);
    n    = 0:nSamples-1;
    idx  = mod(floor(codePhase + n*fchip/fs), 1023) + 1;   % MATLAB is 1-based
    x    = code(idx);
end

function plot_ca_correlation(outDir, tag)
%PLOT_CA_CORRELATION  Autocorrelation of PRN 1 and cross-correlation PRN 1 x PRN 2.
%   plot_ca_correlation(outDir, tag)   saves <outDir>/stage2_<tag>ca_correlation.png

    c1 = ca_code(1);  c2 = ca_code(2);
    ac = real(ifft(fft(c1).*conj(fft(c1))));
    xc = real(ifft(fft(c1).*conj(fft(c2))));
    fig = figure('Name', 'Stage 2: C/A code / Auto- and cross-correlation', 'NumberTitle', 'off');
    subplot(2,1,1); plot(0:1022, ac); grid on; xlim([0 1022]);
    title('PRN 1 autocorrelation'); xlabel('Lag (chips)'); ylabel('Correlation');
    subplot(2,1,2); plot(0:1022, xc); grid on; xlim([0 1022]); ylim([-100 1023]);
    title('PRN 1 x PRN 2 cross-correlation'); xlabel('Lag (chips)'); ylabel('Correlation');
    save_png(fig, outDir, ['stage2_' tag 'ca_correlation.png']);
end


%% ==================================================================
%% 3. ACQUISITION
%% ==================================================================

function [res, surface] = acq_search(X, fs, dopplers, prns)
%ACQ_SEARCH  FFT correlation over code phase x Doppler, non-coherent sum.
%   [res, surface] = acq_search(X, fs, dopplers, prns)
%
%   X         N x nMs matrix, one 1 ms block of complex baseband per column
%   fs        sample rate (Hz); N = round(fs*1e-3)
%   dopplers  vector of Doppler bins to test (Hz)
%   prns      vector of PRNs to search
%
%   For every Doppler bin the carrier is wiped off each 1 ms block, then the
%   block is circularly correlated with the local C/A code via
%       ifft( fft(x) .* conj(fft(code)) )
%   which gives all N code phases at once. |corr|^2 of the nMs blocks are
%   summed (non-coherent integration; immune to nav-data bit flips).
%
%   surface(k,d,:) is the summed power for prns(k) at dopplers(d).
%   res(k) has: prn, doppler, codePhase (samples, 0-based), codePhaseChips,
%   peak, secondPeak, metric (= peak/secondPeak), where secondPeak is the
%   largest value in the same Doppler row more than ~1 chip from the peak.

    [N, nMs] = size(X);
    nP = numel(prns);
    nD = numel(dopplers);
    t  = (0:N-1).'/fs;

    % FFT of every local code, stored as columns
    Cf = zeros(N, nP);
    for k = 1:nP
        Cf(:, k) = conj(fft(ca_sample(prns(k), fs, N).'));
    end

    surface = zeros(nP, nD, N, 'single');
    for d = 1:nD
        wipe = exp(-2j*pi*dopplers(d)*t);
        accd = zeros(N, nP);
        for m = 1:nMs
            Xf   = fft(X(:, m) .* wipe);
            accd = accd + abs(ifft(Xf .* Cf, [], 1)).^2;   % N x nP
        end
        surface(:, d, :) = permute(single(accd), [2 3 1]);
    end

    guard = ceil(fs/1.023e6);                  % ~1 chip, in samples
    res = struct('prn', {}, 'doppler', {}, 'codePhase', {}, ...
        'codePhaseChips', {}, 'peak', {}, 'secondPeak', {}, 'metric', {});
    for k = 1:nP
        A = double(squeeze(surface(k, :, :)));      % nD x N
        if nD == 1, A = A(:).'; end
        [pk, idx] = max(A(:));
        [d, lag]  = ind2sub(size(A), idx);
        row  = A(d, :);
        row(mod((lag-1) + (-guard:guard), N) + 1) = 0;
        sp   = max(row);
        res(k).prn            = prns(k);
        res(k).doppler        = dopplers(d);
        res(k).codePhase      = lag - 1;
        res(k).codePhaseChips = (lag-1)*1.023e6/fs;
        res(k).peak           = pk;
        res(k).secondPeak     = sp;
        res(k).metric         = pk/sp;
    end
end

function out = gps_acquire(datafile, format, opts)
%GPS_ACQUIRE  Two-stage GPS acquisition on a capture file.
%   out = gps_acquire(datafile, format, opts)
%
%   Reads nNarrowMs milliseconds starting at opts.offsetMs (default 0) with
%   load_gps_data, then calls gps_acquire_samples (wide +/-50 kHz search,
%   then narrow +/-6 kHz around the measured oscillator offset).
%   opts.fs is needed only if the sample rate cannot be read from the file
%   (Pluto file without _info.mat). See gps_acquire_samples for the other
%   options. Plots go to <outDir> as acq_<file>_prnXX.png.
%
%   Run it on a few different offsetMs values if a recording gives few
%   satellites: the first 1-2 s of a Pluto capture can be unsettled.

    if nargin < 3, opts = struct(); end
    if ~isfield(opts, 'offsetMs') || isempty(opts.offsetMs), opts.offsetMs = 0; end
    if ~isfield(opts, 'nNarrowMs') || isempty(opts.nNarrowMs), opts.nNarrowMs = 20; end
    if ~isfield(opts, 'nWideMs')   || isempty(opts.nWideMs),   opts.nWideMs = 10;  end

    [~, info] = load_gps_data(datafile, format, 0, 1);
    fs = info.fs;
    if isnan(fs)
        if isfield(opts, 'fs') && ~isempty(opts.fs), fs = opts.fs;
        else, error('gps_acquire:noFs', 'Sample rate unknown: set opts.fs.'); end
    end
    N  = round(fs*1e-3);
    nMs = max(opts.nWideMs, opts.nNarrowMs);

    x = load_gps_data(datafile, format, round(opts.offsetMs*N), nMs*N);

    [~, base] = fileparts(datafile);
    opts.tag = [base '_'];
    fprintf('\n=== %s  (fs = %.3f MS/s, start %g ms) ===\n', datafile, fs/1e6, opts.offsetMs);
    out = gps_acquire_samples(x, fs, opts);
    out.datafile = datafile;
    if ~exist(out.opts.outDir, 'dir'), mkdir(out.opts.outDir); end
    save(fullfile(out.opts.outDir, ['acq_' base '.mat']), 'out');
end

function out = gps_acquire_samples(x, fs, opts)
%GPS_ACQUIRE_SAMPLES  Two-stage acquisition on a vector of complex samples.
%   out = gps_acquire_samples(x, fs, opts)
%
%   Stage 1 (wide):   +/-wideHz in wideStep steps, nWideMs blocks, all PRNs.
%                     The strongest satellite's Doppler is taken as the
%                     receiver oscillator offset (plus that satellite's own
%                     Doppler).
%   Stage 2 (narrow): +/-narrowHz around that offset in narrowStep steps,
%                     nNarrowMs blocks, all PRNs. A PRN is detected when
%                     peak/second-peak > threshold.
%
%   opts fields (all optional):
%     prns=1:32  wideHz=50e3  wideStep=500  nWideMs=10
%     narrowHz=6e3  narrowStep=250  nNarrowMs=20  threshold=2.5
%     plots=true  plotAll=false  outDir='acq_plots'  tag=''
%
%   out fields: fs, oscOffset, wide, narrow (struct arrays from acq_search),
%   detected (PRN list), plus the options used.

    if nargin < 3, opts = struct(); end
    def = struct('prns', 1:32, 'wideHz', 50e3, 'wideStep', 500, 'nWideMs', 10, ...
        'narrowHz', 6e3, 'narrowStep', 250, 'nNarrowMs', 20, 'threshold', 2.5, ...
        'plots', true, 'plotAll', false, 'outDir', 'acq_plots', 'tag', '');
    f = fieldnames(def);
    for i = 1:numel(f)
        if ~isfield(opts, f{i}) || isempty(opts.(f{i})), opts.(f{i}) = def.(f{i}); end
    end

    x = x(:);
    N = round(fs*1e-3);
    nMsAvail = floor(numel(x)/N);
    nWide   = min(opts.nWideMs,   nMsAvail);
    nNarrow = min(opts.nNarrowMs, nMsAvail);
    if nWide < 1, error('gps_acquire_samples:short', 'Need at least 1 ms of data.'); end
    Xall = reshape(x(1:nMsAvail*N), N, nMsAvail);

    % ---------------- Stage 1: wide search ----------------
    dopW = -opts.wideHz:opts.wideStep:opts.wideHz;
    resW = acq_search(Xall(:, 1:nWide), fs, dopW, opts.prns);
    [~, iBest] = max([resW.metric]);
    oscOffset  = resW(iBest).doppler;
    fprintf('Wide search (+/-%g kHz, %d ms): strongest PRN %d, metric %.1f, Doppler %+g Hz\n', ...
        opts.wideHz/1e3, nWide, resW(iBest).prn, resW(iBest).metric, oscOffset);
    if resW(iBest).metric < opts.threshold
        warning('gps_acquire_samples:weak', ...
            'No satellite passed the wide search; narrow search is centred on the best (weak) peak.');
    end

    % ---------------- Stage 2: narrow search ----------------
    dopN = oscOffset + (-opts.narrowHz:opts.narrowStep:opts.narrowHz);
    [resN, surf] = acq_search(Xall(:, 1:nNarrow), fs, dopN, opts.prns);
    detected = [resN([resN.metric] > opts.threshold).prn];

    % ---------------- Report ----------------
    fprintf('Narrow search (%+g Hz +/-%g kHz, %d ms)\n', oscOffset, opts.narrowHz/1e3, nNarrow);
    fprintf(' PRN  Doppler(Hz)  CodePhase(samp)  CodePhase(chips)  Metric  Detected\n');
    for k = 1:numel(resN)
        r = resN(k);
        fprintf(' %3d  %+10g  %15d  %16.1f  %6.2f  %d\n', r.prn, r.doppler, ...
            r.codePhase, r.codePhaseChips, r.metric, r.metric > opts.threshold);
    end
    fprintf('Detected %d satellites: %s\n', numel(detected), mat2str(detected));

    % ---------------- Acquisition-surface plots ----------------
    if opts.plots
        if ~exist(opts.outDir, 'dir'), mkdir(opts.outDir); end
        lagChips = (0:N-1)*1.023e6/fs;
        [~, kShow] = max([resN.metric]);               % strongest PRN: shown on screen
        for k = 1:numel(resN)
            if ~(resN(k).metric > opts.threshold) && ~opts.plotAll, continue; end
            S = double(squeeze(surf(k, :, :)));            % nD x N
            if k == kShow, vis = 'on'; else, vis = 'off'; end
            fig = figure('Visible', vis, 'Position', [100 100 760 520], 'NumberTitle', 'off', ...
                'Name', sprintf('Stage 3: Acquisition / PRN %d search surface', resN(k).prn));
            surface(lagChips, dopN/1e3, S, 'EdgeColor', 'none'); %#ok<*SURFCOL>
            view(3); grid on; colormap(parula);
            xlabel('Code phase (chips)'); ylabel('Doppler (kHz)'); zlabel('Correlation power');
            xlim([0 lagChips(end)]); ylim([dopN(1) dopN(end)]/1e3);
            title(sprintf('PRN %d acquisition surface (metric %.1f, %+g Hz)', ...
                resN(k).prn, resN(k).metric, resN(k).doppler));
            name = sprintf('acq_%sprn%02d.png', opts.tag, resN(k).prn);
            print(fig, fullfile(opts.outDir, name), '-dpng', '-r150');
            if k ~= kShow, close(fig); end
        end
    end

    out = struct('fs', fs, 'oscOffset', oscOffset, 'wide', resW, 'narrow', resN, ...
        'detected', detected, 'opts', opts);
end

function plot_acq_metrics(acq, outDir, tag)
%PLOT_ACQ_METRICS  Acquisition metric of every PRN against the detection threshold.
%   plot_acq_metrics(acq, outDir, tag)   acq from gps_acquire;
%   saves <outDir>/stage3_<tag>acq_metrics.png. (The acquisition surface of
%   each detected PRN is saved by gps_acquire_samples in acq_plots/.)

    fig = figure('Name', 'Stage 3: Acquisition / Detection metric per PRN', 'NumberTitle', 'off');
    bar([acq.narrow.prn], [acq.narrow.metric]); hold on;
    plot([0.5 32.5], acq.opts.threshold*[1 1], 'r--'); grid on; xlim([0.5 32.5]);
    xlabel('PRN'); ylabel('Peak / second peak');
    title(sprintf('Acquisition metric, %d detected (red: threshold)', numel(acq.detected)));
    save_png(fig, outDir, ['stage3_' tag 'acq_metrics.png']);
end


%% ==================================================================
%% 4. TRACKING
%% ==================================================================

function ch = track_channel(readfun, fs, prn, doppler0, startSample, opts)
%TRACK_CHANNEL  Track one satellite: early/prompt/late DLL + FLL->Costas PLL.
%   ch = track_channel(readfun, fs, prn, doppler0, startSample, opts)
%
%   readfun(s, n)  returns up to n complex samples starting at 0-based sample s
%   doppler0       carrier frequency from acquisition (Hz, incl. oscillator offset)
%   startSample    0-based sample where the first C/A period begins
%                  (acquisition block start + acquisition code phase)
%   opts           fields: nMs, fllMs, fllGain, pllBW, dllBW, zeta, spacing
%
%   Design after Borre et al., "A Software-Defined GPS and Galileo Receiver":
%     * 1 ms coherent integration, one update per C/A period. The block length
%       follows the code rate (ceil((1023-rem)/step) samples), so the code phase
%       remainder is carried over exactly.
%     * Early/late replicas are +/- opts.spacing chips (0.5) from the prompt.
%     * DLL: non-coherent discriminator (|E|-|L|)/(|E|+|L|), 2nd-order filter.
%     * Carrier: first opts.fllMs ms a first-order FLL pulls the frequency in
%       (atan(cross/dot) of consecutive prompts, +/-250 Hz capture range); then
%       a Costas PLL, atan(Q/I)/2pi (bit-sign insensitive), 2nd-order filter.
%
%   ch fields (one entry per ms): I, Q (prompt), E, L (magnitudes), carrFreq,
%   codeFreq, epochSample (fractional file-sample index where that C/A period
%   starts), remCode (code phase in chips at block start), nDone.

    T   = 1e-3;
    nMs = opts.nMs;
    d   = opts.spacing;

    code = ca_code(prn);
    ext  = [code(end), code, code(1)];          % padding for +/- spacing at the edges

    [tau1c, tau2c] = loop_coef(opts.pllBW, opts.zeta);
    [tau1d, tau2d] = loop_coef(opts.dllBW, opts.zeta);

    codeBasis = 1.023e6 + doppler0/1540;        % code rate implied by the carrier Doppler
    codeFreq  = codeBasis;
    carrFreq  = doppler0;
    carrBasis = doppler0;
    carrPhase = 0;
    remCode   = 0;
    pos       = startSample;
    ncoC = 0; errC_old = 0;
    ncoD = 0; errD_old = 0;
    Pprev = [];

    ch = struct('prn', prn, 'I', zeros(nMs,1), 'Q', zeros(nMs,1), ...
        'E', zeros(nMs,1), 'L', zeros(nMs,1), 'carrFreq', zeros(nMs,1), ...
        'codeFreq', zeros(nMs,1), 'epochSample', zeros(nMs,1), ...
        'remCode', zeros(nMs,1), 'nDone', 0);

    chunk = round(fs*0.5);                      % read half a second at a time
    buf = [];  bufStart = 0;

    for k = 1:nMs
        step = codeFreq/fs;                     % chips per sample
        blk  = ceil((1023 - remCode)/step);

        % ---- make sure the samples for this block are in the buffer ----
        if isempty(buf) || pos + blk > bufStart + numel(buf)
            buf = readfun(pos, max(chunk, blk));
            bufStart = pos;
            if numel(buf) < blk, break; end     % end of data
        end
        seg = buf(pos-bufStart+1 : pos-bufStart+blk);

        % ---- carrier wipe-off and E/P/L correlation ----
        n    = (0:blk-1).';
        tc   = remCode + n*step;                % code phase of each sample (chips)
        bb   = seg .* exp(-1j*(carrPhase + 2*pi*carrFreq*n/fs));
        P = sum(bb .* ext(floor(tc)     + 2).');
        E = sum(bb .* ext(floor(tc + d) + 2).');
        L = sum(bb .* ext(floor(tc - d) + 2).');

        % ---- log (values used for this block) ----
        ch.I(k) = real(P);  ch.Q(k) = imag(P);
        ch.E(k) = abs(E);   ch.L(k) = abs(L);
        ch.carrFreq(k) = carrFreq;  ch.codeFreq(k) = codeFreq;
        ch.epochSample(k) = pos - remCode/step;
        ch.remCode(k) = remCode;
        ch.nDone = k;

        % ---- advance the NCOs ----
        carrPhase = mod(carrPhase + 2*pi*carrFreq*blk/fs, 2*pi);
        remCode   = remCode + blk*step - 1023;
        pos       = pos + blk;

        % ---- DLL ----
        errD = (abs(E) - abs(L)) / (abs(E) + abs(L));
        ncoD = ncoD + (tau2d/tau1d)*(errD - errD_old) + errD*(T/tau1d);
        errD_old = errD;
        codeFreq = codeBasis + ncoD;

        % ---- carrier: FLL pull-in, then Costas PLL ----
        if k <= opts.fllMs
            if ~isempty(Pprev)
                z = P*conj(Pprev);
                ferr = atan(imag(z)/real(z))/(2*pi*T);      % Hz
                carrFreq = carrFreq + opts.fllGain*ferr;
            end
            carrBasis = carrFreq;                           % hand over to the PLL
        else
            errC = atan(imag(P)/real(P))/(2*pi);            % cycles
            ncoC = ncoC + (tau2c/tau1c)*(errC - errC_old) + errC*(T/tau1c);
            errC_old = errC;
            carrFreq = carrBasis + ncoC;
        end
        Pprev = P;
    end
end

function [tau1, tau2] = loop_coef(bw, zeta)
    wn   = bw*2*zeta/(4*zeta^2 + 1);            % natural frequency (Borre calcLoopCoef)
    tau1 = 1/wn^2;
    tau2 = 2*zeta/wn;
end

function tr = gps_track(src, format, acq, opts)
%GPS_TRACK  Track the satellites found by acquisition (E/P/L DLL + Costas PLL).
%   tr = gps_track(datafile, format, acq, opts)
%   tr = gps_track(x, [], acq, opts)         % x = vector of complex samples
%
%   acq   output of gps_acquire / gps_acquire_samples (uses acq.fs,
%         acq.detected, acq.narrow and acq.opts.offsetMs)
%   opts  (all optional) nMs=3000  fllMs=200  fllGain=0.04  pllBW=25
%         dllBW=2  zeta=0.7  spacing=0.5  settleMs=500  maxSats=Inf
%         prns=[]  (default: acq.detected, strongest first)
%         plots=true  outDir='track_plots'  tag=''
%
%   For every satellite it logs, once per ms: prompt I and Q, early/late
%   magnitudes, carrier frequency, code frequency and code-epoch position.
%   After settleMs it also estimates the navigation bit edge (ms mod 20), the
%   20 ms bits and a lock indicator (mean|Q| / mean|I|, edge consistency).
%   Writes <outDir>/track_<tag>prnXX.png and .csv, and <outDir>/track_<tag>all.mat.

    if nargin < 4, opts = struct(); end
    def = struct('nMs', 3000, 'fllMs', 200, 'fllGain', 0.04, 'pllBW', 25, ...
        'dllBW', 2, 'zeta', 0.7, 'spacing', 0.5, 'settleMs', 500, ...
        'maxSats', Inf, 'prns', [], 'plots', true, 'outDir', 'track_plots', 'tag', '');
    f = fieldnames(def);
    for i = 1:numel(f)
        if ~isfield(opts, f{i}) || (isempty(opts.(f{i})) && ~strcmp(f{i}, 'prns'))
            opts.(f{i}) = def.(f{i});
        end
    end

    fs = acq.fs;
    N  = round(fs*1e-3);
    off = 0;
    if isfield(acq, 'opts') && isfield(acq.opts, 'offsetMs') && ~isempty(acq.opts.offsetMs)
        off = round(acq.opts.offsetMs*N);
    end

    if isnumeric(src)
        x = src(:);
        readfun = @(s, n) x(s+1 : min(numel(x), s+n));
    else
        readfun = @(s, n) safe_read(src, format, s, n);
    end

    % ---- choose satellites: detected ones, strongest first ----
    prns = opts.prns;
    if isempty(prns)
        prns = acq.detected;
        m = arrayfun(@(p) acq.narrow([acq.narrow.prn] == p).metric, prns);
        [~, o] = sort(m, 'descend');
        prns = prns(o);
    end
    prns = prns(1:min(numel(prns), opts.maxSats));
    if isempty(prns), error('gps_track:none', 'No satellites to track.'); end
    if ~exist(opts.outDir, 'dir') && (opts.plots), mkdir(opts.outDir); end

    tr = struct('prn', {}, 'fs', {}, 'ch', {}, 'bitEdge', {}, 'bits', {}, ...
        'qRatio', {}, 'edgeFrac', {}, 'locked', {}, 'firstMs', {});
    for s = 1:numel(prns)
        a = acq.narrow([acq.narrow.prn] == prns(s));
        fprintf('Tracking PRN %2d: Doppler0 %+g Hz, code phase %d samples ... ', ...
            prns(s), a.doppler, a.codePhase);
        ch = track_channel(readfun, fs, prns(s), a.doppler, off + a.codePhase, opts);
        if ch.nDone <= opts.settleMs + 40
            fprintf('too little data (%d ms)\n', ch.nDone); continue;
        end
        r = analyse(ch, opts);
        fprintf('%d ms, Q/I %.2f, edge %d (%.0f%%), %d bits -> %s\n', ch.nDone, r.qRatio, ...
            r.bitEdge, 100*r.edgeFrac, numel(r.bits), ternary(r.locked, 'LOCKED', 'not locked'));
        tr(end+1) = struct('prn', prns(s), 'fs', fs, 'ch', ch, 'bitEdge', r.bitEdge, ... %#ok<AGROW>
            'bits', r.bits, 'qRatio', r.qRatio, 'edgeFrac', r.edgeFrac, 'locked', r.locked, 'firstMs', r.first);
        if opts.plots
            show = tr(end).locked && ~any([tr(1:end-1).locked]);   % first locked = strongest
            make_plots(tr(end), opts, show);
            write_csv(tr(end), opts);
        end
    end
    fprintf('Locked satellites: %s\n', mat2str([tr([tr.locked]).prn]));
    if opts.plots
        save(fullfile(opts.outDir, ['track_' opts.tag 'all.mat']), 'tr');
    end
end

% ---------------------------------------------------------------------
function x = safe_read(datafile, format, s, n)
    try
        x = load_gps_data(datafile, format, s, n);
    catch
        x = [];                                   % past the end of the file
    end
end

function r = analyse(ch, opts)
    n  = ch.nDone;
    k0 = opts.settleMs + 1;
    I  = ch.I(k0:n);  Q = ch.Q(k0:n);
    r.qRatio = mean(abs(Q))/mean(abs(I));
    sI = sign(I);
    tIdx = find(sI(2:end) ~= sI(1:end-1)) + k0 - 1;   % 1-based ms index of the last ms of a bit
    ph = mod(tIdx, 20);
    if isempty(ph)
        r.bitEdge = NaN; r.edgeFrac = 0; r.bits = []; r.first = NaN;
    else
        r.bitEdge = mode(ph);                          % bits end at ms == bitEdge (mod 20)
        r.edgeFrac = mean(ph == r.bitEdge);
        first = k0 + mod(r.bitEdge - k0 + 1, 20);      % first ms of a complete bit
        r.first = first;
        nb = floor((n - first + 1)/20);
        r.bits = sign(sum(reshape(ch.I(first:first+20*nb-1), 20, nb), 1)).';
    end
    r.locked = r.qRatio < 0.3 && r.edgeFrac >= 0.8;
end

function make_plots(t, opts, show)
    ch = t.ch;  n = ch.nDone;  k0 = opts.settleMs + 1;
    sc = mean(abs(ch.I(k0:n)));
    w  = k0 : min(n, k0 + 399);                        % 400 ms window after settling
    if show, vis = 'on'; else, vis = 'off'; end
    fig = figure('Visible', vis, 'Position', [100 100 1000 700], 'NumberTitle', 'off', ...
        'Name', sprintf('Stage 4: Tracking / PRN %d loops', t.prn));
    subplot(2,2,1);
    stairs(w, ch.I(w)/sc); hold on; plot(w, ch.Q(w)/sc); hold off;
    if ~isnan(t.bitEdge)
        e = w(mod(w, 20) == t.bitEdge) + 0.5;
        for q = e, xline(q, ':', 'Color', [.6 .6 .6]); end
    end
    legend('Prompt I', 'Prompt Q'); xlabel('Time (ms)'); ylabel('Normalised');
    title(sprintf('PRN %d prompt (dotted = bit edges)', t.prn)); ylim([-3 3]);
    subplot(2,2,2);
    plot(ch.I(k0:n)/sc, ch.Q(k0:n)/sc, '.', 'MarkerSize', 3); axis equal; grid on;
    xlabel('I'); ylabel('Q'); title(sprintf('Prompt I/Q, Q/I = %.2f', t.qRatio));
    subplot(2,2,3);
    plot((1:n)/1e3, ch.carrFreq(1:n)/1e3); grid on;
    xlabel('Time (s)'); ylabel('Carrier (kHz)'); title('Carrier frequency');
    subplot(2,2,4);
    plot((1:n)/1e3, ch.codeFreq(1:n) - 1.023e6); grid on;
    xlabel('Time (s)'); ylabel('Hz'); title('Code frequency minus 1.023 MHz');
    print(fig, fullfile(opts.outDir, sprintf('track_%sprn%02d.png', opts.tag, t.prn)), '-dpng', '-r130');
    if ~show, close(fig); end
end

function write_csv(t, opts)
    ch = t.ch;  n = ch.nDone;  N = round(t.fs*1e-3);
    fid = fopen(fullfile(opts.outDir, sprintf('track_%sprn%02d.csv', opts.tag, t.prn)), 'w');
    fprintf(fid, 'ms,I_prompt,Q_prompt,E_mag,L_mag,carrier_Hz,code_Hz,code_phase_chips,epoch_sample,epoch_sample_mod_1ms\n');
    for k = 1:n
        fprintf(fid, '%d,%.6g,%.6g,%.6g,%.6g,%.4f,%.4f,%.5f,%.3f,%.3f\n', k, ch.I(k), ch.Q(k), ...
            ch.E(k), ch.L(k), ch.carrFreq(k), ch.codeFreq(k), ch.remCode(k), ...
            ch.epochSample(k), mod(ch.epochSample(k), N));
    end
    fclose(fid);
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end


%% ==================================================================
%% 5. NAVIGATION DECODE
%% ==================================================================

function p = nav_parity(d, p29, p30)
%NAV_PARITY  GPS word parity (IS-GPS-200 Table 20-XIV).
%   p = nav_parity(d, p29, p30)  d = 24 data bits (d1..d24, 0/1),
%   p29/p30 = last two bits of the previous word. Returns D25..D30.
    L = {[1 2 3 5 6 10 11 12 13 14 17 18 20 23], ...   % D25 (uses D29*)
         [2 3 4 6 7 11 12 13 14 15 18 19 21 24], ...   % D26 (D30*)
         [1 3 4 5 7 8 12 13 14 15 16 19 20 22], ...    % D27 (D29*)
         [2 4 5 6 8 9 13 14 15 16 17 20 21 23], ...    % D28 (D30*)
         [1 3 5 6 7 9 10 14 15 16 17 18 21 22 24], ... % D29 (D30*)
         [3 5 6 8 9 10 11 13 15 19 22 23 24]};         % D30 (D29*)
    prev = [p29 p30 p29 p30 p30 p29];
    p = zeros(1, 6);
    for k = 1:6
        p(k) = mod(prev(k) + sum(d(L{k})), 2);
    end
end

function sf = nav_subframe(b)
%NAV_SUBFRAME  Parity-check and decode one 300-bit GPS subframe.
%   sf = nav_subframe(b)   b = 1x300 vector of 0/1 (preamble first, correct polarity)
%   Returns [] if the preamble or any word parity is wrong.
%   sf.tow  = time of week (s) at the START OF THE NEXT subframe (HOW count * 6)
%   sf.id   = subframe number. IDs 1-3 add the clock/ephemeris fields
%   (units: s, rad, m; angles already converted from semicircles).

    sf = [];
    b = b(:).';
    if numel(b) ~= 300, return; end
    W = zeros(10, 24);
    p29 = 0; p30 = 0;
    for w = 1:10
        D = b(30*(w-1) + (1:30));
        d = mod(D(1:24) + p30, 2);                    % undo the D30* inversion
        if any(nav_parity(d, p29, p30) ~= D(25:30)), return; end
        W(w, :) = d;
        p29 = D(29); p30 = D(30);
    end
    if ~isequal(W(1, 1:8), [1 0 0 0 1 0 1 1]), return; end

    sf.tow = gb(W(2,:), 1, 17) * 6;
    sf.id  = gb(W(2,:), 20, 3);
    if sf.id < 1 || sf.id > 5, sf = []; return; end

    switch sf.id
        case 1
            sf.wn     = gb(W(3,:), 1, 10);
            sf.health = gb(W(3,:), 17, 6);
            sf.iodc   = gb(W(3,:), 23, 2)*256 + gb(W(8,:), 1, 8);
            sf.tgd    = gb(W(7,:), 17, 8, true)  * 2^-31;
            sf.toc    = gb(W(8,:), 9, 16) * 16;
            sf.af2    = gb(W(9,:), 1, 8, true)   * 2^-55;
            sf.af1    = gb(W(9,:), 9, 16, true)  * 2^-43;
            sf.af0    = gb(W(10,:), 1, 22, true) * 2^-31;
        case 2
            sf.iode  = gb(W(3,:), 1, 8);
            sf.Crs   = gb(W(3,:), 9, 16, true) * 2^-5;
            sf.dn    = gb(W(4,:), 1, 16, true) * 2^-43 * pi;
            sf.M0    = g2(W(4,:), W(5,:), true)  * 2^-31 * pi;
            sf.Cuc   = gb(W(6,:), 1, 16, true) * 2^-29;
            sf.e     = g2(W(6,:), W(7,:), false) * 2^-33;
            sf.Cus   = gb(W(8,:), 1, 16, true) * 2^-29;
            sf.sqrtA = g2(W(8,:), W(9,:), false) * 2^-19;
            sf.toe   = gb(W(10,:), 1, 16) * 16;
        case 3
            sf.Cic  = gb(W(3,:), 1, 16, true) * 2^-29;
            sf.Om0  = g2(W(3,:), W(4,:), true) * 2^-31 * pi;
            sf.Cis  = gb(W(5,:), 1, 16, true) * 2^-29;
            sf.i0   = g2(W(5,:), W(6,:), true) * 2^-31 * pi;
            sf.Crc  = gb(W(7,:), 1, 16, true) * 2^-5;
            sf.w    = g2(W(7,:), W(8,:), true) * 2^-31 * pi;
            sf.Omd  = gb(W(9,:), 1, 24, true) * 2^-43 * pi;
            sf.iode = gb(W(10,:), 1, 8);
            sf.idot = gb(W(10,:), 9, 14, true) * 2^-43 * pi;
    end
end

function v = gb(d, a, n, signed)
% n-bit field starting at bit a (1-based) of a 24-bit word
    if nargin < 4, signed = false; end
    v = sum(d(a:a+n-1) .* 2.^(n-1:-1:0));
    if signed && d(a) == 1, v = v - 2^n; end
end

function v = g2(w1, w2, signed)
% 32-bit field: last 8 bits of word w1 (bits 17-24) followed by all 24 bits of w2
    bits = [w1(17:24), w2(1:24)];
    v = sum(bits .* 2.^(31:-1:0));
    if signed && bits(1) == 1, v = v - 2^32; end
end

function sf = nav_decode(ch, firstMs)
%NAV_DECODE  Find and decode all valid subframes in a tracked channel.
%   sf = nav_decode(ch, firstMs)   ch from track_channel, firstMs = first ms
%   of a complete navigation bit (gps_track: tr.firstMs).
%   Returns a cell array of subframe structs (see nav_subframe), each with
%     startMs : tracking ms index of the subframe's first millisecond
%     tsf     : GPS time of week (s) at that instant (= tow - 6)
%   Bits are 20 ms sums of prompt I. The Costas loop leaves a 180 degree
%   ambiguity, so each preamble candidate is tried as-is and inverted; the
%   word parities decide.

    sf = {};
    nb = floor((ch.nDone - firstMs + 1)/20);
    if nb < 300, return; end
    I = ch.I(firstMs : firstMs + 20*nb - 1);
    bits = sum(reshape(I, 20, nb), 1) > 0;            % 0/1 per navigation bit
    pre = [1 0 0 0 1 0 1 1];
    for j = 1:nb-299
        seg = bits(j:j+7);
        if isequal(seg, pre),        inv = false;
        elseif isequal(seg, 1-pre),  inv = true;
        else, continue; end
        raw = double(bits(j:j+299));
        if inv, raw = 1 - raw; end
        s = nav_subframe(raw);
        if isempty(s), continue; end
        s.startMs = firstMs + 20*(j-1);
        s.tsf     = s.tow - 6;
        sf{end+1} = s; %#ok<AGROW>
    end
end

function eph = nav_ephemeris(sf)
%NAV_EPHEMERIS  Merge subframes 1-3 into one consistent ephemeris/clock set.
%   eph = nav_ephemeris(sf)   sf = cell array from nav_decode.
%   Uses the first triple with IODC(8 LSB) == IODE(sf2) == IODE(sf3).
%   Returns [] if none is available (needs about 18-42 s of data).

    eph = [];
    ids = cellfun(@(s) s.id, sf);
    for a = find(ids == 1)
        for b = find(ids == 2)
            for c = find(ids == 3)
                s1 = sf{a}; s2 = sf{b}; s3 = sf{c};
                if mod(s1.iodc, 256) == s2.iode && s2.iode == s3.iode
                    eph = struct();
                    for s = {s1, s2, s3}
                        f = fieldnames(s{1});
                        for i = 1:numel(f), eph.(f{i}) = s{1}.(f{i}); end
                    end
                    eph.id = [];  eph.tow = []; eph.startMs = []; eph.tsf = [];
                    return;
                end
            end
        end
    end
end

function plot_nav_bits(tr, outDir, tag)
%PLOT_NAV_BITS  Navigation bits of the satellite with the most decoded subframes.
%   plot_nav_bits(tr, outDir, tag)   tr from gps_track;
%   saves <outDir>/stage5_<tag>nav_bits.png. Red dashed lines mark the
%   preambles (subframe starts), labelled with the subframe ID.

    best = 0;  nbest = 0;  sfb = {};
    for k = 1:numel(tr)
        if ~tr(k).locked, continue; end
        s = nav_decode(tr(k).ch, tr(k).firstMs);
        if numel(s) > nbest, best = k; nbest = numel(s); sfb = s; end
    end
    if best == 0, return; end
    ch = tr(best).ch;  f0 = tr(best).firstMs;
    nb = floor((ch.nDone - f0 + 1)/20);
    bitv = sum(reshape(ch.I(f0 : f0 + 20*nb - 1), 20, nb), 1);   % 20 ms sums of prompt I
    tb = (f0 + 20*(0:nb-1))/1e3;                                  % bit start times (s)
    fig = figure('Name', sprintf('Stage 5: Navigation decode / PRN %d nav bits', tr(best).prn), 'NumberTitle', 'off', 'Position', [100 100 1100 600]);
    subplot(2,1,1);
    stairs(tb, bitv/max(abs(bitv)), 'b'); hold on; grid on;
    for i = 1:numel(sfb)
        ts = sfb{i}.startMs/1e3;
        plot([ts ts], [-1.3 1.3], 'r--');
        text(ts, -1.2, sprintf(' SF%d', sfb{i}.id), 'Color', 'r');
    end
    ylim([-1.3 1.3]); xlim([tb(1) tb(end)]);
    xlabel('Time in tracking (s)'); ylabel('Bit value (normalized)');
    title(sprintf('PRN %d: 50 bit/s navigation data, %d subframes decoded', tr(best).prn, nbest));
    % zoom on the first subframe: preamble 10001011 then the TLM word
    subplot(2,1,2);
    i0 = round((sfb{1}.startMs - f0)/20) + 1;
    w = max(1, i0 - 10) : min(nb, i0 + 60);
    stairs(tb(w), bitv(w)/max(abs(bitv)), 'b', 'LineWidth', 1.5); hold on; grid on;
    pre = tb(i0) + [0 8*0.02];
    patch([pre(1) pre(2) pre(2) pre(1)], [-1.3 -1.3 1.3 1.3], 'y', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    ylim([-1.3 1.3]); xlim([tb(w(1)) tb(w(end))]);
    xlabel('Time in tracking (s)'); ylabel('Bit value (normalized)');
    title(sprintf('Start of subframe %d (yellow: 8-bit preamble 10001011, may be inverted)', sfb{1}.id));
    save_png(fig, outDir, ['stage5_' tag 'nav_bits.png']);
end


%% ==================================================================
%% 6. SATELLITE POSITION AND CLOCK
%% ==================================================================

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

function plot_sat_positions(out, outDir, tag)
%PLOT_SAT_POSITIONS  Satellites (ECEF, at transmit time) and the receiver in 3-D.
%   plot_sat_positions(out, outDir, tag)   out from gps_pseudoranges;
%   saves <outDir>/stage6_<tag>sat_positions.png. Black lines are each
%   satellite's path over the processed epochs, red dots the first epoch.

    fig = figure('Name', 'Stage 6: Satellite position / 3-D ECEF view', 'NumberTitle', 'off');
    [ex, ey, ez] = sphere(40);  Re = 6371;                       % Earth, km
    surf(Re*ex, Re*ey, Re*ez, 'FaceColor', [0.6 0.8 1], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on; axis equal; grid on;
    for j = 1:numel(out.prns)
        trk = reshape(out.S0(:, j, :), [], 3)/1e3;                % this satellite over all epochs
        plot3(trk(:,1), trk(:,2), trk(:,3), 'k-', 'LineWidth', 1.5);
        plot3(trk(1,1), trk(1,2), trk(1,3), 'ro', 'MarkerFaceColor', 'r');
        text(trk(1,1), trk(1,2), trk(1,3), sprintf('  PRN %d', out.prns(j)));
    end
    ok = ~any(isnan(out.fix), 2);
    if any(ok)
        rx = mean(out.fix(ok, 1:3), 1)/1e3;                       % mean receiver fix
        plot3(rx(1), rx(2), rx(3), 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y');
        plot3([0 rx(1)*1.5], [0 rx(2)*1.5], [0 rx(3)*1.5], 'y-', 'LineWidth', 1);   % local vertical
    end
    xlabel('x (km)'); ylabel('y (km)'); zlabel('z (km)');
    title('Satellite positions at transmit time (ECEF) and receiver (star)');
    view(3);
    save_png(fig, outDir, ['stage6_' tag 'sat_positions.png']);
end


%% ==================================================================
%% 7. PSEUDORANGES
%% ==================================================================

function out = gps_pseudoranges(tr, opts)
%GPS_PSEUDORANGES  Pseudoranges at common receive instants from tracking results.
%   out = gps_pseudoranges(tr, opts)
%
%   tr    output of gps_track (needs ch, firstMs, fs, locked). Track long
%         enough for a full ephemeris: at least ~45 s (opts.nMs = 60000 in gps_track).
%   opts  (all optional)
%     epochStepSec = 1       spacing of the common receive instants (s)
%     startOffset  = 0.068802  assumed travel time (s) of the nearest satellite
%     continuousClock = false  false: re-reference every epoch (nearest
%                            satellite = startOffset); true: reference once
%                            and let the receiver clock drift
%     skipMs = 500           ignore the first ms (loop pull-in)
%     rxPos  = []            optional known receiver ECEF [x y z] for a check
%     plots = true  outDir = 'pr_plots'  tag = ''
%
%   Method (tutorial: 'Reference and transmission times', 'Code phase
%   interpolation', 'Error sources and corrections'):
%   1. Nav bits are sliced from the prompt I (20 ms), subframes are found by
%      preamble + parity. The HOW gives the TOW of the NEXT subframe, so a
%      subframe starts at tow-6 s; that fixes the SV time of tracking ms
%      startMs. Every later ms adds 1 ms:  tsv(k) = tsf + (k-startMs)*1 ms.
%   2. Code phase: tracking logs, for every ms, the fractional sample at which
%      the C/A period starts (epochSample). For a common receive sample the
%      SV time is linearly interpolated between neighbouring epochs, so the
%      sub-ms code phase (and the actual code Doppler) is included.
%   3. Satellite clock: ttx = tsv - dtsv, dtsv = af0 + af1 dt + af2 dt^2 + dtr - TGD,
%      relativistic dtr = -2 sqrt(mu) e sqrtA sin(E)/c^2.
%   4. One common receive time per epoch: trx = max(ttx) + startOffset.
%      P = c (trx - ttx). The receiver clock bias is common to all satellites.
%   5. Earth rotation: the satellite position (ECEF at ttx) is rotated by
%      omega_e * P/c about z into the ECEF frame at reception.
%   6. Check: gps_ls_check fits position + clock bias to all pseudoranges.
%
%   out fields: prns, sample (common receive samples), ttx, tsv, dtsv, trx,
%   P (nE x nS, m), S0 (nE x nS x 3, at ttx), S (rotated), fix, fixRes, llh,
%   inRange, eph.

    if nargin < 2, opts = struct(); end
    def = struct('epochStepSec', 1, 'startOffset', 0.068802, 'continuousClock', false, ...
        'skipMs', 500, 'rxPos', [], 'plots', true, 'outDir', 'pr_plots', 'tag', '');
    f = fieldnames(def);
    for i = 1:numel(f)
        if ~isfield(opts, f{i}), opts.(f{i}) = def.(f{i}); end
    end
    c  = 299792458;
    we = 7.2921151467e-5;

    % ---------- 1. navigation data and ephemeris per satellite ----------
    keep = false(1, numel(tr));
    EPH  = cell(1, numel(tr));  TSV = cell(1, numel(tr));
    for k = 1:numel(tr)
        t = tr(k);
        if ~t.locked || isnan(t.firstMs)
            fprintf('PRN %2d: not locked, skipped\n', t.prn); continue;
        end
        sf = nav_decode(t.ch, t.firstMs);
        eph = nav_ephemeris(sf);
        if isempty(eph)
            fprintf('PRN %2d: %d subframes decoded, no complete ephemeris (track longer), skipped\n', ...
                t.prn, numel(sf));
            continue;
        end
        if eph.health ~= 0
            fprintf('PRN %2d: marked unhealthy (0x%02X), skipped\n', t.prn, eph.health); continue;
        end
        % SV time of every tracked ms, from the first decoded subframe
        tsv0 = sf{1}.tsf + ((1:t.ch.nDone).' - sf{1}.startMs)*1e-3;
        % consistency of the ms count with later subframes
        for q = 2:numel(sf)
            dtq = sf{q}.tsf - (sf{1}.tsf + (sf{q}.startMs - sf{1}.startMs)*1e-3);
            if abs(dtq) > 0.5e-3
                warning('gps_pseudoranges:slip', 'PRN %d: subframe timing inconsistent by %.1f ms (lock slip?)', t.prn, dtq*1e3);
                break;
            end
        end
        EPH{k} = eph;  TSV{k} = tsv0;  keep(k) = true;
        fprintf('PRN %2d: %d subframes, ephemeris IODE %d, toe %d s\n', t.prn, numel(sf), eph.iode, eph.toe);
    end
    idx = find(keep);
    if numel(idx) < 1, error('gps_pseudoranges:none', 'No satellite has a complete ephemeris.'); end
    nS = numel(idx);
    prns = [tr(idx).prn];

    % ---------- 2. common receive samples ----------
    fs = tr(idx(1)).fs;
    sLo = -Inf; sHi = Inf;
    for j = 1:nS
        ch = tr(idx(j)).ch;
        sLo = max(sLo, ch.epochSample(min(opts.skipMs + 1, ch.nDone)));
        sHi = min(sHi, ch.epochSample(ch.nDone));
    end
    step = opts.epochStepSec*fs;
    nE = floor((sHi - sLo)/step) + 1;
    if nE < 1, error('gps_pseudoranges:span', 'Tracked spans of the satellites do not overlap.'); end
    sRef = sLo + (0:nE-1).'*step;

    % ---------- 3. transmit times, satellite positions, clock terms ----------
    tsvE = zeros(nE, nS);  dts = zeros(nE, nS);  ttx = zeros(nE, nS);  S0 = zeros(nE, nS, 3);
    for j = 1:nS
        ch  = tr(idx(j)).ch;  n = ch.nDone;
        tsvE(:, j) = interp1(ch.epochSample(1:n), TSV{idx(j)}, sRef, 'linear');   % code-phase interpolation
        [x, y, z, d] = sat_pos_time(EPH{idx(j)}, tsvE(:, j));
        S0(:, j, :) = [x, y, z];
        dts(:, j)   = d;
        ttx(:, j)   = tsvE(:, j) - d;
    end

    % ---------- 4. common receive time and pseudoranges ----------
    if opts.continuousClock
        trx0 = max(ttx(1, :)) + opts.startOffset;
        trx  = trx0 + (sRef - sRef(1))/fs;
    else
        trx  = max(ttx, [], 2) + opts.startOffset;
    end
    P = c*(trx - ttx);

    % ---------- 5. Earth-rotation correction ----------
    th = we*P/c;
    S = zeros(nE, nS, 3);
    S(:,:,1) =  S0(:,:,1).*cos(th) + S0(:,:,2).*sin(th);
    S(:,:,2) = -S0(:,:,1).*sin(th) + S0(:,:,2).*cos(th);
    S(:,:,3) =  S0(:,:,3);

    inRange = P >= 20000e3 & P <= 26000e3;

    % ---------- 6. consistency check: position/clock fit ----------
    fix = nan(nE, 4);  fixRes = nan(nE, nS);  llh = nan(nE, 3);
    if nS >= 4
        for e = 1:nE
            [fix(e,:), fixRes(e,:), llh(e,:)] = gps_ls_check(reshape(S0(e,:,:), nS, 3), P(e,:).', []);
        end
    end

    % ---------- report ----------
    fprintf('\nPseudoranges at %d epochs (step %g s), %d satellites\n', nE, opts.epochStepSec, nS);
    fprintf(' PRN   min(km)   mean(km)   max(km)   sat clock(us)  in 20000-26000 km\n');
    for j = 1:nS
        fprintf(' %3d  %9.1f  %9.1f  %9.1f  %12.2f   %d\n', prns(j), min(P(:,j))/1e3, mean(P(:,j))/1e3, ...
            max(P(:,j))/1e3, mean(dts(:,j))*1e6, all(inRange(:,j)));
    end
    fprintf('All pseudoranges inside 20000-26000 km: %d\n', all(inRange(:)));
    if nS >= 4
        fprintf('LS fit: mean lat/lon/h = %.5f deg, %.5f deg, %.0f m (std %.0f m horizontal-ish)\n', ...
            mean(llh(:,1)), mean(llh(:,2)), mean(llh(:,3)), std(llh(:,3)));
        if nS > 4
            fprintf('LS residual RMS = %.1f m (consistency of the pseudoranges between satellites)\n', ...
                sqrt(mean(fixRes(:).^2)));
        else
            fprintf('Exactly 4 satellites: residuals are zero by construction, add a 5th to test consistency.\n');
        end
        if ~isempty(opts.rxPos)
            err = vecnorm(fix(:,1:3) - opts.rxPos(:).', 2, 2);
            fprintf('Distance to the known receiver position: mean %.1f m\n', mean(err));
        end
    end

    out = struct('prns', prns, 'fs', fs, 'sample', sRef, 'tsv', tsvE, 'dtsv', dts, 'ttx', ttx, ...
        'trx', trx, 'P', P, 'S0', S0, 'S', S, 'fix', fix, 'fixRes', fixRes, 'llh', llh, ...
        'inRange', inRange, 'eph', {EPH(idx)});

    % ---------- plots and CSV ----------
    if opts.plots
        if ~exist(opts.outDir, 'dir'), mkdir(opts.outDir); end
        tt = (sRef - sRef(1))/fs;
        fig = figure('Name', 'Stage 7: Pseudoranges / Ranges and LS residuals', 'NumberTitle', 'off', 'Position', [100 100 900 600]);
        subplot(2,1,1);
        plot(tt, P/1e3, '.-'); grid on; yline(20000, 'k:'); yline(26000, 'k:');
        xlabel('Time (s)'); ylabel('Pseudorange (km)'); title('Pseudoranges at common receive times');
        legend(arrayfun(@(p) sprintf('PRN %d', p), prns, 'UniformOutput', false), 'Location', 'eastoutside');
        subplot(2,1,2);
        if nS >= 4
            plot(tt, fixRes, '.-'); grid on;
            xlabel('Time (s)'); ylabel('LS residual (m)'); title('Consistency: residual of position/clock fit');
        end
        print(fig, fullfile(opts.outDir, ['pseudoranges_' opts.tag 'plot.png']), '-dpng', '-r130');

        fid = fopen(fullfile(opts.outDir, ['pseudoranges_' opts.tag 'data.csv']), 'w');
        fprintf(fid, 'epoch,sample,trx_s');
        for j = 1:nS, fprintf(fid, ',P%d_m,dtsv%d_s,tsv%d_s', prns(j), prns(j), prns(j)); end
        fprintf(fid, '\n');
        for e = 1:nE
            fprintf(fid, '%d,%.3f,%.9f', e, sRef(e), trx(e));
            for j = 1:nS, fprintf(fid, ',%.3f,%.12g,%.9f', P(e,j), dts(e,j), tsvE(e,j)); end
            fprintf(fid, '\n');
        end
        fclose(fid);
        save(fullfile(opts.outDir, ['pseudoranges_' opts.tag 'out.mat']), 'out');
    end
end


%% ==================================================================
%% 8. POSITION SOLUTION
%% ==================================================================

function [x, res, llh] = gps_ls_check(S0, P, x0)
%GPS_LS_CHECK  Least-squares position/clock fix used to check pseudoranges.
%   [x, res, llh] = gps_ls_check(S0, P, x0)
%   S0 : nS x 3 satellite ECEF positions at their TRANSMIT times (m)
%   P  : nS x 1 pseudoranges (m)
%   x0 : optional start [x y z b] (default zeros)
%   x  : [x y z b], b = receiver clock bias in metres
%   res: pseudorange residuals (m); llh = [lat lon h] in deg, deg, m.
%   Each iteration rotates every satellite about the z axis by the Earth
%   rotation during its own signal travel time (range/c).

    we = 7.2921151467e-5;  c = 299792458;
    if nargin < 3 || isempty(x0), x0 = zeros(1, 4); end
    x = x0(:).';
    P = P(:);
    nS = size(S0, 1);
    for it = 1:20
        r0 = sqrt(sum((S0 - x(1:3)).^2, 2));
        th = we*r0/c;
        S  = [S0(:,1).*cos(th) + S0(:,2).*sin(th), -S0(:,1).*sin(th) + S0(:,2).*cos(th), S0(:,3)];
        d  = S - x(1:3);
        rg = sqrt(sum(d.^2, 2));
        H  = [-d./rg, ones(nS, 1)];
        dx = H \ (P - (rg + x(4)));
        x  = x + dx.';
        if norm(dx) < 1e-4, break; end
    end
    r0 = sqrt(sum((S0 - x(1:3)).^2, 2));  th = we*r0/c;
    S  = [S0(:,1).*cos(th) + S0(:,2).*sin(th), -S0(:,1).*sin(th) + S0(:,2).*cos(th), S0(:,3)];
    res = P - (sqrt(sum((S - x(1:3)).^2, 2)) + x(4));
    llh = ecef2llh(x(1:3));
end

function llh = ecef2llh(p)
    a = 6378137.0;  f = 1/298.257223563;  e2 = f*(2 - f);
    lon = atan2(p(2), p(1));
    rho = hypot(p(1), p(2));
    lat = atan2(p(3), rho*(1 - e2));
    for k = 1:8
        N = a/sqrt(1 - e2*sin(lat)^2);
        h = rho/cos(lat) - N;
        lat = atan2(p(3), rho*(1 - e2*N/(N + h)));
    end
    N = a/sqrt(1 - e2*sin(lat)^2);
    h = rho/cos(lat) - N;
    llh = [lat*180/pi, lon*180/pi, h];
end

function sky = sky_summary(out, recxyz)
%SKY_SUMMARY  Elevation/azimuth of each satellite and the dilution of precision.
%   sky = sky_summary(out, recxyz)
%   out     result of gps_pseudoranges (uses out.S, satellite ECEF at reception)
%   recxyz  1x3 receiver ECEF position (m), e.g. mean of out.fix(:,1:3)
%   Prints one line per satellite and the GDOP/PDOP/HDOP/VDOP at the middle
%   epoch. sky fields: prns, el, az (deg), gdop, pdop, hdop, vdop.

    e = ceil(size(out.S, 1)/2);                      % middle epoch
    S = reshape(out.S(e, :, :), [], 3);
    p = sqrt(recxyz(1)^2 + recxyz(2)^2);
    lon = atan2(recxyz(2), recxyz(1));
    lat = atan2(recxyz(3), p*(1 - 0.00669437999014));   % geodetic latitude (good to ~0.01 deg)
    R = [-sin(lon) cos(lon) 0; -sin(lat)*cos(lon) -sin(lat)*sin(lon) cos(lat); cos(lat)*cos(lon) cos(lat)*sin(lon) sin(lat)];
    d = S - recxyz(:).';
    enu = (R*d.').';
    rng = sqrt(sum(d.^2, 2));
    el = asind(enu(:,3)./rng);
    az = mod(atan2d(enu(:,1), enu(:,2)), 360);
    fprintf(' PRN  elevation(deg)  azimuth(deg)\n');
    for j = 1:numel(out.prns)
        fprintf(' %3d  %14.1f  %12.1f\n', out.prns(j), el(j), az(j));
    end
    H = [-enu./rng, ones(numel(out.prns), 1)];         % geometry matrix in local ENU
    Q = inv(H.'*H);
    gdop = sqrt(trace(Q));  pdop = sqrt(sum(diag(Q(1:3,1:3))));
    hdop = sqrt(Q(1,1) + Q(2,2));  vdop = sqrt(Q(3,3));
    fprintf('Dilution of precision: GDOP %.1f, PDOP %.1f, HDOP %.1f, VDOP %.1f\n', gdop, pdop, hdop, vdop);
    sky = struct('prns', out.prns, 'el', el.', 'az', az.', 'gdop', gdop, 'pdop', pdop, 'hdop', hdop, 'vdop', vdop);
end

function plot_position_map(out, phonelat, phonelon, outDir, tag)
%PLOT_POSITION_MAP  Map of every receiver fix, the mean fix and (if given) the phone fix.
%   plot_position_map(out, phonelat, phonelon, outDir, tag)
%   out      result of gps_pseudoranges (uses out.llh and out.fix)
%   phonelat, phonelon  phone fix (deg), or NaN to leave it off the map
%   Saves <outDir>/stage8_<tag>position_map.png. Uses geoplot on a satellite
%   basemap; without geographic axes or internet a plain lat/lon plot is drawn.

    ok = ~any(isnan(out.fix), 2);
    if ~any(ok), return; end
    lat = out.llh(ok, 1);  lon = out.llh(ok, 2);
    latm = mean(lat);  lonm = mean(lon);
    hasPhone = ~isnan(phonelat) && ~isnan(phonelon);
    fig = figure('Name', 'Stage 8: Position solution / Map of fixes', 'NumberTitle', 'off', ...
        'Position', [100 100 800 650]);
    ttl = sprintf('Receiver: %.6f N, %.6f E (mean of %d fixes)', latm, lonm, sum(ok));
    try
        gx = geoaxes(fig);
        geoplot(gx, lat, lon, 'b.', 'MarkerSize', 10); hold(gx, 'on');
        geoplot(gx, latm, lonm, 'rs', 'MarkerSize', 12, 'LineWidth', 2);
        if hasPhone
            geoplot(gx, phonelat, phonelon, 'kp', 'MarkerSize', 16, 'MarkerFaceColor', 'y');
            legend(gx, 'Single fixes', 'Mean fix', 'Phone fix');
        else
            legend(gx, 'Single fixes', 'Mean fix');
        end
        geobasemap(gx, 'satellite');
        title(gx, ttl);
    catch
        % no geographic axes (or no basemap): plain lat/lon plot
        clf(fig);
        plot(lon, lat, 'b.', 'MarkerSize', 10); hold on;
        plot(lonm, latm, 'rs', 'MarkerSize', 12, 'LineWidth', 2);
        if hasPhone
            plot(phonelon, phonelat, 'kp', 'MarkerSize', 16, 'MarkerFaceColor', 'y');
            legend('Single fixes', 'Mean fix', 'Phone fix');
        else
            legend('Single fixes', 'Mean fix');
        end
        grid on; xlabel('Longitude (deg)'); ylabel('Latitude (deg)');
        daspect([1 cosd(latm) 1]);                    % equal metres in both directions
        title({ttl, '(no basemap available)'});
    end
    save_png(fig, outDir, ['stage8_' tag 'position_map.png']);
end


%% ==================================================================
%% 9. VALIDATION
%% ==================================================================

function val = validate_position(out, phonelat, phonelon)
%VALIDATE_POSITION  Compare the receiver's position fixes with the phone's GPS fix.
%   val = validate_position(out, phonelat, phonelon)
%   out       result of gps_pseudoranges (out.fix is [x y z clockbias] per
%             epoch, ECEF in m)
%   phonelat, phonelon  phone fix (deg)
%   Prints the mean receiver position, the distance to the phone fix and
%   PASS/FAIL (100 m). The map figure is made by plot_position_map.
%   val fields: reclat, reclon, rech, enu (mean offset E/N/U, m), dist (m),
%   enuAll (offset of every fix), pass.

% WGS84 ellipsoid:
a=6378137; % semi-major axis (m)
f=1/298.257223563; % flattening
e2=f*(2-f); % first eccentricity squared
N=@(lat) a./sqrt(1-e2*sind(lat).^2); % prime vertical radius of curvature
lla2ecef=@(lat,lon,h) [(N(lat)+h).*cosd(lat).*cosd(lon), (N(lat)+h).*cosd(lat).*sind(lon), (N(lat)*(1-e2)+h).*sind(lat)];

recpos=out.fix(:,1:3);
recpos=recpos(~any(isnan(recpos),2),:); % drop epochs without a fix
if isempty(recpos)
    error('No position fixes in the results (fewer than 4 satellites?).');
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
enuAll=(R*(recpos-phonepos).').'; % every single fix
disp(['Satellites used: PRN ',num2str(out.prns)]);
disp(['Receiver: ',num2str(reclat,'%.6f'),' N, ',num2str(reclon,'%.6f'),' E, ',num2str(rech,'%.0f'),' m (mean of ',num2str(size(recpos,1)),' fixes)']);
disp(['Phone:    ',num2str(phonelat,'%.6f'),' N, ',num2str(phonelon,'%.6f'),' E']);
disp(['Distance to phone fix: ',num2str(dist,'%.1f'),' m (',num2str(enu(1),'%.1f'),' m east, ',num2str(enu(2),'%.1f'),' m north)']);
disp(['Scatter of single fixes (1 sigma): ',num2str(std(enuAll(:,1)),'%.1f'),' m east, ',num2str(std(enuAll(:,2)),'%.1f'),' m north']);
pass=dist<100;
if pass
    disp('PASS: within 100 m of the phone fix.');
else
    disp('FAIL: more than 100 m from the phone fix.');
end
val=struct('reclat',reclat,'reclon',reclon,'rech',rech,'enu',enu,'dist',dist,'enuAll',enuAll,'pass',pass);
end


%% ==================================================================
%% PLOT UTILITY
%% ==================================================================

function save_png(fig, outDir, name)
%SAVE_PNG  Save a figure as <outDir>/<name> (PNG, 130 dpi); makes outDir if needed.
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    print(fig, fullfile(outDir, name), '-dpng', '-r130');
end