function results = gps_acquire(datafile, format, offsetMs, nMs, dopplerMax, dopplerStep, fs)
%GPS_ACQUIRE  Search a GPS capture for PRN 1-32 using the generated C/A codes.
%   results = gps_acquire(datafile, format)
%   results = gps_acquire(datafile, format, offsetMs, nMs, dopplerMax, dopplerStep, fs)
%
%   datafile     capture file (read with load_gps_data)
%   format       'rtlsdr' or 'pluto' (see load_gps_data)
%   offsetMs     ms to skip at the start of the file       (default 0)
%   nMs          ms of data to use, non-coherently summed  (default 10)
%   dopplerMax   search range +/- Hz                       (default 5000)
%   dopplerStep  Doppler bin size in Hz                    (default 500)
%   fs           sample rate in Hz. Only needed if load_gps_data cannot
%                determine it (e.g. a Pluto file with no _info.mat).
%
%   For every PRN and Doppler bin, each 1 ms block is wiped of the Doppler
%   carrier, then correlated with the locally generated C/A code (ca_sample)
%   using FFTs (circular correlation = all code phases at once). |corr|^2 is
%   summed over the blocks. The strongest PRN/Doppler/code-phase peak is
%   compared with the strongest peak more than 1 chip away from it; a ratio
%   above 2.5 is declared "detected".
%
%   results(prn) fields: prn, doppler (Hz), codePhase (samples),
%   codePhaseChips, metric (peak ratio), peak, detected.

    if nargin < 3 || isempty(offsetMs),    offsetMs = 0;    end
    if nargin < 4 || isempty(nMs),         nMs = 10;        end
    if nargin < 5 || isempty(dopplerMax),  dopplerMax = 5000; end
    if nargin < 6 || isempty(dopplerStep), dopplerStep = 500; end
    if nargin < 7, fs = []; end

    % --- 1) Read a first piece to learn fs, then read the real block ------
    [~, info] = load_gps_data(datafile, format, 0, 1);
    if ~isnan(info.fs), fs = info.fs; end
    if isempty(fs) || isnan(fs)
        error('gps_acquire:noFs', 'Sample rate unknown: pass fs as the 7th argument.');
    end
    N = round(fs*1e-3);                          % samples in 1 ms (2048 at 2.048 MS/s)
    [x, info] = load_gps_data(datafile, format, round(offsetMs*N), nMs*N);
    nMs = floor(info.nRead/N);
    if nMs < 1, error('gps_acquire:short', 'Not enough data (need at least 1 ms).'); end
    x = reshape(x(1:nMs*N), N, nMs);             % one column per millisecond

    % --- 2) Local C/A codes, sampled at fs, in the frequency domain --------
    prns = 1:32;
    Cf = zeros(N, numel(prns));
    for k = 1:numel(prns)
        Cf(:, k) = conj(fft(ca_sample(prns(k), fs, N).'));
    end

    % --- 3) Search: Doppler bin x PRN x code phase -------------------------
    dopplers = -dopplerMax:dopplerStep:dopplerMax;
    t = (0:N-1).'/fs;
    acc = zeros(numel(prns), numel(dopplers), N);
    for d = 1:numel(dopplers)
        wipe = exp(-2j*pi*dopplers(d)*t);
        for m = 1:nMs
            Xf = fft(x(:, m).*wipe);
            for k = 1:numel(prns)
                c = ifft(Xf .* Cf(:, k));
                acc(k, d, :) = squeeze(acc(k, d, :)) + abs(c).^2;
            end
        end
    end

    % --- 4) Pick the best Doppler / code phase and score each PRN ----------
    guard = max(2, round(fs/1.023e6));           % ~1 chip in samples
    results = struct('prn', {}, 'doppler', {}, 'codePhase', {}, ...
        'codePhaseChips', {}, 'metric', {}, 'peak', {}, 'detected', {});
    for k = 1:numel(prns)
        A = squeeze(acc(k, :, :));               % dopplers x lags
        [pk, idx] = max(A(:));
        [d, lag] = ind2sub(size(A), idx);
        row = A(d, :);
        excl = mod((lag-1) + (-guard:guard), N) + 1;   % wrap around
        row(excl) = 0;
        metric = pk/max(row);
        results(k).prn            = prns(k);
        results(k).doppler        = dopplers(d);
        results(k).codePhase      = lag-1;
        results(k).codePhaseChips = (lag-1)*1.023e6/fs;
        results(k).metric         = metric;
        results(k).peak           = pk;
        results(k).detected       = metric > 2.5;
    end

    % --- 5) Report ----------------------------------------------------------
    fprintf('Acquisition: %d ms at %.3f MS/s, Doppler +/-%d Hz\n', nMs, fs/1e6, dopplerMax);
    fprintf(' PRN  Doppler(Hz)  CodePhase(samp)  Metric  Detected\n');
    for k = 1:numel(results)
        r = results(k);
        fprintf(' %3d  %10d  %15d  %6.2f  %d\n', r.prn, r.doppler, r.codePhase, r.metric, r.detected);
    end

    figure;
    bar([results.prn], [results.metric]); hold on;
    yline(2.5, 'r--');
    xlabel('PRN'); ylabel('Peak ratio'); title('GPS acquisition metric');
end
