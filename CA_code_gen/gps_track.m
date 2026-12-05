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
            make_plots(tr(end), opts);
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

function make_plots(t, opts)
    ch = t.ch;  n = ch.nDone;  k0 = opts.settleMs + 1;
    sc = mean(abs(ch.I(k0:n)));
    w  = k0 : min(n, k0 + 399);                        % 400 ms window after settling
    fig = figure('Visible', 'off', 'Position', [100 100 1000 700]);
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
    close(fig);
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
