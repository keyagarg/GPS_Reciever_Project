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
        for k = 1:numel(resN)
            if ~(resN(k).metric > opts.threshold) && ~opts.plotAll, continue; end
            S = double(squeeze(surf(k, :, :)));            % nD x N
            fig = figure('Visible', 'off', 'Position', [100 100 760 520]);
            surface(lagChips, dopN/1e3, S, 'EdgeColor', 'none'); %#ok<*SURFCOL>
            view(3); grid on; colormap(parula);
            xlabel('Code phase (chips)'); ylabel('Doppler (kHz)'); zlabel('Correlation power');
            xlim([0 lagChips(end)]); ylim([dopN(1) dopN(end)]/1e3);
            title(sprintf('PRN %d acquisition surface (metric %.1f, %+g Hz)', ...
                resN(k).prn, resN(k).metric, resN(k).doppler));
            name = sprintf('acq_%sprn%02d.png', opts.tag, resN(k).prn);
            print(fig, fullfile(opts.outDir, name), '-dpng', '-r150');
            close(fig);
        end
    end

    out = struct('fs', fs, 'oscOffset', oscOffset, 'wide', resW, 'narrow', resN, ...
        'detected', detected, 'opts', opts);
end
