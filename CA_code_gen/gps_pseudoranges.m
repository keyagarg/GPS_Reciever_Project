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
        fig = figure('Visible', 'off', 'Position', [100 100 900 600]);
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
        close(fig);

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
