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
