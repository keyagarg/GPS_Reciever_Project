% Synthetic check of acquisition -> tracking: 4 satellites, 20 kHz oscillator
% offset, 20 ms nav bits, noise.
clear; rng(2);
fs = 2.048e6; N = 2048; nMs = 1500;
osc  = 20e3;
sats = [ 5   1500   300.4;        % PRN, Doppler (Hz), code delay (samples)
        17  -2500  1000.2;
        24   3000   777.7;
        11   -800  1500.6 ];
Ntot = (nMs+20)*N;  t = (0:Ntot-1).'/fs;
x = zeros(Ntot, 1);
for s = 1:size(sats, 1)
    prn = sats(s,1);  fd = osc + sats(s,2);
    code = ca_code(prn);
    fc   = 1.023e6*(1 + fd/1575.42e6);                    % code rate follows the Doppler
    chip = floor(mod(t*fc - sats(s,3)*1.023e6/fs, 1023)) + 1;
    bits = sign(randn(ceil(Ntot/fs/0.02)+1, 1));
    b    = bits(floor(t/0.02) + 1);
    x    = x + 0.3 * code(chip).' .* b .* exp(1j*(2*pi*fd*t + 0.7));
end
x = x + (randn(Ntot,1) + 1j*randn(Ntot,1));

acq = gps_acquire_samples(x, fs, struct('outDir', 'acq_plots_synth', 'tag', 'synth_'));
assert(isequal(sort(acq.detected), sort(sats(:,1).')), 'Acquisition found the wrong PRNs');

tr = gps_track(x, [], acq, struct('nMs', nMs-100, 'outDir', 'track_plots_synth', 'tag', 'synth_'));
assert(numel(tr) == 4 && all([tr.locked]), 'Not all satellites locked');
for k = 1:numel(tr)
    row = sats(sats(:,1) == tr(k).prn, :);
    nd = tr(k).ch.nDone;
    assert(abs(mean(tr(k).ch.carrFreq(nd-199:nd)) - (osc + row(2))) < 5, 'Carrier error PRN %d', tr(k).prn);
    assert(tr(k).qRatio < 0.3, 'Q not near 0 for PRN %d', tr(k).prn);
end
disp('Synthetic acquisition + tracking test passed.');
