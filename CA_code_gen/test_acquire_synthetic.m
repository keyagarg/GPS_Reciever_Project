% Synthetic check: 3 satellites + a 20 kHz oscillator offset + noise.
clear; rng(1);
fs = 2.048e6; N = 2048; nMs = 20;
osc  = 20e3;                      % receiver oscillator offset
sats = [ 5   1500   300;          % PRN, Doppler (Hz), delay (samples)
        17  -2500  1000;
        24   3000   777 ];
t = (0:nMs*N-1).'/fs;
x = zeros(nMs*N, 1);
for s = 1:size(sats, 1)
    c    = circshift(ca_sample(sats(s,1), fs, N), sats(s,3));
    bits = repelem(sign(randn(1, ceil(nMs/20))), 20);  bits = bits(1:nMs);
    sig  = repmat(c, 1, nMs) .* repelem(bits, N);
    x    = x + 0.2*sig.' .* exp(2j*pi*(osc + sats(s,2))*t);
end
x = x + (randn(size(x)) + 1j*randn(size(x)));

out = gps_acquire_samples(x, fs, struct('outDir', 'acq_plots_synth', 'tag', 'synth_'));

assert(isequal(sort(out.detected), sats(:,1).'), 'Wrong PRNs detected');
for s = 1:size(sats, 1)
    r = out.narrow(find([out.narrow.prn] == sats(s,1)));
    assert(abs(r.doppler - (osc + sats(s,2))) <= 250, 'Doppler error PRN %d', sats(s,1));
    assert(r.codePhase == sats(s,3), 'Code-phase error PRN %d', sats(s,1));
end
disp('Synthetic acquisition test passed.');
