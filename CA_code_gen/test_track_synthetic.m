function test_track_synthetic()
%TEST_TRACK_SYNTHETIC  Check DLL and Costas tracking from acquisition estimates.
    fs = 2.048e6;
    samplesPerMs = round(fs*1e-3);
    nMs = 200;
    prn = 17;
    trueDoppler = 1800;
    trueCodeDelay = 230.3;
    initialCarrierPhase = 0.8;
    time = (0:nMs*samplesPerMs-1).' / fs;
    navBits = 2*mod(floor((0:nMs-1)/20), 2) - 1;
    code = ca_sample(prn, fs, numel(time), -trueCodeDelay).';
    data = repelem(navBits(:), samplesPerMs);
    signal = code .* data .* exp(1j*(2*pi*trueDoppler*time + initialCarrierPhase));
    rng(9);
    signal = signal + 0.3/sqrt(2) * ...
        (randn(size(signal)) + 1j*randn(size(signal)));

    acquisition = struct('prn', prn, 'doppler', trueDoppler - 50, ...
        'codePhaseChips', trueCodeDelay + 0.2);
    track = gps_track_samples(signal, fs, acquisition);

    tail = 101:nMs;
    promptI = reshape(track.promptI(tail), 20, []);
    bitMeans = mean(promptI, 1);
    expectedBits = navBits(tail(1:20:end));
    agreement = sign(bitMeans) .* expectedBits;
    meanQtoI = mean(abs(track.promptQ(tail))) / mean(abs(track.promptI(tail)));

    assert(all(agreement == agreement(1)), 'Prompt I does not follow the 20 ms nav bits.');
    assert(all(abs(bitMeans) > 0.8*mean(abs(track.promptI(tail)))), ...
        'Prompt I is not cleanly resolved into nav bits.');
    assert(meanQtoI < 0.15, 'Prompt Q remains too large relative to prompt I.');
    assert(abs(track.dopplerHz(end) - trueDoppler) < 5, ...
        'Carrier loop did not converge to the signal Doppler.');
    assert(abs(mod(track.codePhaseChips(end) - trueCodeDelay + 511.5, 1023) - 511.5) < 0.5, ...
        'Code loop did not remain within half a chip of the signal delay.');

    fprintf('Synthetic tracking test passed: PRN %d, final Doppler %.2f Hz, Q/I %.3f\n', ...
        prn, track.dopplerHz(end), meanQtoI);
end
