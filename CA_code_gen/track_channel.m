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
