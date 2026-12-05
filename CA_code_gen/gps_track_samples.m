function track = gps_track_samples(x, fs, acquisition, opts)
%GPS_TRACK_SAMPLES  Track one GPS satellite from an acquisition result.
%   track = gps_track_samples(x, fs, acquisition)
%   x must start at the same sample offset used for acquisition.
%   acquisition is one element from gps_acquire_samples(...).narrow.
%
%   Each 1 ms epoch uses early/prompt/late code correlations with 0.5-chip
%   spacing, a DLL, a Costas PLL, and a short FLL-assisted pull-in. The
%   output logs prompt I/Q, code delay, and carrier Doppler for every epoch.

    if nargin < 3
        error('gps_track_samples:args', 'Provide samples, sample rate, and an acquisition result.');
    end
    if nargin < 4 || isempty(opts), opts = struct(); end
    if ~isstruct(opts) || ~isscalar(opts)
        error('gps_track_samples:badOptions', 'opts must be a scalar struct.');
    end
    defaults = struct('dllSpacingChips', 0.5, 'dllGain', 0.05, ...
        'pllBandwidthHz', 15, 'fllGain', 0.2, 'fllDurationMs', 20);
    names = fieldnames(defaults);
    for k = 1:numel(names)
        name = names{k};
        if ~isfield(opts, name) || isempty(opts.(name))
            opts.(name) = defaults.(name);
        end
    end

    if ~isnumeric(x) || ~isvector(x)
        error('gps_track_samples:badSamples', 'x must be a numeric sample vector.');
    end
    if ~isnumeric(fs) || ~isreal(fs) || ~isscalar(fs) || isnan(fs) || isinf(fs) || fs <= 0
        error('gps_track_samples:badSampleRate', 'fs must be a finite positive scalar.');
    end
    required = {'prn', 'doppler', 'codePhaseChips'};
    if ~isstruct(acquisition) || ~isscalar(acquisition) || ...
            ~all(isfield(acquisition, required))
        error('gps_track_samples:badAcquisition', ...
            'acquisition must contain prn, doppler, and codePhaseChips.');
    end
    prn = acquisition.prn;
    carrierFreq = acquisition.doppler;
    codeDelay = acquisition.codePhaseChips;
    if ~isnumeric(prn) || ~isreal(prn) || ~isscalar(prn) || isnan(prn) || isinf(prn) || ...
            prn ~= round(prn) || prn < 1 || prn > 32
        error('gps_track_samples:badPRN', 'acquisition.prn must be an integer from 1 to 32.');
    end
    if ~isnumeric(carrierFreq) || ~isreal(carrierFreq) || ~isscalar(carrierFreq) || isnan(carrierFreq) || ...
            isinf(carrierFreq) || ~isnumeric(codeDelay) || ~isscalar(codeDelay) || ...
            ~isreal(codeDelay) || isnan(codeDelay) || isinf(codeDelay)
        error('gps_track_samples:badAcquisition', ...
            'Acquisition Doppler and code phase must be finite scalars.');
    end
    if ~isnumeric(opts.dllSpacingChips) || ~isreal(opts.dllSpacingChips) || ...
            ~isscalar(opts.dllSpacingChips) || ...
            isnan(opts.dllSpacingChips) || ...
            isinf(opts.dllSpacingChips) || opts.dllSpacingChips <= 0 || ...
            ~isnumeric(opts.dllGain) || ~isreal(opts.dllGain) || ~isscalar(opts.dllGain) || ...
            isnan(opts.dllGain) || isinf(opts.dllGain) || ...
            opts.dllGain <= 0 || ...
            ~isnumeric(opts.pllBandwidthHz) || ~isreal(opts.pllBandwidthHz) || ...
            ~isscalar(opts.pllBandwidthHz) || ...
            isnan(opts.pllBandwidthHz) || ...
            isinf(opts.pllBandwidthHz) || opts.pllBandwidthHz <= 0 || ...
            ~isnumeric(opts.fllGain) || ~isreal(opts.fllGain) || ~isscalar(opts.fllGain) || ...
            isnan(opts.fllGain) || isinf(opts.fllGain) || ...
            opts.fllGain < 0 || ...
            ~isnumeric(opts.fllDurationMs) || ~isreal(opts.fllDurationMs) || ...
            ~isscalar(opts.fllDurationMs) || ...
            isnan(opts.fllDurationMs) || ...
            isinf(opts.fllDurationMs) || opts.fllDurationMs < 0
        error('gps_track_samples:badOptions', 'Loop options must be finite, valid scalars.');
    end

    x = double(x(:));
    samplesPerMs = round(fs * 1e-3);
    if samplesPerMs < 1
        error('gps_track_samples:badSampleRate', 'fs must provide at least one sample per ms.');
    end
    nEpochs = floor(numel(x) / samplesPerMs);
    if nEpochs < 1
        error('gps_track_samples:short', 'Need at least 1 ms of input samples.');
    end
    x = x(1:nEpochs*samplesPerMs);

    integrationTime = samplesPerMs / fs;
    sampleTime = (0:samplesPerMs-1).' / fs;
    codeRate = 1.023e6;
    localCode = ca_code(prn);
    codeDelay = mod(codeDelay, 1023);
    carrierPhase = 0;
    previousPrompt = [];

    zeta = sqrt(0.5);
    naturalFreq = opts.pllBandwidthHz / 0.53;
    pllAlpha = 2*zeta*naturalFreq*integrationTime;
    pllBeta = (naturalFreq*integrationTime)^2;

    prompt = complex(zeros(nEpochs, 1));
    early = complex(zeros(nEpochs, 1));
    late = complex(zeros(nEpochs, 1));
    codePhaseLog = zeros(nEpochs, 1);
    dopplerLog = zeros(nEpochs, 1);
    dllErrorLog = zeros(nEpochs, 1);
    pllErrorLog = zeros(nEpochs, 1);
    fllErrorLog = zeros(nEpochs, 1);

    for epoch = 1:nEpochs
        sampleChipPhase = mod(-codeDelay + (0:samplesPerMs-1)*codeRate/fs, 1023);
        promptCode = localCode(floor(sampleChipPhase) + 1).';
        earlyCode = localCode(mod(floor(sampleChipPhase + opts.dllSpacingChips), 1023) + 1).';
        lateCode = localCode(mod(floor(sampleChipPhase - opts.dllSpacingChips), 1023) + 1).';

        carrier = exp(-1j*(carrierPhase + 2*pi*carrierFreq*sampleTime));
        block = x((epoch-1)*samplesPerMs + (1:samplesPerMs));
        wiped = block .* carrier;
        early(epoch) = sum(wiped .* earlyCode);
        prompt(epoch) = sum(wiped .* promptCode);
        late(epoch) = sum(wiped .* lateCode);

        dllDenominator = abs(early(epoch)) + abs(late(epoch));
        if dllDenominator > eps
            dllError = (abs(early(epoch)) - abs(late(epoch))) / dllDenominator;
        else
            dllError = 0;
        end
        costasSign = 1;
        if real(prompt(epoch)) < 0, costasSign = -1; end
        pllError = atan2(imag(prompt(epoch))*costasSign, abs(real(prompt(epoch))));
        fllError = 0;
        if ~isempty(previousPrompt) && abs(prompt(epoch)) > eps && abs(previousPrompt) > eps
            fllError = angle((prompt(epoch)*conj(previousPrompt))^2) / ...
                (4*pi*integrationTime);
        end

        codePhaseLog(epoch) = codeDelay;
        dopplerLog(epoch) = carrierFreq;
        dllErrorLog(epoch) = dllError;
        pllErrorLog(epoch) = pllError;
        fllErrorLog(epoch) = fllError;

        if epoch <= opts.fllDurationMs
            carrierFreq = carrierFreq + opts.fllGain*fllError;
        end
        carrierFreq = carrierFreq + pllBeta*pllError/(2*pi*integrationTime);
        carrierPhase = mod(carrierPhase + 2*pi*carrierFreq*integrationTime + ...
            pllAlpha*pllError, 2*pi);
        codeDelay = mod(codeDelay - opts.dllGain*dllError, 1023);
        previousPrompt = prompt(epoch);
    end

    track = struct('prn', prn, 'fs', fs, 'integrationMs', 1, ...
        'timeMs', (0:nEpochs-1).', 'early', early, 'prompt', prompt, 'late', late, ...
        'promptI', real(prompt), 'promptQ', imag(prompt), ...
        'codePhaseChips', codePhaseLog, 'dopplerHz', dopplerLog, ...
        'dllError', dllErrorLog, 'pllError', pllErrorLog, 'fllErrorHz', fllErrorLog);
end
