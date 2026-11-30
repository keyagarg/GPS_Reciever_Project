function x = ca_sample(prn, fs, nSamples, codePhase)
%CA_SAMPLE  Sample the C/A code of a PRN at an arbitrary sample rate.
%   x = ca_sample(prn, fs, nSamples)
%   x = ca_sample(prn, fs, nSamples, codePhase)
%
%   prn        satellite PRN, 1-32
%   fs         sample rate in Hz (any positive value, need not be a multiple
%              of the 1.023 Mchip/s chip rate)
%   nSamples   number of samples to return (default: 1 ms = round(fs*1e-3))
%   codePhase  starting offset in chips (default 0, may be fractional or
%              negative). The code repeats every 1023 chips.
%
%   Sample n (n = 0..nSamples-1) takes the chip that is active at time n/fs:
%       chipIndex = floor(codePhase + n*fchip/fs)  mod 1023
%   Returns a 1 x nSamples row vector of +1/-1.

    fchip = 1.023e6;
    if nargin < 3 || isempty(nSamples), nSamples = round(fs*1e-3); end
    if nargin < 4 || isempty(codePhase), codePhase = 0; end
    if fs <= 0, error('ca_sample:badFs', 'fs must be positive.'); end

    code = ca_code(prn);
    n    = 0:nSamples-1;
    idx  = mod(floor(codePhase + n*fchip/fs), 1023) + 1;   % MATLAB is 1-based
    x    = code(idx);
end
