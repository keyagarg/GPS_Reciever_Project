function [x, info] = load_gps_data(datafile, format, offset, nsamp)
% READGPSDATA  Read complex baseband samples from a GPS capture file.
%
%   x = readGPSData(datafile, format)                 reads the whole file
%   x = readGPSData(datafile, format, offset, nsamp)  reads a subset
%   [x, info] = readGPSData(...)                      also returns file info
%
% Inputs
%   datafile  path to the .bin file
%   format    'rtlsdr' : tutorial RTL-SDR file (230914_data_24s.bin).
%                        Unsigned 8-bit, interleaved I1 Q1 I2 Q2 ...
%                        Each value v is scaled as v/127.5 - 1, so the
%                        samples land in [-1, 1] (same as readData() in
%                        the Python tutorial, E04_Demodulation).
%             'pluto'  : files written by gps_main.m. Signed 16-bit
%                        little-endian, interleaved I1 Q1 I2 Q2 ...
%                        The Pluto ADC is 12 bits, so values are divided
%                        by 2048 to land in [-1, 1).
%   offset    number of complex samples to skip from the start of the
%             file (default 0). At 2.048 MS/s, 1 ms = 2048 samples.
%   nsamp     number of complex samples to read (default Inf = to the end
%             of the file). If the file ends early, fewer samples are
%             returned and info.nRead says how many.
%
% Outputs
%   x     column vector of complex double samples, I + jQ
%   info  struct with fields:
%           format, bytesPerSample, totalSamples (in the whole file),
%           offset, nRead, fs (sample rate in Hz, or NaN if unknown)
%         fs is 2.048e6 for 'rtlsdr'. For 'pluto' it is read from the
%         matching _info.mat file that gps_main.m saves, if present.
%
% Examples
%   % first 10 ms of the tutorial file:
%   x = readGPSData('230914_data_24s.bin', 'rtlsdr', 0, 10*2048);
%   % 1 s starting at t = 5 s of a Pluto capture:
%   [x, info] = readGPSData('recordings/gps_20261130_120000.bin', 'pluto', 5*2.048e6, 2.048e6);
%
% Uses only fopen/fseek/fread (no toolboxes).
% ---------------------------------------------------------------------
% How the files are laid out
%   Both formats store one complex sample as two numbers back to back,
%   first the in-phase part I, then the quadrature part Q:
%       I1 Q1 I2 Q2 I3 Q3 ...
%   The only difference is how big each number is:
%       'rtlsdr' : 1 byte per number  -> 2 bytes per complex sample
%       'pluto'  : 2 bytes per number -> 4 bytes per complex sample
%   Because every sample takes the same number of bytes, we can jump
%   straight to sample k by moving to byte k*bytesPerSample. That is what
%   lets us read a small piece of the 100 MB tutorial file without
%   loading all of it.
% ---------------------------------------------------------------------

% --- Fill in defaults for the optional inputs -------------------------
if nargin < 2
    error('readGPSData: give the file name and the format (''rtlsdr'' or ''pluto'').');
end
if nargin < 3 || isempty(offset), offset = 0; end   % start at the first sample
if nargin < 4 || isempty(nsamp), nsamp = Inf; end   % read to the end

% --- Choose the number type for this format ---------------------------
% fread's precision string 'A=>B' means "read numbers stored as type A
% and return them as type B". We always return double so the math below
% (and in the rest of the receiver) works without integer overflow.
switch lower(format)
    case 'rtlsdr'
        precision = 'uint8=>double';   % unsigned bytes, 0..255
        bytesPerValue = 1;
    case 'pluto'
        precision = 'int16=>double';   % signed 16-bit, Pluto uses -2048..2047
        bytesPerValue = 2;
    otherwise
        error('readGPSData: unknown format ''%s'' (use ''rtlsdr'' or ''pluto'').', format);
end
bytesPerSample = 2*bytesPerValue; % one I value + one Q value

% --- Check the subset request -----------------------------------------
% offset and nsamp count complex samples (not bytes), so they must be
% whole numbers. nsamp may be Inf, meaning "everything after offset".
if offset < 0 || offset ~= floor(offset)
    error('readGPSData: offset must be a nonnegative whole number of samples.');
end
if nsamp < 0 || (isfinite(nsamp) && nsamp ~= floor(nsamp))
    error('readGPSData: nsamp must be a nonnegative whole number or Inf.');
end

% --- Open the file ----------------------------------------------------
% 'ieee-le' = little-endian byte order (low byte first). The Pluto int16
% files are written that way on any PC, and saying it explicitly means
% the result does not depend on the computer reading the file.
fid = fopen(datafile, 'r', 'ieee-le');
if fid < 0
    error('readGPSData: cannot open %s', datafile);
end
% onCleanup closes the file automatically when the function exits, even
% if an error happens part way through, so no file handles are leaked.
cleanup = onCleanup(@() fclose(fid));

% --- Find out how many samples the file holds -------------------------
% Move to the end of the file; ftell then gives the file size in bytes.
% Dividing by bytesPerSample gives the number of complex samples. floor()
% drops a half sample if the file was cut off in the middle of one.
fseek(fid, 0, 'eof');
totalSamples = floor(ftell(fid)/bytesPerSample);
if offset > totalSamples
    error('readGPSData: offset %d is past the end of the file (%d samples).', offset, totalSamples);
end
% Never ask for more than what is left after the offset.
nToRead = min(nsamp, totalSamples - offset);

% --- Read the raw numbers ---------------------------------------------
% Jump to the first requested sample (byte position = sample index times
% bytes per sample), then read. Asking fread for a [2, N] matrix fills it
% column by column, so the interleaved stream I1 Q1 I2 Q2 ... becomes
%     raw = [ I1 I2 I3 ... ;     <- row 1: all I values
%             Q1 Q2 Q3 ... ]     <- row 2: all Q values
% which splits I and Q apart with no loop.
fseek(fid, offset*bytesPerSample, 'bof');
raw = fread(fid, [2, nToRead], precision);
nRead = size(raw, 2);   % can be less than nToRead only if the read stops early

% --- Turn the raw numbers into complex samples ------------------------
% x = I + jQ, as a column vector (.' is a plain transpose, no conjugate).
switch lower(format)
    case 'rtlsdr'
        % The RTL-SDR stores each value as an unsigned byte 0..255 with
        % zero signal at the middle (127.5). Dividing by 127.5 maps 0..255
        % to 0..2, and subtracting 1 (for both I and Q, hence 1+1j)
        % centers it on zero, so x ranges over -1..+1. This is the same
        % scaling as readData() in the Python tutorial.
        x = (raw(1,:).' + 1j*raw(2,:).')/127.5 - (1 + 1j);
        fs = 2.048e6;   % the tutorial recording's sample rate
    case 'pluto'
        % The Pluto's ADC is 12 bits, so its int16 values run from
        % -2048 to 2047 and are already centered on zero. Dividing by
        % 2048 scales them to -1..+1 so both formats look the same to
        % the rest of the receiver.
        x = (raw(1,:).' + 1j*raw(2,:).')/2048;
        % gps_main.m saves the capture settings next to the data as
        % <name>_info.mat. If that file is there, take the sample rate
        % (variable fb) from it; otherwise report NaN (unknown).
        fs = NaN;
        [p, n] = fileparts(datafile);
        infofile = fullfile(p, [n, '_info.mat']);
        if exist(infofile, 'file')
            s = load(infofile, 'fb');
            if isfield(s, 'fb'), fs = s.fb; end
        end
end

% --- Report what was read ---------------------------------------------
info = struct('format', lower(format), 'bytesPerSample', bytesPerSample, ...
    'totalSamples', totalSamples, 'offset', offset, 'nRead', nRead, 'fs', fs);
end
