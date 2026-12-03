function out = gps_acquire(datafile, format, opts)
%GPS_ACQUIRE  Two-stage GPS acquisition on a capture file.
%   out = gps_acquire(datafile, format, opts)
%
%   Reads nNarrowMs milliseconds starting at opts.offsetMs (default 0) with
%   load_gps_data, then calls gps_acquire_samples (wide +/-50 kHz search,
%   then narrow +/-6 kHz around the measured oscillator offset).
%   opts.fs is needed only if the sample rate cannot be read from the file
%   (Pluto file without _info.mat). See gps_acquire_samples for the other
%   options. Plots go to <outDir> as acq_<file>_prnXX.png.
%
%   Run it on a few different offsetMs values if a recording gives few
%   satellites: the first 1-2 s of a Pluto capture can be unsettled.

    if nargin < 3, opts = struct(); end
    if ~isfield(opts, 'offsetMs') || isempty(opts.offsetMs), opts.offsetMs = 0; end
    if ~isfield(opts, 'nNarrowMs') || isempty(opts.nNarrowMs), opts.nNarrowMs = 20; end
    if ~isfield(opts, 'nWideMs')   || isempty(opts.nWideMs),   opts.nWideMs = 10;  end

    [~, info] = load_gps_data(datafile, format, 0, 1);
    fs = info.fs;
    if isnan(fs)
        if isfield(opts, 'fs') && ~isempty(opts.fs), fs = opts.fs;
        else, error('gps_acquire:noFs', 'Sample rate unknown: set opts.fs.'); end
    end
    N  = round(fs*1e-3);
    nMs = max(opts.nWideMs, opts.nNarrowMs);

    x = load_gps_data(datafile, format, round(opts.offsetMs*N), nMs*N);

    [~, base] = fileparts(datafile);
    opts.tag = [base '_'];
    fprintf('\n=== %s  (fs = %.3f MS/s, start %g ms) ===\n', datafile, fs/1e6, opts.offsetMs);
    out = gps_acquire_samples(x, fs, opts);
    out.datafile = datafile;
    if ~exist(out.opts.outDir, 'dir'), mkdir(out.opts.outDir); end
    save(fullfile(out.opts.outDir, ['acq_' base '.mat']), 'out');
end
