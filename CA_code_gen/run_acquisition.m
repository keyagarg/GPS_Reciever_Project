% Acquisition of the tutorial file and your two Pluto recordings.
% Edit the file names, then run.
clear; close all;

files = { ...
    % 'recordings/gps_20261201_200800.bin',             'pluto'; ...
    % 'recordings/gps_20261201_201402.bin',             'pluto'; ...
    % 'recordings/gps_20261203_205610.bin',             'pluto'; ...
    'recordings/gps_20261205_164920.bin'              'pluto'};

opts = struct('offsetMs', 2000, ...   % skip the first 2 s of each file
              'wideHz', 50e3, 'wideStep', 500, 'nWideMs', 10, ...
              'narrowHz', 6e3, 'narrowStep', 250, 'nNarrowMs', 20, ...
              'threshold', 2.5, 'outDir', 'acq_plots');
opts.fs = 2.048e6;     % uncomment if a Pluto file has no *_info.mat

for i = 1:size(files, 1)
    out = gps_acquire(files{i, 1}, files{i, 2}, opts);
    fprintf('%s: %d satellites -> PRN %s\n', files{i,1}, numel(out.detected), mat2str(out.detected));
end
