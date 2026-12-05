% Full pipeline: acquisition -> tracking for the tutorial file and your recordings.
clear; close all;

files = { ...
    % 'recordings/gps_20261201_200800.bin',             'pluto'; ...
    % 'recordings/gps_20261201_201402.bin',             'pluto'; ...
    % 'recordings\gps_20261203_213521.bin',             'pluto'; ...
    % 'recordings/gps_20261205_164920.bin'              'pluto'; ...
    'recordings\gps_20261205_170107.bin'                'pluto';
    };

acqOpts = struct('offsetMs', 2000, 'outDir', 'acq_plots');
% acqOpts.fs = 2.048e6;                % only if there is no *_info.mat

trkOpts = struct('nMs', 3000, ...      % 3 s of tracking per satellite
                 'fllMs', 200, 'pllBW', 25, 'dllBW', 2, 'spacing', 0.5, ...
                 'settleMs', 500, 'outDir', 'track_plots');

for i = 1:size(files, 1)
    acq = gps_acquire(files{i,1}, files{i,2}, acqOpts);
    [~, base] = fileparts(files{i,1});
    trkOpts.tag = [base '_'];
    tr = gps_track(files{i,1}, files{i,2}, acq, trkOpts);
    fprintf('%s: %d detected, %d locked\n\n', files{i,1}, numel(acq.detected), sum([tr.locked]));
end
