% Full pipeline: acquisition -> tracking -> navigation decode -> pseudoranges.
% The ephemeris needs subframes 1, 2 and 3: track at least ~45 s per satellite.
clear; close all;

files = { ...
    % 'recordings/gps_20261201_200800.bin',             'pluto'; ...
    % 'recordings/gps_20261201_201402.bin',             'pluto'; ...
    % 'recordings\gps_20261203_213521.bin',             'pluto'; ...
    % 'recordings/gps_20261205_164920.bin'              'pluto'; ...
    'recordings\gps_20261205_170107.bin'                'pluto';
    };

acqOpts = struct('offsetMs', 2000, 'outDir', 'acq_plots');
% acqOpts.fs = 2.048e6;                  % only if there is no *_info.mat

trkOpts = struct('nMs', 60000, 'fllMs', 200, 'pllBW', 25, 'dllBW', 2, ...
                 'spacing', 0.5, 'settleMs', 500, 'outDir', 'track_plots');

prOpts  = struct('epochStepSec', 1, 'startOffset', 0.068802, 'outDir', 'pr_plots');
% prOpts.rxPos = [x y z];                % optional known receiver position (ECEF, m)

for i = 1:size(files, 1)
    [~, base] = fileparts(files{i,1});
    acq = gps_acquire(files{i,1}, files{i,2}, acqOpts);
    trkOpts.tag = [base '_'];
    tr  = gps_track(files{i,1}, files{i,2}, acq, trkOpts);
    prOpts.tag = [base '_'];
    out = gps_pseudoranges(tr, prOpts); %#ok<NASGU>
end
