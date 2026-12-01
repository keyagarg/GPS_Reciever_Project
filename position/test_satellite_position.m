%% TEST_SATELLITE_POSITION  Compare ephemeris-derived positions with tutorial output.
%
% Uses 230914_gpsFrames.json and 230914_gpsPositions.json from the
% GPS-Tutorial sample.  The positions export stores TOW as a six-second
% count; smpTime supplies elapsed time within the recording.

project_dir = fileparts(fileparts(mfilename('fullpath')));
frames_file = fullfile(project_dir, 'tutorial_data', '230914_gpsFrames.json');
positions_file = fullfile(project_dir, 'tutorial_data', '230914_gpsPositions.json');

eph = load_tutorial_ephemeris(frames_file);
rows = jsondecode(fileread(positions_file));

if isempty(eph)
    error('No complete ephemerides were found in %s', frames_file);
end

max_error = 0;
n_test = 0;
errors = [];
satellites = unique(rows(:, 1));
time_anchor = NaN(max(satellites), 1);
sample_anchor = NaN(max(satellites), 1);
for s = satellites.'
    first = find(rows(:, 1) == s, 1, 'first');
    % The tutorial's first position epoch is four 32-ms blocks before this TOW tag.
    time_anchor(s) = rows(first, 2) * 6 - 0.128;
    sample_anchor(s) = rows(first, 6);
end

for k = 1:min(size(rows, 1), 5000)
    prn = rows(k, 1);

    candidate = eph([eph.sat_prn] == prn);
    if isempty(candidate)
        continue;
    end

    xyz_expected = rows(k, 3:5);
    transmit_tow = time_anchor(prn) + rows(k, 6) - sample_anchor(prn);
    xyz_computed = satellite_position(candidate(1), transmit_tow);

    error_m = norm(xyz_computed - xyz_expected);
    errors(end+1) = error_m; %#ok<SAGROW>
    max_error = max(max_error, error_m);
    n_test = n_test + 1;
end

fprintf('Compared %d satellite positions.\n', n_test);
fprintf('Mean error: %.3f m\n', mean(errors));
fprintf('P95 error:  %.3f m\n', prctile(errors, 95));
fprintf('Max error:  %.3f m\n', max_error);

if max_error < 150
    fprintf('PASS: ephemeris-derived positions match the tutorial within 150 m.\n');
else
    fprintf('FAIL: ephemeris-derived positions differ by more than 150 m.\n');
end
