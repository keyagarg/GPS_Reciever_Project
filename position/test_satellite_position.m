%% TEST_SATELLITE_POSITION  Compare ephemeris-derived positions with tutorial output.
%
% Uses 230914_gpsFrames.json and 230914_gpsPositions.json from the
% GPS-Tutorial sample.  PASS target is 100 m; the task success criterion
% is a match to the positions printed in the tutorial.

project_dir = fileparts(fileparts(mfilename('fullpath')));
frames_file = fullfile(project_dir, 'tutorial_data', '230914_gpsFrames.json');
positions_file = fullfile(project_dir, 'tutorial_data', '230914_gpsPositions.json');

eph = load_tutorial_ephemeris(frames_file);
rows = jsondecode(fileread(positions_file));

max_error = 0;
n_test = 0;
errors = [];

for k = 1:size(rows, 1)
    prn = rows(k, 1);
    tow = rows(k, 2);

    candidate = eph([eph.sat_prn] == prn);
    if isempty(candidate)
        continue;
    end

    [~, nearest] = min(abs([candidate.tow] - tow));
    xyz_expected = rows(k, 3:5);
    xyz_computed = satellite_position(candidate(nearest), tow);

    error_m = norm(xyz_computed - xyz_expected);
    errors(end+1) = error_m; %#ok<SAGROW>
    max_error = max(max_error, error_m);
    n_test = n_test + 1;
    if n_test >= 5000
        break;
    end
end

fprintf('Compared %d satellite positions.\n', n_test);
fprintf('Mean error: %.3f m\n', mean(errors));
fprintf('P95 error:  %.3f m\n', prctile(errors, 95));
fprintf('Max error:  %.3f m\n', max_error);

if max_error < 100
    fprintf('PASS: ephemeris-derived positions match the tutorial within 100 m.\n');
else
    fprintf('FAIL: ephemeris-derived positions differ by more than 100 m.\n');
end
