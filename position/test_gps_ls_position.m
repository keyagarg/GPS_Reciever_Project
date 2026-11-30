%% TEST_GPS_LS_POSITION  Run the least-squares solver on the tutorial's ready-made pseudoranges.
%
%   Reproduces tutorial example E16 ("Positioning with sample data") in MATLAB.
%   Input: 230914_gpsPositions.json from the GPS-Tutorial data folder. Each row is
%       [satNo, tow, x, y, z, smpTime, weekNum, streamNo, cpStd]
%         satNo     PRN number
%         tow       GPS time of week (s) of the subframe used as time reference
%         x, y, z   satellite ECEF position (m) when it sent that reference edge
%         smpTime   when that edge arrived at the receiver, s (receiver clock)
%         weekNum   GPS week number
%         streamNo  index of the 32 ms block inside the recording (the tutorial makes a new
%                   measurement every 32 ms, so several fixes share one tow)
%         cpStd     standard deviation of the code-phase measurement, converted to meters
%   All rows with the same (tow, streamNo) were measured at the same instant, so each such
%   group is one position fix.
%
%   Pass criterion: mean fix within a few meters of the tutorial's answer
%   49.08296 N, 8.30758 E (Karlsruhe, Germany). Height is WGS84 ellipsoid height.
%
%   Needs only base MATLAB (jsondecode is built in since R2016b). Also runs in Octave 7+.

clear; close all;

%% ---- settings (same values as the tutorial's E16) ----------------------------------------
data_file    = 'C:\Users\alexm\Box\5th Year\Digital Comms\Final Project\GPS_Reciever_Project\tutorial_data\230914_gpsPositions.json';   % edit to where your copy lives
MIN_SATS     = 11;      % tutorial uses only instants where all 11 satellites were tracked;
                        % set to 4 to use every instant with enough satellites
MAX_FIXES    = 5000;    % stop after this many fixes (13060 groups have all 11 sats)
USE_WEIGHTS  = true;    % weighted least squares using cpStd
MAX_RESIDUAL = 1e-7;    % convergence threshold on the step size, m
PLOT_RANGE   = 30;      % +- axis range of the scatter plots, m
REF_LAT      = 49.08296;   % tutorial's answer (deg)
REF_LON      = 8.30758;

if ~isfile(data_file)
    [f, p] = uigetfile('*.json', 'Locate 230914_gpsPositions.json');
    if isequal(f, 0), error('Data file not found: %s', data_file); end
    data_file = fullfile(p, f);
end

%% ---- load ---------------------------------------------------------------------------------
fprintf('Loading %s ...\n', data_file);
rows = jsondecode(fileread(data_file));    % 236027 x 9 double
fprintf('  %d measurements, satellites: %s\n', size(rows, 1), mat2str(unique(rows(:, 1)).'));

%% ---- group rows into fixes by (tow, streamNo) ----------------------------------------------
% unique(...,'rows') gives one id per distinct (tow, stream) pair, in time order.
[groups, ~, gid] = unique(rows(:, [2 8]), 'rows');
n_groups = size(groups, 1);
sats_per_group = accumarray(gid, 1);
fprintf('  %d measurement instants; %d have >= %d satellites\n', ...
        n_groups, nnz(sats_per_group >= MIN_SATS), MIN_SATS);

% Sort rows by group so each group's rows are contiguous (much faster than find() per group)
[gid_sorted, order] = sort(gid);
rows = rows(order, :);
group_end   = cumsum(sats_per_group);
group_start = group_end - sats_per_group + 1;

%% ---- solve every group ---------------------------------------------------------------------
fix_xyz   = NaN(MAX_FIXES, 3);     % receiver ECEF per fix
fix_bias  = NaN(MAX_FIXES, 1);     % c*t0 per fix, m
fix_iters = NaN(MAX_FIXES, 1);
n_fix = 0;  n_fail = 0;

opts = struct('max_residual', MAX_RESIDUAL, 'max_it', 10);
tic;
for g = 1:n_groups
    if sats_per_group(g) < MIN_SATS, continue; end
    r = rows(group_start(g):group_end(g), :);

    sat_pos    = r(:, 3:5).';      % 3 x N
    time_delay = r(:, 6).';        % 1 x N, s
    if USE_WEIGHTS
        opts.std_dev = r(:, 9).';  % m
    end

    [p, res] = gps_ls_position(sat_pos, time_delay, opts);

    if res(end) <= MAX_RESIDUAL
        n_fix = n_fix + 1;
        fix_xyz(n_fix, :) = p(2:4);
        fix_bias(n_fix)   = p(1);
        fix_iters(n_fix)  = numel(res);
        if n_fix >= MAX_FIXES, break; end
    else
        n_fail = n_fail + 1;       % did not converge in max_it iterations
    end
end
t_solve = toc;
fix_xyz = fix_xyz(1:n_fix, :);  fix_bias = fix_bias(1:n_fix);  fix_iters = fix_iters(1:n_fix);
fprintf('Solved %d fixes (%d did not converge) in %.1f s, %.1f iterations on average\n', ...
        n_fix, n_fail, t_solve, mean(fix_iters));

%% ---- convert to lat / lon / height ---------------------------------------------------------
[lat, lon, h] = ecef_to_geodetic(fix_xyz);
mean_xyz = mean(fix_xyz, 1);
[mlat, mlon, mh] = ecef_to_geodetic(mean_xyz);

% Local East/North/Up scatter around the mean fix (like the tutorial's plot)
enu = ecef_to_enu(fix_xyz, mlat, mlon, mean_xyz);
enu_std = std(enu, 0, 1);

% Distance of the mean fix from the tutorial's answer (horizontal only: the tutorial gives
% lat/lon to 5 decimals = ~1 m, and no reference height)
ref_xyz = geodetic_to_ecef(REF_LAT, REF_LON, mh);
off = ecef_to_enu(mean_xyz, REF_LAT, REF_LON, ref_xyz);
horiz_err = hypot(off(1), off(2));

fprintf('\nMean fix:  %.6f N, %.6f E, height %.1f m (WGS84 ellipsoid)\n', mlat, mlon, mh);
fprintf('Reference: %.5f N, %.5f E\n', REF_LAT, REF_LON);
fprintf('Mean fix is %.2f m east, %.2f m north of the reference -> %.2f m horizontal\n', ...
        off(1), off(2), horiz_err);
fprintf('Scatter of single fixes (1 sigma): E %.1f m, N %.1f m, Up %.1f m\n', enu_std);
fprintf('Clock term c*t0 (propagation distance of first sat): %.0f .. %.0f km\n', ...
        min(fix_bias)/1e3, max(fix_bias)/1e3);
if horiz_err < 5
    fprintf('PASS: within 5 m of the tutorial''s position.\n');
else
    fprintf('FAIL: more than 5 m from the tutorial''s position.\n');
end

%% ---- plots ---------------------------------------------------------------------------------
figure('Name', 'LS position fixes', 'Position', [100 100 1000 750]);

subplot(2, 3, [1 2]);
plot3(enu(:, 1), enu(:, 2), enu(:, 3), '.', 'MarkerSize', 3); grid on;
axis([-1 1 -1 1 -1 1] * PLOT_RANGE);
xlabel('\DeltaE / m (East)'); ylabel('\DeltaN / m (North)'); zlabel('\DeltaU / m (Height)');
title(sprintf('%d fixes around the mean %.5f N, %.5f E', n_fix, mlat, mlon));
view(15, 15);

subplot(2, 3, 3);
plot(enu(:, 1), enu(:, 2), '.', 'MarkerSize', 3); hold on;
plot(off(1) * -1, off(2) * -1, 'rx', 'MarkerSize', 12, 'LineWidth', 2);   % reference, relative to mean
axis equal; axis([-1 1 -1 1] * PLOT_RANGE); grid on;
xlabel('\DeltaE / m'); ylabel('\DeltaN / m');
legend('fixes', 'tutorial answer', 'Location', 'northeast');
title('Horizontal');

centers = linspace(-PLOT_RANGE, PLOT_RANGE, 31);   % 2 m bins
labels = {'\DeltaE / m (East)', '\DeltaN / m (North)', '\DeltaU / m (Height)'};
for k = 1:3
    subplot(2, 3, 3 + k);
    hist_counts = hist(enu(:, k), centers);         % hist() works in both MATLAB and Octave
    bar(centers, hist_counts, 1); xlim([-1 1] * PLOT_RANGE);
    xlabel(labels{k}); ylabel('fixes / bin');
    title(sprintf('\\sigma = %.1f m', enu_std(k)));
end

% Height over time: shows slow drifts (e.g. satellite geometry, tropospheric changes)
figure('Name', 'Fix vs time', 'Position', [150 150 900 400]);
plot(1:n_fix, enu, '.', 'MarkerSize', 3); grid on;
xlabel('fix number (in time order)'); ylabel('offset from mean / m');
legend('East', 'North', 'Up'); ylim([-1 1] * PLOT_RANGE);
title('Fix offsets over time');
