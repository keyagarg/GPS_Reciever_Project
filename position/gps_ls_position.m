function [rec_pos, resid_list, range_est, meas_delay] = gps_ls_position(sat_pos, time_delay, opts)
%GPS_LS_POSITION  Receiver position from 4+ satellites by (weighted) Gauss-Newton least squares.
%
%   [rec_pos, resid_list, range_est, meas_delay] = gps_ls_position(sat_pos, time_delay)
%   [...] = gps_ls_position(sat_pos, time_delay, opts)
%
%   MATLAB port of leastSquaresPos4() from the GPS-Tutorial (gpslib_tutorial.py),
%   tutorial sections "Least squares approximation" and "Positioning with sample data" (E16).
%   Plain MATLAB only (no Mapping / Navigation / Satellite Communications toolbox).
%
% -------------------------------------------------------------------------------------------
% INPUTS
%   sat_pos     3 x N  ECEF satellite positions [x; y; z] in meters, one column per satellite,
%                      each computed at the moment that satellite TRANSMITTED the reference
%                      signal edge (e.g. the start of the same TOW subframe).
%   time_delay  1 x N  (or N x 1) RECEIVE time of that same signal edge for each satellite,
%                      in seconds, on the receiver's own clock (e.g. sample index / fs).
%                      Only the DIFFERENCES between satellites matter, so any constant offset
%                      on the receiver clock is fine. This is column 6 ("smpTime") of
%                      230914_gpsPositions.json.
%   opts        optional struct, any field may be left out:
%       .rec_pos0     1x4 start guess [c*t0, x, y, z]  (default [0 0 0 0] = Earth's centre;
%                     works because GPS satellites are ~20,000 km away)
%       .t0_guess     start guess for the propagation time of satellite 1, s (default 0.07 s,
%                     a typical 20,000-26,000 km travel time)
%       .max_residual stop when the step size |delta| (in m) drops below this (default 1e-8)
%       .max_it       maximum number of Gauss-Newton iterations (default 10)
%       .std_dev      1xN standard deviation of each satellite's range measurement in METERS.
%                     If given, weighted least squares is used with W = diag(1/sigma^2), so
%                     noisy satellites count less. Omit (or []) for ordinary least squares.
%
% OUTPUTS
%   rec_pos     1x4 [c*t0, x, y, z]: c*t0 is the propagation distance (m) of satellite 1,
%               x,y,z is the receiver position in ECEF meters.
%   resid_list  step size |delta| after every iteration. Converged if the last value is
%               <= opts.max_residual. Check this before trusting the fix!
%   range_est   1xN geometric ranges (m) from the last iteration (Earth rotation included).
%   meas_delay  1xN "measured" ranges c*t0 + c*dt_i (m), the pseudoranges actually fitted.
%
% -------------------------------------------------------------------------------------------
% THE IDEA
%   The receiver does not know WHEN the satellites transmitted on its own clock, only the
%   DIFFERENCE in arrival times. Let t0 be the (unknown) travel time from satellite 1.
%   Satellite i's signal arrived dt_i = time_delay(i) - time_delay(1) later, so its travel
%   distance is
%           rho_i = c*t0 + c*dt_i                                  (measured / pseudorange)
%   Geometrically the same distance must be
%           r_i(x,y,z) = || sat_pos_i - [x y z] ||                 (model)
%   Four unknowns (c*t0, x, y, z) -> need at least 4 satellites. With more we solve in the
%   least-squares sense: minimise sum_i w_i * f_i^2 with
%           f_i = r_i(x,y,z) - c*t0 - c*dt_i
%   Here c*t0 plays the role of the usual "receiver clock bias" unknown: it absorbs the
%   common unknown time offset between the receiver clock and GPS time.
%
%   f is nonlinear in x,y,z (square root), so we linearise around the current guess p:
%           f(p + delta) ~ f(p) + J * delta
%   and pick delta to minimise the weighted squared error, which gives the normal equations
%           (J' W J) delta = -J' W f        (Gauss-Newton step)
%   Repeat until delta is tiny (usually 4-6 iterations from the Earth's centre).
%
%   Earth rotation (Sagnac): during the ~70 ms flight time the Earth (and receiver) turns
%   by omega_e * t. Instead of rotating the satellites, the tutorial shifts the receiver
%   by the small displacement dp = omega x r * (range/c), see earth_rotation_correction.m.
%   It is a ~20-30 m effect, so leaving it out would miss the "within a few meters" goal.
%
% EXAMPLE
%   opts.std_dev = cp_std;                   % meters
%   [p, res] = gps_ls_position(sat_xyz, smp_time, opts);
%   if res(end) <= 1e-7
%       [lat, lon, h] = ecef_to_geodetic(p(2:4));
%   end
%
% See also ls_jacobian, earth_rotation_correction, ecef_to_geodetic, test_gps_ls_position.

    % ---- constants (as defined by the GPS interface spec IS-GPS-200) ----------------------
    GPS_C = 2.99792458e8;          % speed of light, m/s

    % ---- options / defaults ---------------------------------------------------------------
    if nargin < 3 || isempty(opts), opts = struct(); end
    rec_pos      = get_opt(opts, 'rec_pos0', [0 0 0 0]);
    t0_guess     = get_opt(opts, 't0_guess', 0.07);
    max_residual = get_opt(opts, 'max_residual', 1e-8);
    max_it       = get_opt(opts, 'max_it', 10);
    std_dev      = get_opt(opts, 'std_dev', []);

    n_sat = size(sat_pos, 2);
    if size(sat_pos, 1) ~= 3
        error('gps_ls_position:input', 'sat_pos must be 3 x N (rows x,y,z).');
    end
    if n_sat < 4
        error('gps_ls_position:input', 'Need at least 4 satellites, got %d.', n_sat);
    end
    time_delay = time_delay(:).';  % force row vector
    rec_pos    = rec_pos(:);        % column vector [c*t0; x; y; z] for the linear algebra

    % ---- measured quantities --------------------------------------------------------------
    dt  = time_delay - time_delay(1);   % arrival time of each sat relative to sat 1, s
    cdt = GPS_C * dt;                   % ... converted to meters
    rec_pos(1) = GPS_C * t0_guess;      % initial guess for the 4th unknown c*t0

    % ---- weight matrix --------------------------------------------------------------------
    % Weighted least squares: W = diag(1/sigma_i^2). A satellite with 2x the noise gets
    % 1/4 of the weight. Without std_dev, all satellites are equal (W = identity).
    if isempty(std_dev)
        W = eye(n_sat);
    else
        W = diag(1 ./ (std_dev(:).^2));
    end

    % ---- Gauss-Newton iteration -----------------------------------------------------------
    dp = zeros(3, n_sat);      % Earth-rotation displacement of the receiver, per satellite
    resid_list = [];
    residual = 1;
    it = 0;
    while it < max_it && residual > max_residual
        % (1) model: geometric distance from receiver (shifted by Earth rotation) to each sat
        rx = rec_pos(2) + dp(1, :);
        ry = rec_pos(3) + dp(2, :);
        rz = rec_pos(4) + dp(3, :);
        range_est = sqrt((sat_pos(1, :) - rx).^2 + ...
                         (sat_pos(2, :) - ry).^2 + ...
                         (sat_pos(3, :) - rz).^2);

        % (2) update the Earth-rotation shift for the NEXT pass using the new ranges
        %     (same order as the tutorial: the shift lags one iteration, which is harmless
        %     because it barely changes once the position is roughly right)
        dp = earth_rotation_correction(rec_pos, range_est);

        % (3) residual vector: model minus measurement, should go to ~0
        fgn = (range_est - rec_pos(1) - cdt).';            % N x 1

        % (4) Jacobian of fgn with respect to [c*t0, x, y, z]
        J = ls_jacobian(rec_pos, sat_pos, range_est);       % N x 4

        % (5) Gauss-Newton step from the weighted normal equations.
        %     The tutorial uses pinv(J'WJ) * J'W * f. For a well-conditioned 4x4 matrix the
        %     backslash solve gives the same answer, faster and more accurately.
        %     pinv is kept as a fallback for nearly singular geometry.
        A = J.' * W * J;                                    % 4 x 4
        b = J.' * W * fgn;                                  % 4 x 1
        if rcond(A) > 1e-15
            delta = -(A \ b);
        else
            delta = -pinv(A) * b;
        end
        rec_pos = rec_pos + delta;

        % (6) convergence check: how far did we move this iteration (m)?
        residual = norm(delta);
        resid_list(end + 1) = residual; %#ok<AGROW>
        it = it + 1;
    end

    meas_delay = cdt + rec_pos(1);     % fitted pseudoranges, m
    rec_pos = rec_pos.';               % return as row [c*t0 x y z], same as the tutorial
end


function v = get_opt(opts, name, default)
%GET_OPT  opts.(name) if present and non-empty, otherwise the default.
    if isfield(opts, name) && ~isempty(opts.(name))
        v = opts.(name);
    else
        v = default;
    end
end
