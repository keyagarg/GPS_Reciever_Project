function J = ls_jacobian(rec_pos, sat_pos, range_est)
%LS_JACOBIAN  Jacobian of the pseudorange residuals for the 4-unknown GPS position solve.
%
%   J = ls_jacobian(rec_pos, sat_pos, range_est)
%
%   MATLAB port of JacobianCalc() from the GPS-Tutorial (gpslib_tutorial.py).
%
% INPUTS
%   rec_pos    4-vector [c*t0, x, y, z]: current guess (row or column)
%   sat_pos    3 x N satellite ECEF positions, m
%   range_est  1 x N current geometric ranges ||sat_i - receiver||, m
%
% OUTPUT
%   J          N x 4, row i = partial derivatives of
%                  f_i = ||sat_i - p|| - c*t0 - c*dt_i
%              with respect to [c*t0, x, y, z]:
%
%                  df_i/d(c*t0) = -1
%                  df_i/dx      = (x - x_i) / r_i
%                  df_i/dy      = (y - y_i) / r_i
%                  df_i/dz      = (z - z_i) / r_i
%
%   The last three entries are the unit vector pointing FROM satellite i TO the receiver
%   (derivative of a distance = direction cosine). So the geometry of the satellites in the
%   sky is literally the Jacobian: satellites spread across the sky give well-separated rows
%   and a well-conditioned J'J (low DOP); clustered satellites give nearly parallel rows.
%
% See also gps_ls_position.

    n_sat = size(sat_pos, 2);
    range_est = range_est(:).';           % row, so the element-wise division lines up

    J = zeros(n_sat, 4);
    J(:, 1) = -1;                                            % d/d(c*t0)
    J(:, 2) = ((rec_pos(2) - sat_pos(1, :)) ./ range_est).'; % d/dx
    J(:, 3) = ((rec_pos(3) - sat_pos(2, :)) ./ range_est).'; % d/dy
    J(:, 4) = ((rec_pos(4) - sat_pos(3, :)) ./ range_est).'; % d/dz
end
