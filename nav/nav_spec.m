function spec = nav_spec()
%NAV_SPEC  The GPS navigation message format (IS-GPS-200), in one place.
%
% spec = nav_spec()
%
% Both nav_decode and nav_encode read the format from here, so they can
% never disagree.
%
% spec.preamble   1 x 8, the TLM preamble 10001011
% spec.gps_pi     the value of pi defined by IS-GPS-200
% spec.parity     function handle: parity = spec.parity(d, D29s, D30s)
%                 d = 24 source data bits (0/1), D29s/D30s = last two bits
%                 of the previous word; returns the 6 parity bits D25..D30
%                 (section 20.3.5.2, Table 20-XIV)
% spec.fields{id} struct array of the parameters in subframe id (1, 2, 3;
%                 4 and 5 are empty because their almanac data is not used)
%   name    field name (same names as satellite_position.m and the tutorial)
%   segs    rows of [word, first_bit, last_bit], bits numbered 1..24 within
%           the word; a parameter split over two words lists the most
%           significant part first
%   signed  true for two's complement values
%   scale   value = integer * scale (Tables 20-I and 20-III; semicircles
%           are converted to radians with GPS pi)

GPS_PI = 3.1415926535898;
spec.preamble = [1 0 0 0 1 0 1 1];
spec.gps_pi = GPS_PI;
spec.parity = @parity_bits;

%                name          segs               signed  scale
sf1 = {'weekNum',   [3 1 10],          false, 1           % weeks mod 1024
       'satAcc',    [3 13 16],         false, 1
       'satHealth', [3 17 22],         false, 1
       'IODC',      [3 23 24; 8 1 8],  false, 1
       'Tgd',       [7 17 24],         true,  2^-31       % s
       'Toc',       [8 9 24],          false, 2^4         % s
       'af2',       [9 1 8],           true,  2^-55       % s/s^2
       'af1',       [9 9 24],          true,  2^-43       % s/s
       'af0',       [10 1 22],         true,  2^-31};     % s
sf2 = {'IODE2',     [3 1 8],           false, 1
       'Crs',       [3 9 24],          true,  2^-5        % m
       'deltaN',    [4 1 16],          true,  2^-43*GPS_PI  % rad/s
       'M0',        [4 17 24; 5 1 24], true,  2^-31*GPS_PI  % rad
       'Cuc',       [6 1 16],          true,  2^-29       % rad
       'e',         [6 17 24; 7 1 24], false, 2^-33
       'Cus',       [8 1 16],          true,  2^-29       % rad
       'sqrtA',     [8 17 24; 9 1 24], false, 2^-19       % m^0.5
       'Toe',       [10 1 16],         false, 2^4         % s
       'fitFlag',   [10 17 17],        false, 1};
sf3 = {'Cic',       [3 1 16],          true,  2^-29       % rad
       'omegaBig',  [3 17 24; 4 1 24], true,  2^-31*GPS_PI  % rad
       'Cis',       [5 1 16],          true,  2^-29       % rad
       'i0',        [5 17 24; 6 1 24], true,  2^-31*GPS_PI  % rad
       'Crc',       [7 1 16],          true,  2^-5        % m
       'omegaSmall',[7 17 24; 8 1 24], true,  2^-31*GPS_PI  % rad
       'omegaDot',  [9 1 24],          true,  2^-43*GPS_PI  % rad/s
       'IODE3',     [10 1 8],          false, 1
       'IDOT',      [10 9 22],         true,  2^-43*GPS_PI}; % rad/s
tables = {sf1, sf2, sf3, cell(0, 4), cell(0, 4)};
spec.fields = cell(1, 5);
for id = 1:5
    t = tables{id};
    spec.fields{id} = struct('name', t(:, 1), 'segs', t(:, 2), ...
        'signed', t(:, 3), 'scale', t(:, 4));
end
end

function parity = parity_bits(d, D29s, D30s)
% D25..D30: each is D29* or D30* XOR a fixed set of the data bits.
sets = { [1 2 3 5 6 10 11 12 13 14 17 18 20 23], ...        % D25 (D29*)
         [2 3 4 6 7 11 12 13 14 15 18 19 21 24], ...        % D26 (D30*)
         [1 3 4 5 7 8 12 13 14 15 16 19 20 22], ...         % D27 (D29*)
         [2 4 5 6 8 9 13 14 15 16 17 20 21 23], ...         % D28 (D30*)
         [1 3 5 6 7 9 10 14 15 16 17 18 21 22 24], ...      % D29 (D30*)
         [3 5 6 8 9 10 11 13 15 19 22 23 24] };             % D30 (D29*)
prev = [D29s D30s D29s D30s D30s D29s];
d = double(d(:)') ~= 0;
parity = zeros(1, 6);
for k = 1:6
    parity(k) = mod(prev(k) + sum(d(sets{k})), 2);
end
end
