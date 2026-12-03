function nav = nav_decode(prompt, prn, input_type)
%NAV_DECODE  GPS navigation message decoder: tracking output in, ephemeris out.
%
% nav = nav_decode(prompt, prn)           prompt = 1 ms prompt correlator
%                                         values from tracking (complex or
%                                         real; the real part, prompt I, is used)
% nav = nav_decode(bits, prn, 'bits')     already-made 50 bit/s bits (0/1),
%                                         e.g. from nav_encode
%
% nav   struct with fields
%   prn         the PRN passed in
%   sync        bit sync result (see bit_sync below); empty for 'bits' input
%   subframes   every subframe that passed parity, a struct array with
%                 ID        subframe ID 1..5
%                 tow       17-bit TOW count from the HOW word (same as the
%                           tutorial). tow*6 is GPS time of week at the start
%                           of the NEXT subframe.
%                 t_start   (tow-1)*6, GPS time of week (s) at this
%                           subframe's first bit
%                 start_bit index of the first preamble bit in the bits
%                 start_ms  prompt sample (ms) where that bit begins; with
%                           t_start this is what pseudoranges (#12) need
%                 inverted  true if the bits arrived upside down
%                 data      10 x 24 data bits of the words, parity removed
%                 plus the subframe 1-3 parameters (NaN when not in that
%                 subframe), as listed in nav_spec
%   tow_ok      true when TOW goes up by 1 (6 s) for every 300 bits
%   eph         ephemeris with the field names of satellite_position.m, or
%               [] until subframes 1, 2 and 3 with matching IODC/IODE are seen
%   eph_status  'ok' or what is missing
%   eph_checks  text lines of the sanity checks (sqrtA, e, i0, Toe, af0)
%   eph_plausible  true when all sanity checks pass
%
% Example
%   nav = nav_decode(prompt_I, 24);
%   [xyz, dt] = satellite_position(nav.eph, nav.subframes(1).t_start);
%
% Steps (each is a local function below):
%   bit_sync          find the 20 ms bit edges, sum each bit
%   find_subframes    look for the preamble, keep subframes that pass parity
%   decode_subframe   parity check of all 10 words, TOW, ID, parameters
%   build_ephemeris   join subframes 1-3 into one struct
%   check_ephemeris   sanity checks on the numbers

spec = nav_spec();
nav.prn = prn;
if nargin >= 3 && strcmpi(input_type, 'bits')
    nav.sync = [];
    bits = double(prompt(:)') ~= 0;
    bit_start_ms = 1 + 20 * (0:numel(bits)-1);
else
    nav.sync = bit_sync(prompt);
    bits = nav.sync.bits;
    bit_start_ms = nav.sync.bit_start_ms;
end
nav.subframes = find_subframes(bits, bit_start_ms, spec);

nav.tow_ok = true;
for k = 2:numel(nav.subframes)
    gap = (nav.subframes(k).start_bit - nav.subframes(k-1).start_bit) / 300;
    if mod(nav.subframes(k).tow - nav.subframes(k-1).tow, 100800) ~= gap  % 100800 counts = 1 week
        nav.tow_ok = false;
    end
end

[nav.eph, nav.eph_status] = build_ephemeris(nav.subframes, prn);
if isempty(nav.eph)
    nav.eph_checks = {};
    nav.eph_plausible = false;
else
    [nav.eph_plausible, nav.eph_checks] = check_ephemeris(nav.eph, spec);
end
end

% ======================================================================
function sync = bit_sync(prompt)
% Each navigation bit lasts exactly 20 C/A periods (20 ms), so prompt I can
% only change sign at one of 20 positions. For each of the 20 possible bit
% edges, add up |sum of 20 ms| over the bits: the true edge gives the
% largest total, because no bit gets cut in half by a sign change.
%
% The edge is re-checked every 2 s. If tracking adds or drops a millisecond
% (the tutorial's tracking does this when the code phase wraps around), the
% edge moves and the bit at that point becomes 18-22 ms long instead of
% sync being lost. A window only moves the edge when the evidence is far
% bigger than the noise (4 standard deviations).
%
% sync fields: bits (0/1, possibly upside down), soft (bit sums),
% bit_start_ms, offset (first edge), slips (total ms the edge moved),
% quality (fraction of sign changes that land on a bit edge; about 1 for a
% good signal, 0.05 for noise), histogram (sign changes at each of the 20
% positions, for plotting).

WINDOW_MS = 2000;
I = real(double(prompt(:)'));
n = numel(I);
if n < 40
    error('nav_decode:short', 'Need at least 40 ms of prompt samples.');
end
s = sign(I);
s(s == 0) = 1;
flips = find(s(2:end) ~= s(1:end-1)) + 1;          % first ms of a new sign
histogram = accumarray([mod(flips(:) - 1, 20) + 1; 20], [ones(numel(flips), 1); 0], [20 1])';

csum = [0, cumsum(I)];
[~, edge] = max(arrayfun(@(e) window_energy(csum, e, 1, n), 1:20));

% noise per ms: I = +/-A + noise, so E[I^2] = A^2 + sigma^2 and
% E[(20 ms sum)^2] = 400 A^2 + 20 sigma^2
st = edge:20:(n - 19);
soft0 = csum(st + 20) - csum(st);
A2 = max(0, (mean(soft0.^2) - 20*mean(I.^2)) / 380);
sigma = sqrt(max(mean(I.^2) - A2, eps));

n_win = ceil(n / WINDOW_MS);
win_edge = zeros(1, n_win);
for w = 1:n_win
    a = (w-1)*WINDOW_MS + 1;
    b = min(n, w*WINDOW_MS + 19);
    energy = arrayfun(@(e) window_energy(csum, e, a, b), 1:20);
    [best, e_best] = max(energy);
    if best - energy(edge) > 4 * sigma * sqrt(2 * (b - a + 1) / 20)
        edge = e_best;
    end
    win_edge(w) = edge;
end

% walk through the record one bit at a time, following the window edges
starts = zeros(1, ceil(n / 18));
p = win_edge(1);
nb = 0;
slips = 0;
while p + 19 <= n
    nb = nb + 1;
    starts(nb) = p;
    q = p + 20;
    w = min(n_win, floor((q - 1) / WINDOW_MS) + 1);
    delta = mod(win_edge(w) - (mod(q - 1, 20) + 1) + 10, 20) - 10;
    q = q + delta;
    slips = slips + abs(delta);
    p = q;
end
starts = starts(1:nb);
ends = [starts(2:end) - 1, min(n, starts(end) + 19)];
soft = csum(ends + 1) - csum(starts);

sync.offset = starts(1);
sync.bit_start_ms = starts;
sync.soft = soft;
sync.bits = double(soft > 0);
sync.slips = slips;
sync.quality = nnz(ismember(flips, starts)) / max(1, numel(flips));
sync.histogram = histogram;
end

function E = window_energy(csum, e, a, b)
% sum of |20 ms sums| for bits starting at edge position e inside a..b
st = a - 1 + mod(e - a, 20) + 1;
st = st:20:(b - 19);
E = sum(abs(csum(st + 20) - csum(st)));
end

% ======================================================================
function subframes = find_subframes(bits, bit_start_ms, spec)
% Slide along the bits looking for 10001011 or its inverse 01110100 (the
% PLL may be locked 180 degrees off). The 8-bit preamble also turns up by
% chance inside the data, so a candidate only counts when all 10 words
% pass parity. After a good subframe the next one is 300 bits later.
PRE = logical(spec.preamble);
subframes = struct([]);
i = 1;
n = numel(bits);
while i + 299 <= n
    head = logical(bits(i:i+7));
    if isequal(head, PRE) || isequal(head, ~PRE)
        if i >= 3
            sf = decode_subframe(bits(i:i+299), bits(i-2), bits(i-1), spec);
        else
            sf = decode_subframe(bits(i:i+299), [], [], spec);
        end
        if sf.ok
            sf.start_bit = i;
            sf.start_ms = bit_start_ms(i);
            if isempty(subframes)
                subframes = sf;
            else
                subframes(end+1) = sf; %#ok<AGROW>
            end
            i = i + 300;
            continue;
        end
    end
    i = i + 1;
end
end

% ======================================================================
function sf = decode_subframe(bits, D29s, D30s, spec)
% Parity-check and decode one 300-bit subframe.
%
% D29s, D30s are the two received bits just before the subframe. When they
% are not available ([]), the subframe is turned so the preamble reads
% 10001011 and D29* = D30* = 0 is used; IS-GPS-200 makes every subframe's
% last word end in 00, so that is what was sent.
%
% Parity: the satellite sends D1..D24 = d1..d24 XOR D30*, so when the
% previous word ended in 1 the data bits arrive inverted. Using the
% received D29*/D30* also makes the check work for an upside-down stream,
% because the data and the parity flip together.
sf = struct('ok', false, 'status', '', 'bad_word', 0, 'inverted', false, ...
    'data', zeros(10, 24), 'ID', 0, 'tow', 0, 't_start', NaN, ...
    'alert', 0, 'antiSpoof', 0, 'start_bit', NaN, 'start_ms', NaN);
for id = 1:3                       % same fields in every subframe struct
    for f = spec.fields{id}'
        sf.(f.name) = NaN;
    end
end

bits = double(bits(:)') ~= 0;
sf.inverted = ~isequal(double(bits(1:8)), spec.preamble);
if isempty(D29s) || isempty(D30s)
    if sf.inverted
        bits = ~bits;
    end
    D29s = 0;
    D30s = 0;
end

words = reshape(double(bits), 30, 10)';
for w = 1:10
    d = words(w, 1:24);
    if D30s
        d = 1 - d;
    end
    if ~isequal(spec.parity(d, D29s, D30s), words(w, 25:30))
        sf.status = 'parity';
        sf.bad_word = w;
        return;
    end
    sf.data(w, :) = d;
    D29s = words(w, 29);
    D30s = words(w, 30);
end

how = sf.data(2, :);
sf.tow = bits_to_uint(how(1:17));
sf.alert = how(18);
sf.antiSpoof = how(19);
sf.ID = bits_to_uint(how(20:22));
sf.t_start = (sf.tow - 1) * 6;
if sf.ID < 1 || sf.ID > 5
    sf.status = 'id';
    return;
end

for f = spec.fields{sf.ID}'
    raw = [];
    for s = 1:size(f.segs, 1)
        raw = [raw, sf.data(f.segs(s, 1), f.segs(s, 2):f.segs(s, 3))]; %#ok<AGROW>
    end
    value = bits_to_uint(raw);
    if f.signed && raw(1) == 1
        value = value - 2^numel(raw);      % two's complement
    end
    sf.(f.name) = value * f.scale;
end
sf.ok = true;
sf.status = 'ok';
end

function v = bits_to_uint(b)
v = sum(double(b) .* 2.^(numel(b)-1:-1:0));
end

% ======================================================================
function [eph, status] = build_ephemeris(subframes, prn)
% Subframes 1, 2 and 3 only belong together when they carry the same issue
% number: IODE in subframes 2 and 3, and the low 8 bits of IODC in
% subframe 1. The newest matching set is used. weekNum is the raw 10-bit
% value (add 2*1024 for the 2019 rollover to get the full week).
eph = [];
if isempty(subframes)
    status = 'no subframes';
    return;
end
ids = [subframes.ID];
missing = setdiff(1:3, ids);
if ~isempty(missing)
    status = ['missing subframe ' sprintf('%d ', missing)];
    return;
end
names = {{'af0','af1','af2','Tgd','Toc','weekNum','IODC','satHealth','satAcc'}, ...
         {'Crs','deltaN','M0','Cuc','e','Cus','sqrtA','Toe'}, ...
         {'Cic','omegaBig','Cis','i0','Crc','omegaSmall','omegaDot','IDOT'}};
for a = fliplr(find(ids == 1))
    for b = fliplr(find(ids == 2))
        for c = fliplr(find(ids == 3))
            s = subframes([a b c]);
            if s(2).IODE2 == s(3).IODE3 && mod(s(1).IODC, 256) == s(2).IODE2
                eph = struct('sat_prn', prn, 'tow', s(1).tow);
                for k = 1:3
                    for n = 1:numel(names{k})
                        eph.(names{k}{n}) = s(k).(names{k}{n});
                    end
                end
                eph.IODE = s(2).IODE2;
                status = 'ok';
                return;
            end
        end
    end
end
status = 'subframes 1-3 found but their IODC/IODE do not match';
end

% ======================================================================
function [ok, report] = check_ephemeris(eph, spec)
% Do the numbers look like a real GPS orbit? Catches wrong bit positions
% or scale factors.
t = (eph.tow - 1) * 6;
dt = mod(eph.Toe - t + 302400, 604800) - 302400;
i_deg = eph.i0 * 180 / spec.gps_pi;
checks = {
    'sqrtA near 5153.6', abs(eph.sqrtA - 5153.6) < 5,   sprintf('%.4f', eph.sqrtA)
    'e below 0.03',      eph.e >= 0 && eph.e < 0.03,    sprintf('%.6f', eph.e)
    'i0 50..60 deg',     abs(i_deg - 55) < 5,           sprintf('%.3f deg', i_deg)
    'Toe within 4 h',    abs(dt) <= 4*3600,             sprintf('Toe %d s, Toe - t = %+d s', eph.Toe, round(dt))
    'Toc equals Toe',    eph.Toc == eph.Toe,            sprintf('Toc %d s', eph.Toc)
    '|af0| below 1 ms',  abs(eph.af0) < 1e-3,           sprintf('%.3e s', eph.af0)};
ok = all([checks{:, 2}]);
report = cell(size(checks, 1), 1);
for k = 1:size(checks, 1)
    mark = 'FAIL';
    if checks{k, 2}, mark = 'pass'; end
    report{k} = sprintf('%-4s  %-18s %s', mark, checks{k, 1}, checks{k, 3});
end
end
