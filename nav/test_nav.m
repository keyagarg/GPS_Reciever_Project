function test_nav()
%TEST_NAV  All tests for the navigation decoder (tasks #10 and #11).
%   cd nav
%   test_nav
%
% 1. Parity: encoded bits decode, every single-bit error is caught, and an
%    upside-down bit stream still decodes.
% 2. Synthetic: the tutorial's ephemerides for all 11 satellites are
%    encoded, turned into noisy 1 ms prompt samples and decoded again.
% 3. Real data: 1 ms prompt I from the tutorial's 24 s recording, compared
%    with the tutorial's own results.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'position'));
rng(4710);
test_parity();
test_synthetic(here);
test_real_data(here);
disp('All nav tests PASSED.');
end

% ======================================================================
function test_parity()
eph = struct('Toe', 417584, 'Toc', 417584, 'sqrtA', 5153.644, 'e', 0.0144, ...
    'af0', 1e-5, 'i0', 0.93, 'IODE', 3, 'IODC', 3);
bits = nav_encode(eph, 1, 69441, 5);             % subframes 1..5

nav = nav_decode(bits, 24, 'bits');
ok_clean = isequal([nav.subframes.ID], 1:5) && nav.tow_ok;
nav_inv = nav_decode(1 - bits, 24, 'bits');
ok_inv = isequal([nav_inv.subframes.ID], 1:5) && all([nav_inv.subframes.inverted]);
ends = reshape(bits, 30, 50)';
ok_ends = all(all(ends(2:10:end, 29:30) == 0)) && all(all(ends(10:10:end, 29:30) == 0));

% flip each of the 300 bits of subframe 3 in turn: it must be rejected
missed = 0;
for b = 601:900
    bad = bits;
    bad(b) = 1 - bad(b);
    nav_bad = nav_decode(bad, 24, 'bits');
    if any([nav_bad.subframes.ID] == 3)
        missed = missed + 1;
    end
end
fprintf('parity: clean %d, inverted %d, words 2/10 end in 00 %d, single-bit errors missed %d of 300\n', ...
    ok_clean, ok_inv, ok_ends, missed);
assert(ok_clean && ok_inv && ok_ends && missed == 0, 'parity test failed');
end

% ======================================================================
function test_synthetic(here)
% Tutorial ephemeris -> 15 subframes of bits -> 1 ms prompt with a random
% start inside a bit, random sign (PLL ambiguity) and noise; every other
% satellite also loses one millisecond, as when tracking slips.
% Pass: 14 subframes found (the first is cut by the random start), TOW
% rises 6 s per subframe, every value comes back exactly, satellite
% positions agree, and the sanity checks pass.
ephs = load_tutorial_ephemeris(fullfile(here, '..', 'tutorial_data', '230914_gpsFrames.json'));
names = {'af0','af1','af2','Tgd','Toc','weekNum','Crs','deltaN','M0','Cuc','e','Cus', ...
         'sqrtA','Toe','Cic','omegaBig','Cis','i0','Crc','omegaSmall','omegaDot','IDOT'};
noise_sigma = 1.0;           % per ms, signal amplitude 1 (13 dB per bit)
all_ok = true;
fprintf('\nsynthetic:\nPRN  subframes  TOW ok  ms slips  max value error  position diff\n');
for k = 1:numel(ephs)
    eph = ephs(k);
    eph.IODE = 3; eph.IODC = 3;
    bits = nav_encode(eph, randi(5), eph.tow + 1, 15);
    chips = repmat(2*bits - 1, 20, 1);
    chips = chips(:)';
    lead = randi(20) - 1;
    prompt = sign(rand - 0.5) * chips(lead+1:end) + noise_sigma * randn(1, numel(chips) - lead);
    if mod(k, 2) == 0
        prompt(30000 + randi(20000)) = [];
    end

    nav = nav_decode(prompt, eph.sat_prn);
    max_err = Inf; pos_diff = NaN;
    if ~isempty(nav.eph)
        max_err = 0;
        for n = 1:numel(names)
            ref = eph.(names{n});
            max_err = max(max_err, abs(nav.eph.(names{n}) - ref) / max(abs(ref), eps));
        end
        t = nav.subframes(1).t_start;
        pos_diff = norm(satellite_position(nav.eph, t) - satellite_position(eph, t));
    end
    ok = numel(nav.subframes) >= 14 && nav.tow_ok && nav.eph_plausible && ...
        max_err < 1e-12 && pos_diff < 1e-6;
    all_ok = all_ok && ok;
    fprintf('%3d  %6d     %4d   %5d     %10.2e     %10.2e m\n', eph.sat_prn, ...
        numel(nav.subframes), nav.tow_ok, nav.sync.slips, max_err, pos_diff);
end
fprintf('sanity checks for the decoded PRN %d ephemeris:\n', nav.eph.sat_prn);
fprintf('  %s\n', nav.eph_checks{:});
assert(all_ok, 'synthetic round trip failed');
end

% ======================================================================
function test_real_data(here)
% test_data/prompt_prnXX_I.txt: 1 ms prompt I for the 11 satellites in the
% tutorial's 230914_data_24s.bin, made by running the tutorial's own
% tracking (test_data/make_prompt_fixtures.py) because our tracking (#9)
% is not finished. 24 s holds subframes 3 (TOW 69443) and 4 (TOW 69444);
% satellites that lock early also give subframe 2. Subframe 1 is not in
% this recording (the synthetic test covers it).
% Pass: clean bit sync, TOW rises by one, and every subframe 2 and 3 value
% equals the tutorial's Python decoder (test_data/tutorial_decode_24s.json)
% and its saved results (tutorial_data/230914_gpsFrames.json; there,
% subframe 2 is matched by issue number IODE, as the first one is missing).
py = as_cells(jsondecode(fileread(fullfile(here, 'test_data', 'tutorial_decode_24s.json'))));
fr = as_cells(jsondecode(fileread(fullfile(here, '..', 'tutorial_data', '230914_gpsFrames.json'))));
names3 = {'Cic','omegaBig','Cis','i0','Crc','omegaSmall','omegaDot','IDOT','IODE3'};
names2 = {'Crs','deltaN','M0','Cuc','e','Cus','sqrtA','Toe','IODE2'};
all_ok = true;
fprintf('\nreal data:\nPRN  sync   ms     subframes        first sf  SF3 vs     SF3 vs     SF2 vs\n');
fprintf('     quality slips  (ID/TOW)         start ms  Python     gpsFrames  gpsFrames\n');
for prn = [10 12 13 15 17 19 22 23 24 25 32]
    I = load(fullfile(here, 'test_data', sprintf('prompt_prn%02d_I.txt', prn)));
    nav = nav_decode(I, prn);
    sfs = nav.subframes;
    ids = [sfs.ID];
    txt = sprintf('%d/%d ', [ids; sfs.tow]);
    s3 = sfs(ids == 3);
    err_py = rel_err(s3, find_row(py, prn, 3, 'tow', s3.tow), names3);
    err_fr = rel_err(s3, find_row(fr, prn, 3, 'tow', s3.tow), names3);
    err2 = NaN;
    if any(ids == 2)
        s2 = sfs(ids == 2);
        err2 = rel_err(s2, find_row(fr, prn, 2, 'IODE2', s2.IODE2), names2);
    end
    ok = nav.sync.quality > 0.9 && nav.tow_ok && numel(ids) >= 2 && ...
        isequal(ids(end-1:end), [3 4]) && err_py < 1e-12 && err_fr < 1e-12 && ...
        (isnan(err2) || err2 < 1e-12);
    all_ok = all_ok && ok;
    fprintf('%3d  %5.3f  %3d    %-17s %6d   %9.1e  %9.1e  %9.1e\n', prn, nav.sync.quality, ...
        nav.sync.slips, txt, sfs(1).start_ms, err_py, err_fr, err2);
end
assert(all_ok, 'real-data decode does not match the tutorial');
end

function rows = as_cells(rows)
if isstruct(rows), rows = num2cell(rows); end
end

function ref = find_row(rows, prn, id, key, value)
ref = [];
for k = 1:numel(rows)
    r = rows{k};
    if isfield(r, 'SAT') && isfield(r, 'ID') && isfield(r, key) && ...
            r.SAT == prn && r.ID == id && r.(key) == value
        ref = r;
        return;
    end
end
end

function e = rel_err(sf, ref, names)
e = Inf;
if isempty(sf) || isempty(ref), return; end
e = 0;
for n = 1:numel(names)
    e = max(e, abs(sf.(names{n}) - ref.(names{n})) / max(abs(ref.(names{n})), eps));
end
end
