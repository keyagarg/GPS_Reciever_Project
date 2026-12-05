function eph = nav_ephemeris(sf)
%NAV_EPHEMERIS  Merge subframes 1-3 into one consistent ephemeris/clock set.
%   eph = nav_ephemeris(sf)   sf = cell array from nav_decode.
%   Uses the first triple with IODC(8 LSB) == IODE(sf2) == IODE(sf3).
%   Returns [] if none is available (needs about 18-42 s of data).

    eph = [];
    ids = cellfun(@(s) s.id, sf);
    for a = find(ids == 1)
        for b = find(ids == 2)
            for c = find(ids == 3)
                s1 = sf{a}; s2 = sf{b}; s3 = sf{c};
                if mod(s1.iodc, 256) == s2.iode && s2.iode == s3.iode
                    eph = struct();
                    for s = {s1, s2, s3}
                        f = fieldnames(s{1});
                        for i = 1:numel(f), eph.(f{i}) = s{1}.(f{i}); end
                    end
                    eph.id = [];  eph.tow = []; eph.startMs = []; eph.tsf = [];
                    return;
                end
            end
        end
    end
end
