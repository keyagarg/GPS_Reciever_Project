function sf = nav_subframe(b)
%NAV_SUBFRAME  Parity-check and decode one 300-bit GPS subframe.
%   sf = nav_subframe(b)   b = 1x300 vector of 0/1 (preamble first, correct polarity)
%   Returns [] if the preamble or any word parity is wrong.
%   sf.tow  = time of week (s) at the START OF THE NEXT subframe (HOW count * 6)
%   sf.id   = subframe number. IDs 1-3 add the clock/ephemeris fields
%   (units: s, rad, m; angles already converted from semicircles).

    sf = [];
    b = b(:).';
    if numel(b) ~= 300, return; end
    W = zeros(10, 24);
    p29 = 0; p30 = 0;
    for w = 1:10
        D = b(30*(w-1) + (1:30));
        d = mod(D(1:24) + p30, 2);                    % undo the D30* inversion
        if any(nav_parity(d, p29, p30) ~= D(25:30)), return; end
        W(w, :) = d;
        p29 = D(29); p30 = D(30);
    end
    if ~isequal(W(1, 1:8), [1 0 0 0 1 0 1 1]), return; end

    sf.tow = gb(W(2,:), 1, 17) * 6;
    sf.id  = gb(W(2,:), 20, 3);
    if sf.id < 1 || sf.id > 5, sf = []; return; end

    switch sf.id
        case 1
            sf.wn     = gb(W(3,:), 1, 10);
            sf.health = gb(W(3,:), 17, 6);
            sf.iodc   = gb(W(3,:), 23, 2)*256 + gb(W(8,:), 1, 8);
            sf.tgd    = gb(W(7,:), 17, 8, true)  * 2^-31;
            sf.toc    = gb(W(8,:), 9, 16) * 16;
            sf.af2    = gb(W(9,:), 1, 8, true)   * 2^-55;
            sf.af1    = gb(W(9,:), 9, 16, true)  * 2^-43;
            sf.af0    = gb(W(10,:), 1, 22, true) * 2^-31;
        case 2
            sf.iode  = gb(W(3,:), 1, 8);
            sf.Crs   = gb(W(3,:), 9, 16, true) * 2^-5;
            sf.dn    = gb(W(4,:), 1, 16, true) * 2^-43 * pi;
            sf.M0    = g2(W(4,:), W(5,:), true)  * 2^-31 * pi;
            sf.Cuc   = gb(W(6,:), 1, 16, true) * 2^-29;
            sf.e     = g2(W(6,:), W(7,:), false) * 2^-33;
            sf.Cus   = gb(W(8,:), 1, 16, true) * 2^-29;
            sf.sqrtA = g2(W(8,:), W(9,:), false) * 2^-19;
            sf.toe   = gb(W(10,:), 1, 16) * 16;
        case 3
            sf.Cic  = gb(W(3,:), 1, 16, true) * 2^-29;
            sf.Om0  = g2(W(3,:), W(4,:), true) * 2^-31 * pi;
            sf.Cis  = gb(W(5,:), 1, 16, true) * 2^-29;
            sf.i0   = g2(W(5,:), W(6,:), true) * 2^-31 * pi;
            sf.Crc  = gb(W(7,:), 1, 16, true) * 2^-5;
            sf.w    = g2(W(7,:), W(8,:), true) * 2^-31 * pi;
            sf.Omd  = gb(W(9,:), 1, 24, true) * 2^-43 * pi;
            sf.iode = gb(W(10,:), 1, 8);
            sf.idot = gb(W(10,:), 9, 14, true) * 2^-43 * pi;
    end
end

function v = gb(d, a, n, signed)
% n-bit field starting at bit a (1-based) of a 24-bit word
    if nargin < 4, signed = false; end
    v = sum(d(a:a+n-1) .* 2.^(n-1:-1:0));
    if signed && d(a) == 1, v = v - 2^n; end
end

function v = g2(w1, w2, signed)
% 32-bit field: last 8 bits of word w1 (bits 17-24) followed by all 24 bits of w2
    bits = [w1(17:24), w2(1:24)];
    v = sum(bits .* 2.^(31:-1:0));
    if signed && bits(1) == 1, v = v - 2^32; end
end
