function p = nav_parity(d, p29, p30)
%NAV_PARITY  GPS word parity (IS-GPS-200 Table 20-XIV).
%   p = nav_parity(d, p29, p30)  d = 24 data bits (d1..d24, 0/1),
%   p29/p30 = last two bits of the previous word. Returns D25..D30.
    L = {[1 2 3 5 6 10 11 12 13 14 17 18 20 23], ...   % D25 (uses D29*)
         [2 3 4 6 7 11 12 13 14 15 18 19 21 24], ...   % D26 (D30*)
         [1 3 4 5 7 8 12 13 14 15 16 19 20 22], ...    % D27 (D29*)
         [2 4 5 6 8 9 13 14 15 16 17 20 21 23], ...    % D28 (D30*)
         [1 3 5 6 7 9 10 14 15 16 17 18 21 22 24], ... % D29 (D30*)
         [3 5 6 8 9 10 11 13 15 19 22 23 24]};         % D30 (D29*)
    prev = [p29 p30 p29 p30 p30 p29];
    p = zeros(1, 6);
    for k = 1:6
        p(k) = mod(prev(k) + sum(d(L{k})), 2);
    end
end
