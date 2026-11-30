function code = ca_code(prn)
%CA_CODE  GPS C/A Gold code for PRN 1-32, built from the G1/G2 shift registers.
%   code = ca_code(prn) returns a 1x1023 row vector of +1/-1 chips
%   (bit 1 -> +1, bit 0 -> -1, same convention as cacodes.py).
%
%   G1: x^10 + x^3 + 1                       feedback from stages 3, 10
%   G2: x^10+x^9+x^8+x^6+x^3+x^2 + 1         feedback from stages 2,3,6,8,9,10
%   Both registers start as all ones. The G1 output is stage 10; the G2
%   output is the XOR of two stages (the "phase selector") that depends on PRN.
%   Chip = G1 out XOR G2 out.

    if ~isscalar(prn) || prn < 1 || prn > 32 || prn ~= round(prn)
        error('ca_code:badPRN', 'PRN must be an integer from 1 to 32.');
    end

    % G2 phase-selector stages [a b] for PRN 1..32 (IS-GPS-200)
    taps = [ 2  6;  3  7;  4  8;  5  9;  1  9;  2 10;  1  8;  2  9;
             3 10;  2  3;  3  4;  5  6;  6  7;  7  8;  8  9;  9 10;
             1  4;  2  5;  3  6;  4  7;  5  8;  6  9;  1  3;  4  6;
             5  7;  6  8;  7  9;  8 10;  1  6;  2  7;  3  8;  4  9];
    a = taps(prn, 1);
    b = taps(prn, 2);

    g1 = ones(1, 10);
    g2 = ones(1, 10);
    bits = zeros(1, 1023);

    for k = 1:1023
        bits(k) = mod(g1(10) + g2(a) + g2(b), 2);

        fb1 = mod(g1(3) + g1(10), 2);
        fb2 = mod(g2(2) + g2(3) + g2(6) + g2(8) + g2(9) + g2(10), 2);

        g1 = [fb1, g1(1:9)];      % shift toward stage 10
        g2 = [fb2, g2(1:9)];
    end

    code = 2*bits - 1;
end
