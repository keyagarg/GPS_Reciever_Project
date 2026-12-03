function bits = nav_encode(eph, first_id, first_tow, n_subframes)
%NAV_ENCODE  Make synthetic GPS navigation bits, the way a satellite does.
%
% bits = nav_encode(eph, first_id, first_tow, n_subframes)
%
% eph          ephemeris struct (satellite_position field names, plus
%              optional IODC, IODE, weekNum, satHealth, satAcc). Missing
%              parameters are sent as 0.
% first_id     ID (1..5) of the first subframe
% first_tow    HOW TOW count of the first subframe (tow*6 = GPS time of
%              week at the start of the NEXT subframe)
% n_subframes  how many subframes (5 = one 30 s frame)
% bits         1 x 300*n_subframes transmitted bits (0/1) at 50 bit/s
%
% For the synthetic signal generator (task #4): spread each bit over 20
% C/A periods as +1/-1 before multiplying by the C/A code and carrier.
% nav_decode(bits, prn, 'bits') reads them back.
%
% Like a real satellite, bits 23-24 of word 2 (HOW) and word 10 are chosen
% so those words end in D29 = D30 = 0, which is why every TLM word starts
% with the plain preamble. Subframes 4 and 5 carry zeros instead of almanac.

spec = nav_spec();
params = eph;
if ~isfield(params, 'IODE'), params.IODE = 0; end
if ~isfield(params, 'IODC'), params.IODC = params.IODE; end
params.IODE2 = params.IODE;
params.IODE3 = params.IODE;

bits = zeros(1, 300 * n_subframes);
D29s = 0; D30s = 0;
id = first_id;
tow = first_tow;
for k = 1:n_subframes
    sf = encode_subframe(id, mod(tow, 100800), params, D29s, D30s, spec);
    bits((k-1)*300 + (1:300)) = sf;
    D29s = sf(299); D30s = sf(300);
    id = mod(id, 5) + 1;
    tow = tow + 1;
end
end

function bits = encode_subframe(id, tow, params, D29s, D30s, spec)
data = zeros(10, 24);
data(1, 1:8) = spec.preamble;                 % TLM word, rest 0
data(2, 1:17) = uint_to_bits(tow, 17);        % HOW word
data(2, 20:22) = uint_to_bits(id, 3);

for f = spec.fields{id}'
    if ~isfield(params, f.name)
        continue;
    end
    nbits = sum(f.segs(:, 3) - f.segs(:, 2) + 1);
    value = round(params.(f.name) / f.scale);
    if f.signed
        lo = -2^(nbits-1); hi = 2^(nbits-1) - 1;
    else
        lo = 0; hi = 2^nbits - 1;
    end
    if value < lo || value > hi
        error('nav_encode:range', '%s does not fit in %d bits', f.name, nbits);
    end
    raw = uint_to_bits(mod(value, 2^nbits), nbits);   % mod = two's complement
    pos = 0;
    for s = 1:size(f.segs, 1)
        w = f.segs(s, 1); b1 = f.segs(s, 2); b2 = f.segs(s, 3);
        data(w, b1:b2) = raw(pos + (1:b2-b1+1));
        pos = pos + b2 - b1 + 1;
    end
end

bits = zeros(1, 300);
for w = 1:10
    d = data(w, :);
    tries = 0;
    if w == 2 || w == 10
        tries = 0:3;          % free bits 23-24: pick the value giving D29 = D30 = 0
    end
    for t = tries
        if w == 2 || w == 10
            d(23:24) = uint_to_bits(t, 2);
        end
        D = d;
        if D30s
            D = 1 - D;        % data bits go out inverted after a word ending in 1
        end
        word = [D, spec.parity(d, D29s, D30s)];
        if word(29) == 0 && word(30) == 0
            break;
        end
    end
    bits((w-1)*30 + (1:30)) = word;
    D29s = word(29);
    D30s = word(30);
end
end

function b = uint_to_bits(v, n)
b = zeros(1, n);
for k = n:-1:1
    b(k) = mod(v, 2);
    v = floor(v / 2);
end
end
