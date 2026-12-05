% Synthetic check of nav decoding + pseudoranges + corrections.
% Fake tracking output (prompt I with 20 ms nav bits, epoch sample per ms) is
% generated from a known receiver position and 5+ satellite orbits; the
% pipeline must recover the position, the clock bias and sane pseudoranges.
clear; close all;
c = 299792458;  we = 7.2921151467e-5;  fs = 2.048e6;
rx = llh2ecef(40, -100, 300);
Trx0 = 69570.0;                 % GPS time of sample 0 (unknown to the receiver)
tsf0 = 69570;                   % a subframe start (multiple of 6 s)
nMs  = 60000;                   % 60 s of tracking
k = (1:nMs).';
tsvK = tsf0 + (13 + (k-1))*1e-3;        % tracking starts 13 ms into a bit; first full bit at ms 8

% ---- find >= 5 visible satellites among random orbits ----
seed = 11;  vis = [];
while numel(vis) < 5
    rng(seed);  seed = seed + 1;
    E = cell(1, 32);  vis = [];
    for p = 1:32
        E{p} = mkeph(p);
        [x, y, z, d] = sat_pos_time(E{p}, 69600);
        S = [x y z];  up = rx/norm(rx);
        el = asind((S - rx.')*up / norm(S - rx.'));
        if el > 10, vis(end+1) = p; end %#ok<AGROW>
    end
end
fprintf('Synthetic satellites: %s\n', mat2str(vis));

% ---- fake tracking channels ----
tr = struct('prn', {}, 'fs', {}, 'ch', {}, 'locked', {}, 'firstMs', {});
for p = vis
    e = E{p};
    % navigation bit stream from tsf0 onwards
    nSF = ceil((nMs + 13)/6000) + 1;
    bits = [];
    for s = 0:nSF-1
        tsf = tsf0 + 6*s;
        id  = mod(tsf/6, 5) + 1;
        bits = [bits, enc_subframe(e, tsf, id)]; %#ok<AGROW>
    end
    msFromStart = 13 + (k-1);
    nb  = floor(msFromStart/20) + 1;
    pol = 2*(rand > 0.5) - 1;                       % random Costas polarity
    I   = pol*5*(2*bits(nb).' - 1) + 0.5*randn(nMs, 1);
    Q   = 0.5*randn(nMs, 1);

    % arrival sample of every C/A epoch
    [x, y, z, dts] = sat_pos_time(e, tsvK);
    ttx = tsvK - dts;
    tau = 0.075*ones(nMs, 1);
    for it = 1:5
        th = we*tau;
        Sr = [x.*cos(th) + y.*sin(th), -x.*sin(th) + y.*cos(th), z];
        tau = sqrt(sum((Sr - rx.').^2, 2))/c;
    end
    ep = (ttx + tau - Trx0)*fs;

    ch = struct('prn', p, 'I', I, 'Q', Q, 'epochSample', ep, 'nDone', nMs);
    tr(end+1) = struct('prn', p, 'fs', fs, 'ch', ch, 'locked', true, 'firstMs', 8); %#ok<SAGROW>
end

% ---- run the stage ----
out = gps_pseudoranges(tr, struct('plots', false, 'epochStepSec', 2, 'rxPos', rx.'));

% ---- checks ----
assert(numel(out.prns) == numel(vis), 'Some satellites were not decoded');
assert(all(out.inRange(:)), 'Pseudoranges outside 20000-26000 km');
posErr = vecnorm(out.fix(:, 1:3) - rx.', 2, 2);
assert(max(posErr) < 3, 'Position error too large: %.2f m', max(posErr));
assert(sqrt(mean(out.fixRes(:).^2)) < 1, 'Pseudoranges not consistent between satellites');
trueBias = c*(out.trx - (Trx0 + out.sample/fs));
assert(max(abs(out.fix(:,4) - trueBias)) < 3, 'Receiver clock bias wrong');
disp('Synthetic pseudorange test passed.');

% ======================= helper functions =======================
function e = mkeph(p)
    e = struct('wn', 1280, 'iodc', 77, 'iode', 77, 'health', 0, 'tgd', -5.1e-9, ...
        'toc', 69600, 'toe', 69600, 'af0', 2.3e-4*(2*mod(p,2)-1), 'af1', -1.1e-11*p, 'af2', 0, ...
        'M0', (2*rand-1)*pi, 'dn', 4.2e-9, 'e', 0.003 + 0.017*rand, ...
        'sqrtA', 5153.65 + 0.6*rand - 0.3, 'Om0', p*pi/3 + 0.4*rand - 0.2, ...
        'i0', 0.9599 + 0.02*rand - 0.01, 'w', (2*rand-1)*pi, 'Omd', -8.0e-9, 'idot', 1e-10, ...
        'Cuc', 1.2e-6, 'Cus', 5.5e-6, 'Crc', 230, 'Crs', -45, 'Cic', -1.0e-7, 'Cis', 9e-8);
end

function p = llh2ecef(lat, lon, h)
    a = 6378137.0;  f = 1/298.257223563;  e2 = f*(2 - f);
    lat = lat*pi/180;  lon = lon*pi/180;
    N = a/sqrt(1 - e2*sin(lat)^2);
    p = [(N + h)*cos(lat)*cos(lon); (N + h)*cos(lat)*sin(lon); (N*(1 - e2) + h)*sin(lat)];
end

function bits = tb(v, n)                % integer -> n bits (two's complement for negatives)
    v = mod(round(v), 2^n);
    bits = double(dec2bin(v, n) - '0');
end

function bits = enc_subframe(e, tsf, id)
    pre = [1 0 0 0 1 0 1 1];
    W = zeros(10, 24);
    W(1,:) = [pre, zeros(1, 16)];
    W(2,:) = [tb((tsf + 6)/6, 17), 0, 0, tb(id, 3), 0, 0];     % HOW: TOW count of the NEXT subframe
    switch id
        case 1
            W(3,:)  = [tb(e.wn, 10), zeros(1, 12), tb(floor(e.iodc/256), 2)];
            W(7,:)  = [zeros(1, 16), tb(e.tgd/2^-31, 8)];
            W(8,:)  = [tb(mod(e.iodc, 256), 8), tb(e.toc/16, 16)];
            W(9,:)  = [tb(e.af2/2^-55, 8), tb(e.af1/2^-43, 16)];
            W(10,:) = [tb(e.af0/2^-31, 22), 0, 0];
        case 2
            m0 = tb(e.M0/pi/2^-31, 32);  ee = tb(e.e/2^-33, 32);  sa = tb(e.sqrtA/2^-19, 32);
            W(3,:)  = [tb(e.iode, 8), tb(e.Crs/2^-5, 16)];
            W(4,:)  = [tb(e.dn/pi/2^-43, 16), m0(1:8)];   W(5,:) = m0(9:32);
            W(6,:)  = [tb(e.Cuc/2^-29, 16), ee(1:8)];     W(7,:) = ee(9:32);
            W(8,:)  = [tb(e.Cus/2^-29, 16), sa(1:8)];     W(9,:) = sa(9:32);
            W(10,:) = [tb(e.toe/16, 16), zeros(1, 8)];
        case 3
            o0 = tb(e.Om0/pi/2^-31, 32);  i0 = tb(e.i0/pi/2^-31, 32);  om = tb(e.w/pi/2^-31, 32);
            W(3,:)  = [tb(e.Cic/2^-29, 16), o0(1:8)];     W(4,:) = o0(9:32);
            W(5,:)  = [tb(e.Cis/2^-29, 16), i0(1:8)];     W(6,:) = i0(9:32);
            W(7,:)  = [tb(e.Crc/2^-5, 16), om(1:8)];      W(8,:) = om(9:32);
            W(9,:)  = tb(e.Omd/pi/2^-43, 24);
            W(10,:) = [tb(e.iode, 8), tb(e.idot/pi/2^-43, 14), 0, 0];
    end
    bits = enc_words(W);
end

function bits = enc_words(W)            % 10x24 data bits -> 300 transmitted bits with parity
    bits = zeros(1, 300);  p29 = 0;  p30 = 0;
    for w = 1:10
        d = W(w,:);
        if w == 2 || w == 10            % last two data bits chosen so D29 = D30 = 0
            for a = 0:3
                d(23) = floor(a/2);  d(24) = mod(a, 2);
                pb = nav_parity(d, p29, p30);
                if pb(5) == 0 && pb(6) == 0, break; end
            end
        end
        pb = nav_parity(d, p29, p30);
        D  = [mod(d + p30, 2), pb];
        bits(30*(w-1) + (1:30)) = D;
        p29 = D(29);  p30 = D(30);
    end
end
