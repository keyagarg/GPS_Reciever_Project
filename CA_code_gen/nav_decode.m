function sf = nav_decode(ch, firstMs)
%NAV_DECODE  Find and decode all valid subframes in a tracked channel.
%   sf = nav_decode(ch, firstMs)   ch from track_channel, firstMs = first ms
%   of a complete navigation bit (gps_track: tr.firstMs).
%   Returns a cell array of subframe structs (see nav_subframe), each with
%     startMs : tracking ms index of the subframe's first millisecond
%     tsf     : GPS time of week (s) at that instant (= tow - 6)
%   Bits are 20 ms sums of prompt I. The Costas loop leaves a 180 degree
%   ambiguity, so each preamble candidate is tried as-is and inverted; the
%   word parities decide.

    sf = {};
    nb = floor((ch.nDone - firstMs + 1)/20);
    if nb < 300, return; end
    I = ch.I(firstMs : firstMs + 20*nb - 1);
    bits = sum(reshape(I, 20, nb), 1) > 0;            % 0/1 per navigation bit
    pre = [1 0 0 0 1 0 1 1];
    for j = 1:nb-299
        seg = bits(j:j+7);
        if isequal(seg, pre),        inv = false;
        elseif isequal(seg, 1-pre),  inv = true;
        else, continue; end
        raw = double(bits(j:j+299));
        if inv, raw = 1 - raw; end
        s = nav_subframe(raw);
        if isempty(s), continue; end
        s.startMs = firstMs + 20*(j-1);
        s.tsf     = s.tow - 6;
        sf{end+1} = s; %#ok<AGROW>
    end
end
