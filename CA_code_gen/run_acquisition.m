% Feed a GPS capture into the C/A code generator (acquisition).
% Edit the file name/format, then run.
datafile = '230914_data_24s.bin';   % tutorial RTL-SDR file
format   = 'rtlsdr';                % or 'pluto'

results = gps_acquire(datafile, format, 0, 10);
found = [results([results.detected]).prn];
fprintf('Detected PRNs: %s\n', mat2str(found));
