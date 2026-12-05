ECE 4710 GPS Receiver Project (UVA, Fall 2026)
Kenny Duong
Jaden Frimpong
Keya Garg
Alex Taylor

A GPS L1 C/A receiver written in MATLAB for the ADALM-Pluto SDR with an
active GPS antenna and bias tee. It goes from raw samples to a position
fix and compares it with a phone GPS fix. Only base MATLAB math is used
for the receiver (FFT, matrix solves); no GPS toolbox functions.

MAIN FILE
---------
gps_receiver.m  -  run this. It asks:
  [1] Full suite: record with the Pluto SDR, then process the recording
      (asks for recording length, RX gain and the phone's lat/lon), or
  [2] Processing only: process an existing recording (asks for the path
      to the .bin file).
It asks for the sample rate if the recording has no _info.mat, and for
the phone's lat/lon if they are not known yet (blank skips validation).
It then runs the stages below and prints a summary after each one. Every
figure is made by a helper function, shown on screen and saved as a PNG
in a folder <recording name>_results/ next to the recording. For the
per-satellite figures, only the strongest satellite's acquisition surface
and the first locked satellite's tracking plot are shown; the rest are
saved only:
  stage1_<name>_spectrum.png        recording spectrum
  stage2_<name>_ca_correlation.png  C/A auto- and cross-correlation
  stage3_<name>_acq_metrics.png     acquisition metric per PRN
  acq_plots/                        acquisition surface per detected PRN
  track_plots/                      prompt I/Q, carrier, code per PRN (+ CSV)
  stage5_<name>_nav_bits.png        navigation bits with subframe starts
  stage6_<name>_sat_positions.png   satellites and receiver in 3-D (ECEF)
  pr_plots/                         pseudoranges and LS residuals (+ CSV)
  stage8_<name>_position_map.png    map of every fix, the mean fix and
                                    the phone fix (if given)

FILES
-----
gps_receiver.m   Guided main script (the stages, printing and figures).
gps_helpers.m    Every receiver function, grouped by stage. Calling
                 H = gps_helpers() returns a struct of function handles,
                 e.g. H.gps_acquire(...).
README.txt       This file.
example_results/ Output of our Dec 5 recording (Thornton Hall, 180 s):
                 pseudorange plot/CSV/MAT, 3-D satellite figure and the
                 position map (Octave fallback, without the basemap).

STAGES AND FUNCTIONS (sections of gps_helpers.m)
------------------------------------------------
1 Record / load     record_gps_data   Pluto capture at 2.048 MS/s, int16
                                      I/Q .bin + _info.mat (settings,
                                      phone fix, dropped frames, peak)
                    load_gps_data     Reads any part of a recording
                    plot_spectrum     Recording spectrum figure
2 C/A code          ca_code           C/A Gold code, PRN 1-32 (G1/G2)
                    ca_sample         C/A code sampled at any rate
                    plot_ca_correlation  Auto/cross-correlation figure
3 Acquisition       acq_search        FFT correlation, code phase x Doppler
                    gps_acquire       Wide then narrow search on a file,
                    gps_acquire_samples  saves an acquisition surface per PRN
                    plot_acq_metrics  Acquisition metric bar chart
4 Tracking          track_channel     Early/prompt/late DLL + FLL -> Costas PLL
                    gps_track         Tracks all detected satellites, bit
                                      sync, lock check, plots + CSV per PRN
5 Navigation decode nav_parity        Word parity (IS-GPS-200)
                    nav_subframe      Decodes one 300-bit subframe
                    nav_decode        Finds all valid subframes
                    nav_ephemeris     Ephemeris from subframes 1-3
                    plot_nav_bits     Nav bits of the best satellite, with
                                      subframe starts and the preamble
6 Satellite position sat_pos_time     ECEF position + clock correction
  and clock                           (polynomial, relativistic, TGD)
                    plot_sat_positions  3-D figure of satellites + receiver
7 Pseudoranges      gps_pseudoranges  Transmit times, common receive time,
                                      Earth rotation, pseudoranges, plots
8 Position solution gps_ls_check      Least squares x/y/z + clock bias,
                                      ECEF -> lat/lon/height
                    sky_summary       Satellite elevation/azimuth and DOP
                    plot_position_map Map of all fixes, mean fix and phone
                                      fix; shown with or without a phone fix
9 Validation        validate_position Distance to the phone fix, PASS if
                                      < 100 m (printed; skipped if no phone fix)
Plot utility        save_png          Saves a figure as PNG (used by all plots)

REQUIREMENTS
------------
MATLAB R2019b or newer. Recording (option 1) needs the Communications
Toolbox Support Package for ADALM-PLUTO Radio, and pwelch (Signal
Processing Toolbox) for the recording spectrum. The map uses
geoplot with an internet basemap; without it a plain lat/lon plot is shown.

NOTES
-----
- Recordings are about 1.5 GB for 180 s.
- Record at least ~65 s: tracking uses 60 s per satellite after skipping
  the first 2 s, which is needed to collect subframes 1-3 (ephemeris).
- Processing a 180 s recording can take several minutes (tracking dominates).
