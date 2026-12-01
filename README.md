# GPS_Reciever_Project
Group project for ECE 4710 at UVA

## Jaden: Satellite position and clock correction

MATLAB functions for task 5 are in [`position/`](position):

- `satellite_position(eph, transmit_tow)` calculates a satellite ECEF position and
  satellite-clock correction from a complete ephemeris struct.
- `load_tutorial_ephemeris(frames_file)` merges subframes 1–3 from
  `tutorial_data/230914_gpsFrames.json`.
- `test_satellite_position.m` compares computed positions with the tutorial's
  `230914_gpsPositions.json`.

Run from MATLAB:

```matlab
cd position
test_satellite_position
```

The test reports mean, 95th-percentile, and maximum position error. The
current pass target is less than 150 m.
