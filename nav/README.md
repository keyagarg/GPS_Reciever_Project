# nav/ — navigation message decoder (tasks #10 and #11)

Turns 1 ms prompt correlator values from tracking into subframes, GPS time
and an ephemeris that `position/satellite_position.m` can use.
No toolbox or GPS library functions are used.

```matlab
nav = nav_decode(prompt, prn);      % prompt: 1 ms prompt values (complex or real I)
nav.subframes                       % ID, tow, t_start, start_ms for each good subframe
nav.eph                             % ephemeris struct, [] until subframes 1-3 are seen
[xyz, dt] = satellite_position(nav.eph, t);
```

| File | What it does |
|---|---|
| `nav_decode.m` | The decoder: bit sync, preamble search (either polarity), parity check, TOW and subframe ID, subframe 1-3 parameters, joining them into one ephemeris, sanity checks. Each step is a local function in the file. |
| `nav_encode.m` | The reverse, for synthetic data (task #4): ephemeris to transmitted bits. `nav_decode(bits, prn, 'bits')` reads them back. |
| `nav_spec.m` | The message format from IS-GPS-200: preamble, parity equations (20.3.5.2), and the bit positions and scale factors (Tables 20-I, 20-III). Shared by the decoder and the encoder. |
| `test_nav.m` | All tests. Run `test_nav` from this folder. |
| `test_data/` | Real 1 ms prompt I for 11 satellites, and the tutorial's decode of it. |

**Time.** `tow` is the 17-bit count in the HOW word, same as the tutorial.
`tow*6` is GPS time of week at the start of the *next* subframe, so a
subframe starts at `t_start = (tow-1)*6` seconds. `start_ms` is the prompt
sample where that subframe's first bit begins; the pseudorange step (#12)
pairs the two.

**Tests** (`test_nav`, all pass in Octave 8.4):

* Parity: encoded subframes decode, upside-down bits still decode, and flipping any one of 300 bits gets that subframe rejected.
* Synthetic: the tutorial's ephemerides for all 11 satellites → bits → noisy 1 ms prompt (random start, random sign, a dropped ms) → decoder. Every value comes back exactly; TOW rises 6 s per subframe.
* Real data: prompt I from the tutorial's 24 s recording (made by running the tutorial's own tracking, `test_data/make_prompt_fixtures.py`, since our tracking #9 is not done). All 11 satellites decode subframes 3 and 4; 4 of them also subframe 2. Values equal the tutorial's Python decoder and `230914_gpsFrames.json`. Subframe 1 is not in those 24 s.
