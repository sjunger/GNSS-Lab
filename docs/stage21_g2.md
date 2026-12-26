# Stage 21 – GLONASS L2OF (G2)

The second open FDMA signal of GLONASS, around 1246 MHz. Source: **GLONASS ICD,
Navigational radiosignal in bands L1, L2, Edition 5.1** (Moscow 2008), sections
3.2–3.3 and 4.4.

**Checked with a real recording (26 December 2026): four satellites and a
position – and with a live run of 10 minutes the same day (three satellites, so no
position live yet).**

| Step | Content | Status |
|---|---|---|
| 1 | Carriers, test signal generator | done |
| 2 | Acquisition, tracking | done (synthetic) |
| 3 | Strings, clock with Δτn, position, command line | done (synthetic) |
| 4 | Live operation, gap search, user interface, guard pair G1–G2 | done (synthetic) |
| 5 | Real recording | done (26 December 2026) |
| 6 | Live run with the HackRF | done (26 December 2026), three satellites: position live still open |

Synthetic test signals are only ever written to files, never transmitted.

```bash
gnsslab record g2.bin --band g2 --duration 120       # multi-band antenna needed
gnsslab pos g2.bin --system g2
gnsslab live --system g2
gnsslab synth test.bin --g2 --locator JN58 --duration 40 --count 6 --fs 10M
```

In the user interface: system *G2 band: GLONASS L2OF* in tabs 2 to 6, also for
the second HackRF. Satellites are shown by frequency channel, e.g. R+03 G2.

## Signal (`g2.py`)

Ranging code (511 chips at 0.511 Mchip/s), meander, time mark and strings are those
of L1OF ([stage 9](stage9_glonass.md)). Only the carriers differ:

    f_k = 1246 MHz + k · 437.5 kHz,   k = −7 … +6

which is 7/9 of the L1 carrier in every channel. The channels span 1242.94 to
1248.63 MHz. The recording is centred on 1245.78125 MHz, halfway between channels
−1 and 0, so the DC line of the HackRF falls between two channels. It takes
10 MS/s with a 9 MHz filter, as on G1.

## Clock

The L2 signal leaves the satellite later than the L1 signal by Δτn = t_f2 − t_f1
(string 4, a few nanoseconds). The satellite clock τn refers to L1, so on G2

    Δt_SV = −τn − Δτn + γn · (t − tb)

The synthetic signals are made with the same formula; its sign follows from the
definition in the ICD. The real values (−4 to +5 ns, about 1 m) are too small to
confirm it with the recording below.

The ionospheric delay is 1.65 times that on L1; it is scaled per channel.

## Position, live, guard

G2 has a bias of its own against GPS (`isb_g2_m`); alone in its band it is the
reference and none is estimated. Live, the band has its own HackRF reading process
from the start. The gap search uses each channel at its offset, as on G1.

With two HackRFs on G1 and G2 the guard compares the same satellite on both bands
([stage 16](stage16_two_hackrfs.md)). The pair is found by the frequency channel:
two satellites share one, but they stand on opposite sides of the Earth.

## Real recording (26 December 2026)

120 s at a window with the SPK6618H, 10 MS/s, no overruns, no gaps found.

| Satellite | C/N0 | Elevation | Strings |
|---|---|---|---|
| R-01 G2 | 39 dB-Hz | 22° | 58, no error |
| R-02 G2 | 36 dB-Hz | 28° | 58, no error |
| R+03 G2 | 36 dB-Hz | 22° | 58, no error |
| R-07 G2 | 31 dB-Hz | 9° | about 45 |
| R+01 G2 | 29 dB-Hz | – | seen, not tracked |

Position in all 120 epochs: 21 m horizontally from the reference (median, 95 % within
54 m) and 53 m too low, at PDOP 12: all four satellites stand in the west and north.
With the place known, the ranges of the three strong ones agree within 5 m. Orbit and
carrier agree to 0.4 Hz. It is the first GLONASS position of GNSS-Lab from real signals.

The recording led to three corrections, which apply to G1 as well:

- **Bit start of weak signals.** The middle of the bits had to show four times as many
  sign changes as any other position. At 30 dB-Hz it reaches only three times, so R-07
  was given up after 3 s. Now a statistically clear lead is enough (simulation: found in
  96 % at 30 dB-Hz, never wrong, never in noise).
- **False strings.** The relative code turns one wrong symbol into two wrong bits. The
  Hamming code then "corrects" a third one or notices nothing; R-07 got an orbit of
  36 782 km radius and there was no position. Corrections are now taken only at the first
  data bit, and strings with two doubtful bits are dropped (false strings in noise: from
  up to 9.5 % to below 0.1 %).
- **Orbit check.** Radius and speed of an ephemeris must fit a GLONASS orbit.

## Live run (26 December 2026, 10 min)

Nothing dropped, no data gap, compute load 59 % of one core on average, no finding of the
guard. R-02 and R+03 were found after 3 s and had their ephemerides after 23 s; R+06 came
after 137 s. All three were held to the end (31 to 43 dB-Hz). There was no fourth
satellite, hence no position: by the almanac five more stood above the horizon
(R-03 at 70°, R+05 at 60°, R-04 at 34–38°, R+04 at 25°, R-07 at 20°). Four of them were on the
side away from the window, R-07 at its edge. `gnsslab sky --system g2 --azimuth …` now tells
beforehand when four satellites stand in front of the window.

The run also brought a wrong almanac: slot 15 with a period 76 min too long and an
inclination of 51°. Almanacs whose period or inclination do not fit GLONASS are now dropped.

R+06 (32 dB-Hz) was found five times before and dropped each time by the check in the
current signal, which took only 40 ms; that cost about 110 s. G1 and G2 are now checked over
200 ms. In the recording this confirms R-07 (31 dB-Hz) in 78 of 78 tries instead of 4, and
none of 312 tries on empty channels. Not yet seen live.

## Tests

`tests/test_g2.py`: carriers, clock, search over all 14 channels, position from a
file, live, gap search, live gap. `tests/test_gui.py`: tabs 2–4 and 6.
