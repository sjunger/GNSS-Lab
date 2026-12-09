# Stage 4 – Position

> Since stage 6C, `gnsslab pos` uses a Kalman filter with carrier smoothing by
> default. `--solver ls --no-smoothing --no-velocity` gives exactly the
> single-epoch solution described here ([stage 6C](stage6_accuracy.md)).

## Theory in brief

**Pseudorange.** The tracking (stage 2) delivers, for every code period, the
sample at which it arrives. The navigation message (stage 3) delivers the
transmit time by the satellite clock for one of these code periods. Every
code period lasts exactly 1 ms of satellite time. So for every sample it is
known which satellite time t_SV is arriving. Between two code starts the time
is interpolated linearly, which gives centimetre resolution.

At a common reception time (epoch) the following holds for every satellite:

```
ρ = c·(t_rx − t_SV) = |r_sat − r_rx| + b − c·Δt_SV + I + T
```

| Quantity | Meaning | Source |
|---|---|---|
| r_sat | satellite position at transmit time | ephemeris, IS-GPS-200 table 20-IV |
| b | receiver clock error in metres | unknown, estimated as well |
| Δt_SV | satellite clock incl. relativity and T_GD | subframe 1 (stage 3) |
| I | ionosphere, 2 … 30 m | Klobuchar model (subframe 4, page 18) |
| T | troposphere, 2.5 m at zenith, ≈ 25 m at 5° | 2.47 m / (sin E + 0.0121) |

Then there is the Sagnac effect. While the signal travels for ≈ 70 ms, the
Earth turns a little further. The satellite position is therefore rotated by
ω_E·travel time, which amounts to up to 30 m.

**Solution.** Four unknowns (x, y, z, b), so at least 4 satellites are
needed. The solution is linearised least squares (Gauss-Newton), starting at
the centre of the Earth, converging after 5 to 7 steps. Satellites below the
elevation mask are rejected. With more than 4 satellites a gross outlier
(residual > 300 m) is removed.

**DOP.** (HᵀH)⁻¹ describes how strongly measurement errors enter the
position. The diagonal is evaluated in the local east-north-up frame:

| Value | refers to |
|---|---|
| HDOP | horizontal |
| VDOP | height |
| PDOP | 3D |
| TDOP | clock |
| GDOP | everything together |

If all satellites are on one side of the sky, the DOP becomes large.

**Receiver clock.** The receiver time is set arbitrarily at the start, 70 ms
after the earliest transmit time. The solution determines the true error. Its
change over time is the rate error of the crystal (drift in ppm).

**Doppler check.** With a known position the Doppler of every satellite
follows from its orbit. The measured carrier frequencies deviate from it by
−ε·f_L1, where ε is the crystal error of the receiver, the same for all
satellites. If this ε agrees with the clock drift from the pseudoranges,
position, orbits, code measurement and carrier measurement fit together. The
two paths are independent of each other.

**Plausibility check.** It checks:

- the distance to the centre of the reference locator (default JO31jf) and
  whether the position lies within the square,
- the height,
- the residuals,
- the PDOP,
- the clock drift,
- the Doppler check.

**Locator.** Maidenhead with 8 characters, the last two digits ≈ 580 m × 460 m.

## Result with `gps_l1_60s.bin` (60 s, 09.12.2026, 14:55 UTC)

```
Position (mean over 59 epochs):
  latitude 51.227728°  longitude 6.792852°  height 99.8 m above the ellipsoid
  locator JO31jf54
  spread east 6.5 m, north 8.2 m, up 11.1 m
  DOP: GDOP 4.4  PDOP 3.7  HDOP 2.8  VDOP 2.5  TDOP 2.3
  time: 2026-12-09 14:55:17 GPS = 2026-12-09 14:54:59 UTC
  receiver clock: drift +0.354 ppm

Doppler check: all 5 satellites −544.1 ± 0.1 Hz → crystal +0.345 ppm

  ✓ distance to the centre of JO31jf: 0.18 km (inside the square)
  ✓ height 100 m above the ellipsoid
  ✓ residuals (RMS) 1.6 m
  ✓ PDOP 3.7
  ✓ receiver clock drift +0.354 ppm
  ✓ Doppler check: deviation from the clock drift 0.008 ppm
```

* **Satellites:** PRN 18, 26, 28, 31 and 32 with a complete ephemeris.
  PRN 29 (29.6 dB-Hz) had parity errors; subframes 1 and 3 are missing.
* **Geometry:** the satellites are between azimuth 175° and 301°, that is the
  window towards SW/W/NW. PDOP 3.7 is decent for that.
* **Height:** the height above the ellipsoid contains the geoid undulation,
  about +47 m on the Lower Rhine. 100 m above the ellipsoid therefore means
  about 53 m above sea level, with a spread of ±11 m.
* **Residuals:** with 5 satellites and 4 unknowns there is only one redundant
  measurement. All residuals therefore move together and pass through zero at
  the same time.
* **Two independent paths:** clock drift from the code measurement
  (+0.354 ppm) and crystal error from the carrier (+0.345 ppm) agree to
  0.01 ppm.
* **Acquisition estimate:** the offset estimated by the acquisition (median
  of the Dopplers, ≈ +970 Hz) was off by ≈ 1.5 kHz. That is exactly what it
  warns about (“±1–2 kHz”). Only the position gives the true value, −544 Hz.
* **Ionosphere:** page 18 was not among the 60 s, it comes only every
  12.5 minutes. Klobuchar is therefore computed with default values. Without
  atmosphere correction the solution moves by ≈ 17 m, mostly in height.

## Command line

```bash
gnsslab pos ~/gps_l1_60s.bin                                   # searches, tracks, decodes, solves
gnsslab pos ~/gps_l1_60s.bin --tracks results/tracks60.npz     # existing tracks
gnsslab pos ~/gps_l1_60s.bin --json results/pos.json --save results/pos.png
```

| Option | Meaning |
|---|---|
| `--interval` | epoch interval, default 1 s |
| `--mask` | elevation mask, default 5° |
| `--no-iono` | without ionosphere correction |
| `--no-tropo` | without troposphere correction |
| `--reference` | locator for the check, `''` switches it off |

The tracking and search options apply as for `gnsslab track`.

The plot shows:

* the position cloud relative to the mean with direction and distance to the
  locator centre,
* the sky view,
* DOP and number of satellites,
* the residuals per satellite.

**Staged satellite search:** if the fast search (20 ms) finds fewer than
4 satellites, it automatically searches again with 200 ms integration, which
is 10 dB more sensitive. With `gps_l1_60s.bin` the fast search found only
PRN 32, the staged one all 6. Switch it off with `--long-ms 0`.

## User interface

Tab **5 · Position**:

* **Result:** coordinates, locator, height, spread, DOP, GPS and UTC time,
  clock drift and the plausibility check with ✓/✗.
* **Plots:** sky view, position cloud and residuals.
* **Settings:** epoch interval, elevation mask, reference locator and
  atmosphere corrections.

Missing steps (search, tracking, navigation data) run automatically first.
“Save result …” writes a JSON file with all epochs.

## Synthetic tests

`position.scenario_from_orbits()` generates a signal that matches a receiver
at a freely chosen location and the example ephemerides. For every visible
satellite the course of the received satellite time is computed, including
travel time, Earth rotation, satellite clock, ionosphere and troposphere. From
this follow code phase, Doppler, Doppler rate, bit position and transmit time
of the first bit for the generator.

`tests/test_position.py` checks:

* **Coordinates and locator:** round trip ECEF ↔ geographic, locator in both
  directions (JO31jf, JN58td, QF56).
* **Corrections:** order of magnitude of Klobuchar (day/night, elevation) and
  troposphere.
* **Least squares:** exactly computed measurements give back the position
  (< 5 cm) and the clock. The DOP is recomputed independently. Without
  atmosphere correction an error of a few metres remains.
* **Outlier and mask:** a satellite disturbed by 900 m is rejected, low
  satellites fall below the elevation mask.
* **End to end:** generate a signal (5 satellites, 21.5 s), track, decode,
  solve. The position is correct to < 5 m, clock drift and Doppler check give
  the configured crystal error of 0.5 ppm to 0.01 ppm, all checks pass. The
  same also runs via the command line.
