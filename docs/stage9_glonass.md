# Stage 9 – GLONASS L1OF

GLONASS sends its open L1 signal (L1OF) not on one carrier but on 14
frequency channels (FDMA) between 1598.0625 and 1605.375 MHz. All
satellites use the same 511-chip code; they are told apart by their
frequency. This stage receives the band on its own, decodes the navigation
message and computes a **GLONASS-only position** – from a file and live.

| Step | Content | Status |
|---|---|---|
| 1 | Signal: channels, code, test signal generator | done |
| 2 | Acquisition per channel, tracking with the meander | done |
| 3 | Navigation message: time marks, relative code, Hamming code, strings 1–5 | done |
| 4 | Orbit (Runge-Kutta in PZ-90.02), clock, GLONASS time → GPS time | done |
| 5 | Position, live operation, user interface, command line | done |
| 6 | Test with real signals at the antenna | open |

Only synthetic signals have been processed so far. A recording at the
antenna is the next step (see [Real signals](#real-signals)).

## Why a band of its own

The HackRF covers at most 20 MHz. A recording around L1 (1575.42 MHz) or the
wideband recording for L1 and B1I (1568.259 MHz, stage 7) does not reach
1598–1606 MHz. GLONASS therefore gets its own recording:

| | Value |
|---|---|
| Centre frequency | 1601.71875 MHz (between channels −1 and 0) |
| Sample rate | 10 MS/s (all channels ±3.7 MHz plus the main lobe ±0.511 MHz) |
| Baseband filter | 9 MHz |
| Data rate | 20 MB/s (int8) |

GPS and GLONASS at the same time would need a second HackRF (see the README,
*Planned and possible extensions*); with one HackRF the position is
GLONASS-only.

## Signal (ICD sections 3.3.1–3.3.2)

| Quantity | Value |
|---|---|
| Carrier of channel k | 1602 MHz + k × 562.5 kHz, k = −7 … +6 |
| Code | m-sequence of 511 chips, 0.511 Mchip/s, 1 ms; generator 1 + X⁵ + X⁹, output of the 7th stage, start state all ones |
| Data | 50 bit/s in relative (differential) code, each 20-ms bit XOR a 100-Hz meander (10 ms + 10 ms) |
| String | 2 s: 85 bits (1.7 s), then the time mark (30 chips of 10 ms, 0.3 s) |
| Frame / superframe | 15 strings = 30 s / 5 frames = 2.5 min |

In GNSS-Lab a GLONASS channel is addressed by its **channel id k + 8
(1 … 14)** and named `R-07` … `R+06` after k. Antipodal satellites (same
orbital plane, 180° apart) share a channel; they are never visible at the
same time. The orbital slot (1–24) comes from string 4.

The code was checked against the ICD: it starts with 111111100 and has 256
ones.

## Acquisition and tracking

**Search.** The code replica is the same for all channels; the channel's
offset from the band centre is added to the Doppler grid
(`acquisition.correlate_for`). Each channel is searched on its own carrier,
and the code Doppler uses only the true Doppler, not the channel offset. All
other parts of the search (offset estimate, plausibility, refinement) work
as for GPS.

**Tracking** (`glotracking.GlonassTracker`) is the GPS channel with three
changes:

- The samples are first shifted by the channel offset (`ShiftedSource`).
  The phase is computed from the absolute sample number, so blocks join
  without a seam.
- 511 chips at 0.511 Mchip/s, carrier of the channel.
- The **meander** plays the role of a secondary code: +1 for 10 ms, −1 for
  10 ms. The bit start is found from the sign changes (`meander_boundary`):
  the meander changes sign in the middle of every bit, the data only at some
  bit starts. Coherent sums are at most 10 ms long.

## Navigation message (`gnav.py`, ICD section 4)

1. **Symbols.** The tracker delivers 10-ms sums; the meander is put back, so
   that the time mark can be found as sent.
2. **Time marks.** Correlation with the 30-chip sequence
   111110001101110101000010010110 finds the end of every string; the 170
   symbols before it are its data.
3. **Bits.** The difference of the two halves of a bit removes the meander;
   the relative code (b = d_t ⊕ d_(t−1)) removes the data inversion – the
   sign of the carrier loop does not matter.
4. **Hamming code** (ICD 4.7): check bits β1…β8 over bits 9–85. A single
   wrong bit is corrected, two wrong bits erase the string. The tests check
   every one of the 77 data bits.
5. **Words** are sign and magnitude (MSB = sign), not two's complement.

Strings used:

| String | Content |
|---|---|
| 1 | tk (start of the frame: hours, minutes, 30 s), x, ẋ, ẍ |
| 2 | Bn (health), tb (reference time, 15-min steps), y, ẏ, ÿ |
| 3 | γn (relative frequency offset), ln, z, ż, z̈ |
| 4 | τn (clock), Δτn, En (age), NT (day in the 4-year interval), n (slot) |
| 5 | NA, τc, N4 (4-year interval since 1996), τGPS |
| 6–15 | almanac – not used yet |

A complete set needs strings 1–5 of one frame (10 s); depending on the
starting point up to 40 s pass. Recordings of 40 s or more are safe.

**Time.** GLONASS time is UTC(SU) + 3 h, with leap seconds like UTC. The
first data bit of every string starts on an even second; string m begins
2(m − 1) s after tk. With the day from NT and N4, GNSS-Lab gets a full date
and converts it to GPS week and second: GPS = GLONASS − 3 h + (GPS − UTC).
L1OF does not broadcast GPS − UTC; GNSS-Lab takes it from another system if
available, otherwise 18 s.

## Orbit and clock

GLONASS broadcasts no Kepler elements but a **state vector** in PZ-90.02 at
tb: position, velocity and the lunar-solar acceleration. GNSS-Lab integrates
the equations of motion of ICD appendix A.3.1.2 (central field, J2, rotating
frame, lunar-solar acceleration constant) with 4th-order Runge-Kutta in
60-s steps. A state vector is good for about ±15 min. The difference
PZ-90.11 – WGS 84 (a few centimetres) is ignored.

Clock: GLONASS time = t_SV + τn − γn (t_SV − tb). In the GPS convention
Δt_SV = −τn + γn (t − tb). τc (GLONASS – UTC(SU)) and τGPS are left to the
receiver clock, because the solution is GLONASS-only.

## Position

The measurement model is that of GPS, with three differences:

- Wavelength per channel (Doppler, carrier smoothing).
- Klobuchar delay scaled by (1575.42 MHz / f_channel)².
- In a mixed solution (not possible with one HackRF) GLONASS would get its
  own receiver bias (`isb_glo_m`), as Galileo and BeiDou do.

Synthetic results (orbit-consistent scenario, 10 MS/s):

| Case | Result |
|---|---|
| 7 satellites, 16 s, Kalman filter (`gnsslab pos --system glonass`) | 0.35 m from the true position, residuals 0.5 m RMS, clock drift exactly the simulated +0.500 ppm |
| 8 satellites, 13 s, single epochs without smoothing | 1.5–6 m |
| 5 satellites | PDOP 65 – useless; GLONASS needs a good geometry like any system |
| Live replay (`gnsslab live --system glonass --file …`) | first position after 14.8 s |

## Usage

```bash
# synthetic band file (file only – never transmit)
gnsslab synth glo.bin --glonass --locator JN58 --fs 10M --duration 40
gnsslab acq glo.bin --system glonass
gnsslab nav glo.bin --system glonass
gnsslab pos glo.bin --system glonass

# recording at the antenna (receive only): 10 MS/s at 1601.71875 MHz, 9 MHz filter
gnsslab record glo_60s.bin --glonass --duration 60
gnsslab pos glo_60s.bin --system glonass

# live with the HackRF, GLONASS alone
gnsslab live --system glonass
```

Without `--fs` the commands take the sample rate from `NAME.rec.json`
(`record`) or `NAME.json` (`synth`). In the user interface choose
**GLONASS (own band)** as system (tabs 2–4 and live); for a recording set
the row at the top to 10 MS/s and 1601.71875 MHz.

## Real signals

Points to watch at the first recording:

- **Antenna band.** The antenna used here is specified for 1561–1602 MHz.
  Channels −7 … 0 (1598.06–1602.0 MHz) lie inside, channels +1 … +6
  (1602.56–1605.38 MHz) at or beyond its upper edge and may arrive weaker.
- **Compute load.** At 10 MS/s every channel processes 2.5 times more
  samples than at 4 MS/s. The replay at full speed used about one core;
  whether live operation keeps up in real time is part of the test.
- **Inter-channel bias.** Real receivers see a few nanoseconds of different
  group delay per frequency channel (HackRF filter). Synthetic signals do not
  have this. Residuals sorted by channel will show it.

## Sources

- GLONASS Interface Control Document, Navigational radiosignal in bands L1,
  L2, Edition 5.1, Russian Institute of Space Device Engineering, Moscow
  2008 – signal, strings, Hamming code, tables 4.5–4.11, appendix A.3. See
  [references](references.md).
