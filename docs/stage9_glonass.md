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
| 6 | Real signals: search, tracking, strings, ephemeris, almanac, time | done |
| 7 | Almanac (strings 6–15) and search prediction per channel | done |
| 8 | Hot start: time from any string with the computer clock, ephemeris cache | done |
| 9 | τGPS, inter-channel bias diagnosis | done |
| 10 | GLONASS-only position from real signals | open – needs ≥ 4 visible satellites |

The first recording at the antenna (through a window) showed three GLONASS
satellites and decoded them without a single bit error – see
[Real signals](#real-signals). A position needs one more.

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
| 6–15 | almanac: five satellites per frame, two strings each |

A complete set needs strings 1–5 of one frame (10 s); depending on the
starting point up to 40 s pass. Recordings of 40 s or more are safe.

**Time.** GLONASS time is UTC(SU) + 3 h, with leap seconds like UTC. The
first data bit of every string starts on an even second; string m begins
2(m − 1) s after tk. With the day from NT and N4, GNSS-Lab gets a full date
and converts it to GPS week and second: GPS = GLONASS − 3 h + (GPS − UTC).
L1OF does not broadcast GPS − UTC; GNSS-Lab takes it from another system if
available, otherwise 18 s.

## Almanac and search prediction

Strings 6–15 carry the almanac of all 24 satellites, five per frame (frame f:
slots 5f − 4 … 5f; frame 5 only four, its strings 14/15 carry B1, B2 and the
leap second notice KP). One satellite takes an even and the following odd
string (table 4.11):

| Even string | Odd string |
|---|---|
| Cn (healthy), Mn (type), nA (slot), τnA, λnA (node longitude), ΔinA, εnA | ωnA, tλnA (node passage), ΔTnA, ΔṪnA, HnA (channel), ln |

A pair is taken only if its slot fits its position in the frame; that also
rejects the strings 14/15 of frame 5. Channels −7 … −1 are coded as 25 … 31
(table 4.10). The almanac orbit (`gnav.almanac_position`) follows ICD
A.3.2.2 without the periodic J2 terms: node passage of the current
revolution with ΔT and ΔṪ, node longitude with the secular J2 drift, Kepler
motion from the node. Real signals: **2.2 km** from the ephemeris position –
far better than the elevation prediction needs.

The almanacs are stored by orbital slot (`position.GLO_SLOT_ID + n`) with
those of the other systems and in the ephemeris cache. Live, a frequency
channel is skipped in the search only if *both* satellites that share it
(antipodal, same plane) are below the horizon; channels without an almanac
are searched.

## Hot start

The time of the strings comes from tk in string 1 – up to 30 s after the
start. But string m always starts 2(m − 1) s after a frame start, and frames
start every 30 s of GLONASS time. If the computer clock is known to a few
seconds (live: the clock at the first sample; replay: `NAME.rec.json` of
`gnsslab record`), it picks the right frame, and **every** string gives the
time (`LiveReceiver._glonass_clock_mark`; more than 10 s off: no guess).
Together with an ephemeris from the cache (GLONASS: only within ±15 min of
tb) a channel is ready after the first time mark. Real recording: all three
channels ready after **4.3 s** instead of about 30 s; the time from the clock
agreed exactly with the one from string 1.

## Orbit and clock

GLONASS broadcasts no Kepler elements but a **state vector** in PZ-90.02 at
tb: position, velocity and the lunar-solar acceleration. GNSS-Lab integrates
the equations of motion of ICD appendix A.3.1.2 (central field, J2, rotating
frame, lunar-solar acceleration constant) with 4th-order Runge-Kutta in
60-s steps. A state vector is good for about ±15 min. The difference
PZ-90.11 – WGS 84 (a few centimetres) is ignored.

Clock: GLONASS time = t_SV + τn − γn (t_SV − tb). In the GPS convention
Δt_SV = −τn + γn (t − tb).

System times (string 5): T_GPS − T_GL = ΔT + τGPS, with ΔT the whole hours
and leap seconds and τGPS the fraction (real: +9.3 ns). GNSS-Lab adds τGPS
to the GLONASS time marks, so that a later GPS + GLONASS solution needs no
time offset in its receiver bias. τc (GLONASS time − UTC(SU), real: +0.5 ns)
is shown by `gnsslab nav`.

## Position

The measurement model is that of GPS, with three differences:

- Wavelength per channel (Doppler, carrier smoothing).
- Klobuchar delay scaled by (1575.42 MHz / f_channel)².
- In a mixed solution (not possible with one HackRF) GLONASS would get its
  own receiver bias (`isb_glo_m`), as Galileo and BeiDou do.

**Inter-channel bias.** Each frequency channel passes the receiver's
filters at another frequency and so with a slightly different group delay.
`gnsslab pos` shows the mean residual per channel and a straight line over
the channel number k (m per channel; `position.glonass_channel_bias`). It is
a diagnosis, not a correction: a constant part goes into the clock, the rest
partly into the position. Synthetic signals have no such bias; the real one
can only be seen with ≥ 5 satellites on ≥ 3 channels.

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

First recording, 12 December 2026: 60 s, antenna behind a window, default
gains (LNA 32 dB, VGA 30 dB), level −31.5 dBFS.

| Check | Result |
|---|---|
| Search (200 ms) | R-02 and R+02 at about 42 dB-Hz, R-01 at 32 dB-Hz |
| Tracking | all three 60 s in PLL |
| Strings | 14 per channel, all passed the Hamming check, none needed a correction |
| Slot ↔ channel | 9 ↔ −2, 16 ↔ −1, 20 ↔ +2, and from the almanac 12 … 19 – as in the published constellation |
| Time | first string start 19:31:32 GPS; computer clock at the start + 2.17 s gives 19:31:32.0 |
| Day | NT 1077 in N4 = 8 → 12 December 2026 |
| Orbit | radius 25 470 … 25 503 km; tb 22:45 Moscow time, 14 min after the recording |
| Doppler | measured minus orbit −537, −547, −543 Hz on all three channels – the common oscillator offset (+0.34 ppm, the stored drift was +0.349 ppm) |
| Almanac | 9 satellites; position 2.2 km from the ephemeris |

Points still open or seen:

- **Number of satellites.** Through the window only three GLONASS
  satellites were found – one short of a position. A recording outdoors or
  at a better time is the next step.
- **Antenna band.** The antenna used here is specified for 1561–1602 MHz.
  R+02 (1603.1 MHz) arrived as strong as R-02, so the upper edge is not a
  hard limit; channels +4 … +6 were not visible to compare.
- **Spectral line at 1600.000 MHz** (−1718.8 kHz from the centre, 25 dB):
  the guard reports it for some seconds. Exactly 1600 MHz suggests a
  harmonic of the HackRF's or the computer's clocks, not an outside signal.
- **Compute load.** A search over all 14 channels at 10 MS/s with 200 ms
  takes about 20 s (in its own process); tracking three channels is no
  problem. Live operation in real time with 8 or more channels is still to
  be tested.

### Second recording (17 December 2026)

120 s with the SparkFun SPK6618H indoors at a window: again three satellites
(R-03, R-01, R+00; about 36–45 dB-Hz), all with time mark and ephemeris. A
position still lacks the fourth. Started at the beginning of the file, every
channel is lost after 3 s; with `--skip 5000` all three track for about
111 s and are then lost together.

`gnsslab gaps` (band from the centre frequency, or `--band glonass`) finds two
gaps that hackrf_transfer did not report: 1.070 ms at 0.47 s and 5.834 ms
at 113.37 s. Each channel is correlated at its own carrier offset; the
sign changes of the meander (every 10 ms, the bit edges every 20 ms) give
the whole ms. In the filled copy all three satellites track over the full
120 s; the filled copy searched again shows no gap.

**Weak signals (26 December 2026).** The first G2 recording led to three corrections that
apply to G1 as well: the bit start is found down to about 30 dB-Hz, falsely "corrected"
strings are dropped, and every orbit is checked ([stage 21](stage21_g2.md)). The two G1
recordings still give three satellites; a fourth is not visible in them.

| Check | Result |
|---|---|
| synthetic, 10 MS/s, four channels at 40–44 dB-Hz, 5.83 ms missing | found within 1 ms, size exact to 4 samples, 5 whole ms from the meander |
| real recording of 17 Dec 2026 (10 MS/s, 120 s) | gaps at 0.47 s and 113.37 s, all three satellites agree; about 1.5 min of computing |

## Sources

- GLONASS Interface Control Document, Navigational radiosignal in bands L1,
  L2, Edition 5.1, Russian Institute of Space Device Engineering, Moscow
  2008 – signal, strings, Hamming code, tables 4.5–4.11, appendix A.3. See
  [references](references.md).
