# Stage 6B – Galileo E1

Galileo transmits its open signal E1 on the same frequency as GPS L1
(1575.42 MHz). Every recording made for GPS already contains it. Using it
roughly doubles the number of usable satellites, which matters at a window
antenna that sees only part of the sky.

Stage 6B is built in steps. Each step is tested on its own:

| Step | Content | Status |
|---|---|---|
| 1 | Codes, BOC replica, acquisition, synthetic signals | done |
| 2 | Tracking (BOC-aware DLL, pilot PLL, secondary code) | done |
| 3 | I/NAV message (Viterbi, deinterleaving, CRC, ephemerides, GST) | done |
| 4 | Common GPS + Galileo position (system time offset) | done |
| 5 | Live operation and GUI | done |
| 6 | OSNMA (authenticated navigation data) in the guard | done |

## The signal

| | GPS L1 C/A | Galileo E1 OS |
|---|---|---|
| Code length | 1023 chips = 1 ms | 4092 chips = 4 ms |
| Codes | generated (Gold codes) | tables ("memory codes") |
| Modulation | BPSK | BOC(1,1) (actually CBOC) |
| Components | one, with data | E1-B with data, E1-C pilot without data |
| Data | 50 bit/s | 250 symbols/s (I/NAV, convolutionally coded) |
| Pilot | – | secondary code, 25 chips = 100 ms |

**Codes.** The 50 E1-B and 50 E1-C primary codes are published in the
Galileo OS SIS ICD (Annex C) as hex tables. GNSS-Lab stores them in
`gnsslab/resources/galileo_e1_codes.txt`, taken from the open-source receiver
GNSS-SDR (GPL-3.0-or-later). The tests check:

- the first chips against the ICD (E1-B PRN 1 starts with `F5D710`);
- balance (each code has as many +1 as −1);
- cross-correlation of all pairs below 6 %.

**BOC(1,1).** Every chip is multiplied by a square wave: +1 in the first half,
−1 in the second. The spectrum then has two lobes at ±1.023 MHz instead of
one in the centre, and the correlation peak is narrower, with negative side
lobes at ±0.5 chip. The real signal (CBOC) also contains a small component
at 6.138 MHz. At 4 MS/s it lies outside the band, so the replica is plain
BOC(1,1). The HackRF's default baseband filter (about ±1.4 MHz at 4 MS/s)
also cuts the outer half of the two lobes. Together this costs an estimated
1–2 dB.

**Data and pilot.** E1-B and E1-C each carry half of the power. The pilot
has no data. It carries a known 25-chip secondary code instead, so later
it allows long coherent integration and a pure PLL (step 2).

## Acquisition

The PCPS search of stage 1 now accepts:

- other block lengths: one code period, 4 ms for Galileo;
- several replicas whose powers are added: data and pilot.

| Parameter | GPS | Galileo |
|---|---|---|
| Block (coherent) | 1 ms | 4 ms |
| Doppler step | 250 Hz | 125 Hz (4× longer block → finer grid) |
| Default integration | 20 ms | 40 ms (10 blocks) |
| PRNs searched | 1–32 | 1–36 |

The acquisition C/N0 is about 2–3 dB too low for Galileo. The narrow BOC peak
usually falls between two samples (0.26 chip apart at 4 MS/s).

```bash
gnsslab acq recording.bin --system galileo             # 40 ms
gnsslab acq recording.bin --system galileo --ms 200    # more sensitive
gnsslab synth test.bin --count 5 --galileo 4           # synthetic GPS + Galileo (file only)
```

## First real recording

A 2 s recording at the window (9 December 2026, 21:59 UTC) gave:

| System | Found | C/N0 (acquisition) |
|---|---|---|
| GPS | PRN 1, 8, 3, 14 | 40, 35, 32, 30 dB-Hz |
| Galileo | E25, E16 | 40, 35 dB-Hz |

E25 is as strong as the strongest GPS satellite. Both Galileo satellites
are far above the noise: significance 248 and 83, against at most 6.4 for
the other PRNs. This confirms the code tables and the BOC replica on real
signals. At this moment the window sees 6 satellites instead of 4.

## Tracking (step 2)

The Galileo channel (`gnsslab/galtracking.py`) has the same structure as the
GPS channel of stage 2. It uses what the pilot offers:

| | GPS | Galileo |
|---|---|---|
| Code period | 1 ms | 4 ms |
| Pull-in FLL | phase step between 1 ms periods | phase step between 4 ms periods, pilot + data, squared (signs drop out), ±62.5 Hz |
| Synchronisation | bit boundary (20 ms) from phase reversals | secondary code (25 × 4 ms) |
| PLL discriminator | Costas atan(Q/I), 180° ambiguity | pilot atan2(Q, I), no ambiguity |
| Coherent integration | 10 ms (within a bit) | 20 ms (pilot, secondary code removed) |
| DLL | early–late 1 chip | early–late 0.2 chip (BOC side lobes) |

**Secondary code synchronisation.** The pilot carries no data. It does carry
the 25-chip secondary code: one chip per 4 ms period, which flips the sign.
After the FLL has settled (0.25 s), each of the 25 possible alignments is
tried:

1. remove the code;
2. sum 5 periods (20 ms) coherently;
3. add the powers of these sums.

The true alignment adds the periods in phase and is at least 1.5× stronger
than the second best. The decision needs 0.3 s of data. On noise no
alignment wins, and the channel gives up after 3 s.

**Pilot PLL.** With the secondary code removed, the pilot phase is
constant. The PLL therefore uses the four-quadrant discriminator and
integrates over 20 ms. There is no 180° ambiguity: the data symbols have a
fixed sign relative to the pilot (symbol = −sign(I_data), because the pilot
enters the signal with a minus sign). The FLL assist in PLL mode comes from
consecutive 20 ms pilot sums.

**BOC DLL.** Near the peak the BOC(1,1) correlation is R(τ) = 1 − 3|τ|. It is
zero at ±⅓ chip and negative beyond. Early and late sit only ±0.1 chip from
the prompt. The discriminator (|E| − |L|)/(|E| + |L|) is converted to chips
with the factor (2 − 3d)/6 for spacing d.

**C/N0.** It is measured on the pilot with the moments method, plus 3 dB for
the data half.

### Results with synthetic signals

The start values are deliberately off by 20–30 Hz and 0.1 chip
(`tests/test_galileo.py`):

| C/N0 | PLL from | Frequency error | Code error | Correct symbols (raw) |
|---|---|---|---|---|
| 40 dB-Hz | 0.55 s | 0.1 ± 1.2 Hz | 0.001 ± 0.003 chip | 100 % |
| 32 dB-Hz | 0.55 s | – | 0.001 ± 0.008 chip | 99.3 % |
| 28 dB-Hz | 0.55 s | – | – | 94 % |
| 26 dB-Hz | 0.55 s | – | – | 87 % |

The symbol error rates match what theory allows for uncoded symbols of
4 ms. The convolutional code of I/NAV (step 3) corrects them. Below about
26 dB-Hz the secondary code synchronisation fails.

### Real recording

The 2 s recording from 9 December 2026:

| Satellite | Secondary code | PLL from | C/N0 | Lock | Data/pilot amplitude |
|---|---|---|---|---|---|
| E25 | aligned | 0.55 s | 40.8 dB-Hz | 92 % | 1.04 |
| E16 | aligned | 0.55 s | 36.5 dB-Hz | 100 % | 1.07 |

Data and pilot arrive with the same amplitude, as the signal definition
says. This confirms the E1-B data replica as well.

```bash
gnsslab track recording.bin --system galileo --npz galileo.npz
gnsslab trackplot galileo.npz
```

## I/NAV navigation message (step 3)

`gnsslab/inav.py` turns the E1-B symbols into data, one layer at a time.

| Layer | GPS L1 C/A (stage 3) | Galileo E1-B I/NAV |
|---|---|---|
| Rate | 50 bit/s, uncoded | 250 symbols/s, coded at rate 1/2 → 120 bit/s |
| Frame | subframe 6 s, preamble 10001011 | page part 1 s, sync 0101100000 |
| Error protection | Hamming parity per 30-bit word (detects) | convolutional code K = 7 + interleaver (corrects), CRC-24Q per page (detects) |
| Content unit | 10 words per subframe | 128-bit word per page (even + odd part, 2 s) |
| Ephemeris | subframes 1–3 (18 s) | words 1–4 with the same IODnav |
| Time | TOW in every subframe | TOW in words 0, 5, 6 |

The steps for each page part:

1. **Sync.** The 10-symbol pattern repeats every 250 symbols. Correlating
   all 250 positions over the whole recording finds the part boundary and
   the polarity at the same time. The pilot PLL has no 180° ambiguity, so
   the polarity always comes out normal.
   The best position is accepted when it is 1.5 times as strong as the
   second best. A fixed threshold above the mean of the other positions
   (the first version) needed about 30 s of recording: the data words repeat,
   so wrong positions correlate more the longer the recording is. A wrong
   sync cannot do harm, because every page is checked by its CRC.
   Now the first pages are decoded after about 5 s.
2. **Deinterleaving.** The 240 code symbols go back from 8 × 30 into their
   original order.
3. **Viterbi.** The decoder runs over the 64 states of the K = 7 code. It
   uses the soft values (the prompt amplitude normalised by the pilot
   amplitude), not just their signs, and starts and ends in state 0
   because of the 6 tail bits. The result is 120 bits.
4. **Page.** An even part (first bit 0) and the odd part right after it
   (first bit 1) form a page. The CRC-24Q covers 196 bits of both parts.
   Only pages with a correct CRC are used.
5. **Words.** Words 1–4 (ephemeris and clock), 5 (ionosphere, BGD, health,
   week, TOW), 6 (UTC) and 10 (GPS–Galileo time offset) are decoded. Other
   word types are kept as numbers only. These include the almanac (7–9),
   reduced ephemerides (16), Reed–Solomon words (17–20) and spare (63).

**Time.** Galileo System Time counts weeks from GPS week 1024 and has no
leap seconds, just like GPS time. The TOW of a word gives the GST at the
start of the even part of its page. Pages start at **odd** seconds. This
was checked on the real recording below: at the same sample, GPS time and
GST agree within the 6 ms that the longer path from the higher Galileo
orbit explains.

**Ephemeris.** The Kepler model is the same as for GPS, with three
differences:
- μ = 3.986004418 × 10¹⁴ m³/s² instead of the GPS value;
- t0e and t0c are counted in 60 s steps;
- the group delay for E1-only use is BGD(E1, E5b).

`navigation.eccentric_anomaly` now takes μ from the ephemeris when it is
given.

### Synthetic test

The generator transmits a 15-page I/NAV subframe (words 2, 4, 6, 10, 0 × 6,
1, 3, 5, 0, 0), with `synth --galileo` too. At 30 dB-Hz, 34 s give 15 of 15
pages without CRC errors, a complete ephemeris and the GST of each code
period exactly. The Viterbi decoder still corrects every error at about 8 %
raw symbol errors.

### Real recording (60 s, 9 December 2026, 22:24 UTC)

| Satellite | C/N0 | Pages | CRC ok | Ephemeris |
|---|---|---|---|---|
| E11 | 30.5 dB-Hz | 28 | 28 | complete |
| E16 | 33.5 dB-Hz | 28 | 28 | complete |
| E25 | 39.3 dB-Hz | 28 | 28 | complete |
| E36 | 32.2 dB-Hz | 28 | 28 | complete |

All four satellites delivered a complete ephemeris within 60 s.
- Orbits: radius about 29 600 km, inclination 55–57°.
- GGTO: A0 = +1.98 ns. GPS time and GST differ by only 2 ns.
- In the same 60 s, GPS still lacked subframes 1/2 for PRN 1. Galileo's 2 s
  pages with forward error correction reach a usable ephemeris faster and
  more robustly.

The live data also contain word types beyond the classic schedule:
reduced ephemerides (16) and Reed–Solomon words (17–20). The decoder
recognises them but does not use them.

```bash
gnsslab nav recording.bin --system galileo --json galileo_nav.json
```

## Common GPS + Galileo position (step 4)

**One time scale.** Galileo satellites send GST, GPS satellites GPS time.
Word 10 carries the difference GGTO = GST − GPS (A0G + A1G·Δt, a few ns).
`channels_from` subtracts it from every Galileo satellite time. After that,
all pseudoranges count in GPS time, and the orbit and clock models are the
same for both systems (only μ differs, see step 3). GPS L1 and Galileo E1
share the carrier frequency 1575.42 MHz, so the Doppler velocity needs no
change.

**Satellite ids.** E11 and GPS PRN 11 are different satellites. Galileo
gets the id 100 + PRN internally and appears as `E11`, GPS as `G11`.

**Inter-system bias.** The receiver itself delays the two signals
differently. BOC(1,1) has its energy at ±1 MHz, C/A in the middle, so the
HackRF filters and the BOC DLL shift the two code measurements against
each other. The solver can estimate this bias as a fifth unknown: the
Galileo rows of the design matrix get a 1 in a fifth column.

| `--isb` | Unknowns | When |
|---|---|---|
| `auto` (default) | x, y, z, clock, bias, if at least 2 GPS + 2 Galileo and 6 in all | otherwise like `fixed` |
| `estimate` | always with the bias | needs 5 satellites |
| `fixed` | x, y, z, clock; only the broadcast GGTO is applied | |

The Kalman filter has no bias state. It uses the running mean of the
single-epoch estimates, because the bias is a hardware constant.

### Real recording (60 s, 9 December 2026)

5 GPS and 4 Galileo satellites were tracked. In 60 s only 3 GPS satellites
delivered a complete ephemeris, against all 4 Galileo satellites.

| `gnsslab pos --system …` | Satellites | PDOP | HDOP | Spread E/N/U (LS) | RMS |
|---|---|---|---|---|---|
| `gps` | G03, G08, G14 | – | – | no position (3 satellites) | – |
| `galileo` | E11, E16, E25, E36 | 7.1 | 5.5 | 8.1 / 5.6 / 7.8 m | 0.0 m (no redundancy) |
| `both` | 3 GPS + 4 Galileo | 4.4 | 3.2 | 13.4 / 6.7 / 10.9 m | 1.2 m |
| `both --isb fixed` | 3 GPS + 4 Galileo | 4.0 | 2.9 | 9.2 / 5.4 / 9.1 m | 5.1 m |

- Galileo alone gives a position where GPS alone could not.
- Both systems together roughly halve the DOP values. The receiver also
  gains redundancy: residuals become visible, and outliers can be detected.
- The estimated bias is +11 m (about 37 ns, spread 4 m). With the bias
  fixed at 0, the residuals grow from 1.2 m to 5.1 m, so the bias is real.
  The spread is still smaller in that case, because an extra unknown on
  only 7 satellites amplifies noise. Over longer recordings with more
  satellites, `auto` is the better choice.
- All seven satellites show the same Doppler offset (−529.5 ± 0.1 Hz =
  crystal +0.336 ppm). Orbits and frequency of both systems are therefore
  consistent.

```bash
gnsslab track recording.bin --system both --npz tracks.npz
gnsslab pos recording.bin --tracks tracks.npz --system both
```

## Live operation and user interface

`gnsslab live --system both` and the selector *GPS / Galileo / GPS + Galileo*
in the live tab of the GUI run both systems at the same time.

- **Search.** The searches for the two systems take turns. The Galileo
  search (4 ms blocks, 125 Hz steps) is about four times as expensive as the
  GPS search: on 36 PRNs it takes 3 s for 40 ms and 15 s for 200 ms. Once
  GPS channels are running, Galileo needs fewer satellites of its own, so
  the staged search usually stops after the 40 ms stage. The regular
  re-search with 200 ms finds the rest.
- **Frequency offset.** A search estimates the receiver frequency offset as
  the median of the Dopplers it finds. That assumes the satellite Dopplers
  cancel out, which with 4–6 satellites they rarely do. In the live test of
  10 December 2026, 14:30 UTC, the GPS search gave +1624 Hz. The clock drift
  of the position fix (+0.351 ppm, confirmed by the carrier at +0.344 ppm)
  gives −0.351 ppm × 1575.42 MHz ≈ −550 Hz, so the search was 2.2 kHz off.
  With a limit of ±6 kHz for the satellite Doppler, an error of that size
  can reject a true satellite. The live receiver therefore uses, for every
  search of both systems:
  1. once there is a position (not older than 10 s): offset = −drift × f_L1,
     accurate to a few Hz;
  2. before that, for Galileo: the offset of the last GPS search that found
     at least 3 satellites (same oscillator; coarse, but better than the
     median of one or two Galileo satellites);
  3. the stored clock drift of the last position fix as start value (see
     "Stored clock drift" below);
  4. otherwise the search's own estimate.
  The message reads "frequency offset … Hz taken over from the clock drift
  of the position fix" or "… from the GPS search".
- **Renewed start values.** A search runs on older signal than the one that
  is current when it finishes. GPS start values are carried forward over the
  search time. For Galileo this is not good enough: a Doppler error of 60 Hz
  over 18 s shifts the code by 0.7 chip. The BOC DLL then locks onto a side
  peak, which gave a pseudorange error of +50…+85 m in the first real-time
  test. Galileo satellites found more than 1 s ago are therefore searched
  again before tracking starts. This search covers one PRN, ±250 Hz and the
  latest 200 ms of the ring buffer, and takes a fraction of a second. A
  satellite that is not confirmed there is skipped until the next search.
- **Navigation data.** Every 2 s the stored window (36 s) is decoded. Pages
  are kept by absolute code period, about 80 s in all. The ephemeris comes
  from words 1–4 with the same IODnav. The GGTO comes from word 10 and the
  time mark from words 0/5/6.
- **C/N0 and validity.** The Galileo channel estimates C/N0 over blocks of
  400 ms and writes the value backwards. The newest periods therefore have
  no value yet. The live position uses an epoch 0.25 s before the end and
  accepts these periods. Without this, every second epoch lost all Galileo
  satellites.
- **Guard.** C/N0, losses, position and ephemeris checks include Galileo.
  The ephemeris check judges the orbit by semi-major axis and eccentricity:
  29 600 km (GPS: 26 560 km) ± 500 km with e ≤ 0.05, or the eccentric orbit
  of E14 and E18 (a ≈ 27 977 km, e 0.10–0.20). Those two were launched in
  2014 into a wrong, elliptical orbit; their radius swings between about
  23 500 and 32 400 km. The earlier check of the radius against 29 600 km
  took E18 at 32 516 km for spoofing (live test 10 December 2026). The
  double-peak search stays GPS-only.
- **Ephemeris cache.** Galileo ephemerides are stored under their id
  100 + PRN, with the week counted like GPS weeks.

Real-time replay of the 60 s recording (`--speed 1`):

| | Time |
|---|---|
| GPS search done, 3 satellites | 4.8 s |
| Galileo search done, E11, E16, E25 | 7.9 s |
| Galileo ephemerides complete | 33.9 s |
| GPS ephemerides (3 satellites) | 40.8 s |
| First position, 6 satellites, PDOP 4.1 | 40.8 s |
| E36 added by the re-search | 52.3 s |

Compute load: 40–50 % of one core for 4 GPS and 4 Galileo channels. GPS
alone would not have given a position in these 60 s.

### Live test with the oscillator correction (10 December 2026, 00:29)

The test ran 180 s with the HackRF, receive only, with GPS + Galileo and
the ephemeris cache.

- **First position:** after 15.8 s, with ephemerides from the cache.
- **Rejections:** the Kalman filter rejected no measurement at all. Before
  the correction it had rejected 120 in a run of the same length.
- **Oscillator and clock:** the oscillator error was estimated at
  +11.1 Hz. The clock drift from Doppler (0.345 ppm) and from the code
  (0.346 ppm) agreed.
- **Geometry:** only G03, G17, E02, E36 and, from 112 s, E25 were usable.
  PDOP was 21 with 4 satellites and 9.6 with 5.
- **Spread:** the last 30 solutions spread by 1.2 / 0.3 / 0.3 m.
- **Unhealthy satellite:** E09 was tracked and its ephemeris received, but
  it flags itself as unhealthy (word 5: E1-B HS/DVS) and is not used. The
  live receiver now reports this, and the channel table shows "unhealthy –
  not used".

## Step tabs of the user interface

The selector *System* in the tab *2 · Satellite search* (GPS, Galileo or
GPS + Galileo) applies to all step tabs; it is kept in the settings.

- **Search.** Each system gets its own search on the same section of the
  recording. GPS runs first; when its frequency offset rests on at least
  3 satellites, the Galileo search takes it over (same receiver oscillator).
  With only a few Galileo satellites the median of their Dopplers is a poor
  estimate: on the recording below it came out at −2613 Hz instead of
  +858 Hz. That moves the window of the refinement (offset ± 6 kHz) and can
  reject true satellites as "sat Doppler out of range". `gnsslab track/nav/pos
  --system both` does the same. Galileo uses at least 40 ms in whole 4 ms code periods and half
  the Doppler step. In the bar chart Galileo follows GPS (E01 … E36), the
  table names Galileo satellites E11 and so on. The correlation surface of a
  Galileo satellite spans 4092 chips (data and pilot added).
- **Stored clock drift.** The search runs before the position, so a new
  recording has no clock drift of its own yet. Every position fix therefore
  stores the measured receiver clock drift: tab *5 · Position* and the live
  tab of the GUI, `gnsslab pos` and `gnsslab live` (module `gnsslab.drift`).
  It lies as `drift.json` next to the ephemeris cache
  (`~/Library/Application Support/GNSS-Lab/` on macOS,
  `~/.local/share/gnsslab/` on Linux),
  with time and origin, and GUI and command line share it. Synthetic
  recordings (with a `FILE.json`) store nothing, their drift is simulated.
  The next search, also of a new recording, starts from
  offset = −drift × f_L1: tab 2, the search before tracking in the GUI and in
  `gnsslab track/nav/pos`, and the live search before its first fix. The
  HackRF crystal stayed within +0.35…+0.43 ppm on 10 December 2026, and a
  value stored 45 minutes earlier was 0.0065 ppm (10 Hz) off, while the
  median of the search was up to 2.2 kHz off. The stored value is only a
  start value: if it explains fewer detections than the search's own
  estimate (other HackRF, crystal changed), the search uses its estimate and
  says so. Galileo still prefers the offset of the GPS search of the same
  recording, which then is usually the confirmed start value.
  `--no-stored-drift` neither uses nor stores it; `gnsslab acq` (stage 1)
  always shows the search's own estimate.
- **Tracking.** GPS and Galileo channels run together. In the overview
  Galileo shows its E1-B symbols (one per 4 ms) instead of 20 ms bit
  averages; the channel view shows the pilot prompt per code period.
- **Navigation.** GPS subframes and Galileo pages side by side. For Galileo
  the table lists the word types of the pages (\* = CRC error), the GST week
  and the first GST time; the plot shows the soft symbols and the 2 s pages
  coloured by word type. The tree shows time mark, ephemeris, words 5, 6
  and 10, and every page with its fields.
- **Position.** Satellites from both systems, labelled E11 / 5. With both
  systems the GPS–Galileo time offset is estimated as in step 4 and shown
  below the position; sky view and residuals carry the same labels.

### Real recording (60 s, 10 December 2026, 11:34 UTC)

All four step tabs with *GPS + Galileo*, started from the position tab
(search, tracking and navigation run automatically): 33 s in all.

- Search: GPS 10, 12, 13, 15, 23, 25; Galileo E07, E08, E30, E32. E07 was
  lost after 3 s (no secondary code sync, a weak or false detection).
- Navigation: 5 GPS ephemerides (G15 incomplete), Galileo E08 and E30
  29/29 pages, E32 16/17 (lost after 35 s), all three with an ephemeris.
- Position from 5 GPS + 3 Galileo satellites: inside JO31jf (0.18 km from
  the centre), spread 3.7/2.7/2.5 m east/north/up, PDOP 3.4,
  GPS–Galileo bias +9.8 m, clock drift +0.425 ppm (Doppler +0.418 ppm).


## Ionosphere: NeQuick G

Galileo broadcasts three coefficients ai0, ai1, ai2 (I/NAV word 5). From them
the Effective Ionisation Level Az = ai0 + ai1·μ + ai2·μ² follows at the
receiver's modified dip latitude μ (MODIP grid). NeQuick G builds with Az an
electron density profile – E, F1 and F2 layer as Epstein layers whose peaks
come from the monthly ITU-R (CCIR) maps of foF2 and M(3000)F2, topside with a
height-dependent thickness – and integrates it along the signal path with an
adaptive Gauss–Kronrod (G7/K15) quadrature: slant TEC in TECU, 0.162 m per
TECU on E1.

gnsslab/nequick.py follows the reference implementation of the European
Commission's Joint Research Centre step by step (NeQuickG JRC, © European
Union 2019, EUPL v1.2; the EUPL names the GPL v3 as compatible). The MODIP
grid and the twelve CCIR files are in gnsslab/data/nequick, unchanged.

* **Check:** the 108 benchmark rays of the reference implementation (high,
  medium and low solar activity) agree to better than 10⁻⁵ TECU
  (tests/test_nequick.py); about 6 ms per ray in Python. The position model
  caches the delay (0.01° at the receiver, 0.05° for the satellite, 30 s).
* **Use:** `gnsslab pos`, live operation and the user interface use NeQuick G
  for the Galileo satellites as soon as word 5 has arrived (note in the
  output); `--klobuchar` switches back to the GPS model.
* **Real recording** (11 December 2026, 17:21 UTC): ai0 130.0, ai1 −0.262,
  ai2 −0.0073 → Az 93 sfu at μ 56°. E34 at 25° elevation: 20.5 TECU =
  3.3 m (Klobuchar with its default values: 6.4 m); residual of E34 +0.9 m.
* **Against an ionosphere map:** vertical TEC from these coefficients compared
  with CODE's rapid map of the same day, 16–19 UTC: over Europe +1.7 TECU,
  RMS 3.1 TECU (0.5 m on E1); between 60° S and 60° N −0.1 TECU, RMS
  6.1 TECU. Klobuchar of the same day: +12.2 / 13.6 TECU over Europe
  (`tools/iono_vs_ionex.py`, details in [stage 7](stage7_beidou.md)).

## OSNMA – authenticated navigation data (step 6)

`gnsslab/osnma.py`. Galileo E1-B carries 40 bits of *Open Service Navigation
Message Authentication* in every odd page part ("Reserved 1"). They let a
receiver check that ephemeris and clock really come from the Galileo system.
A spoofer can copy the data, but it cannot compute the matching tags in time.

### Principle (TESLA)

| Element | Content | Where |
|---|---|---|
| Key chain | K_I = trunc(hash(K_{I+1} ‖ GST_I ‖ α)); used backwards, one key per 30 s subframe | MACK, last bits |
| Root key K_0 | signed with ECDSA P-256 | DSM-KROOT in HKROOT, 7–14 blocks of 104 bits |
| Public key | from the GSC OSNMA server, or from the DSM-PKR (checked against the Merkle tree root of the GSC) | DSM-PKR every 6 h |
| Tags | truncated HMAC-SHA-256 over navigation data of the previous subframe | MACK |

Per page: 8 bits HKROOT + 32 bits MACK, per subframe (15 pages) 120 + 480 bits.
A tag in subframe *i* is checked with the key of subframe *i + 1* (slow MAC,
ADKD 12: *i + 11*). Who receives the tag before the key is published cannot
have forged it – the receiver has to know the time to within 15 s (here: the
guard compares GNSS time with the computer clock).

| ADKD | Data | Bits |
|---|---|---|
| 0 | words 1–5: ephemeris, clock, ionosphere, health | 549 |
| 4 | words 6 and 10: GST–UTC and GST–GPS | 141 |
| 12 | like 0, key ten subframes later (slow MAC) | 549 |

The tag sequence is fixed by the MAC look-up table (MACLT, ICD annex C);
flexible slots are checked with the MACSEQ.

### What the receiver checks

1. Collects the 40-bit fields per satellite and subframe (only pages with CRC ok).
2. Assembles DSM blocks of all satellites into DSM-KROOT / DSM-PKR, checks
   the padding (PDK/PDP) and, with a public key, the ECDSA signature.
3. Checks every TESLA key against the root key or the last verified key.
4. Checks the tags (Tag0, ADKD 0/4/12, MACSEQ) against the words received in
   the previous subframe (words 1–4 with the same IODnav).

Only the Python standard library is used: hashlib, hmac and a small ECDSA
P-256 verification. CMAC-AES and P-521 are not supported (not used by the
service so far).

### Public key and Merkle tree

Without files from the GSC (registration at the European GNSS Service Centre,
https://www.gsc-europa.eu, then *GSC Products → OSNMA*) the root key is only
checked for consistency (padding, chain, tags), not for its signature. Files
placed in the folder `osnma` in the data folder (macOS
`~/Library/Application Support/GNSS-Lab/osnma`, option `--osnma-dir`, environment
`GNSSLAB_OSNMA_DIR`) are read: public key as PEM certificate (`.crt`) or XML,
Merkle tree root as XML or text (hex). With the Merkle tree root, new public
keys from the DSM-PKR are verified and used.

GNSS-Lab creates the default folder on first use, with a short `README` on
what belongs there. In the user interface, *File → OSNMA keys …* shows the
folder, the key files found and a button to open it. (Until 18 December
2026 the folder was in `~/Library/Caches`, which macOS empties when the disk
is nearly full; it is now in the data folder, which it does not clear.)

### Use

```bash
gnsslab nav FILE --system galileo          # report with OSNMA section
gnsslab live --system both                  # OSNMA messages and guard check "OSNMA"
```

Guard: a wrong TESLA key or root key signature → alarm; a wrong tag →
suspicious (data may have changed within the subframe), from 3 wrong tags
(more than verified) → alarm. A finding is lowered after 300 s without a new one.

### Tests

The unit tests (`tests/test_osnma.py`) use the test vectors of the OSNMA
Receiver Guidelines 1.3, annex A: DSM-KROOT with signature, DSM-PKR with
Merkle tree, TESLA keys, MACSEQ and the tags ADKD 0, 4 and 12 over the
I/NAV pages of E02.

### Real recording (180 s, 10 December 2026, 17:35 UTC)

E13, E18, E21 and E23: 352 pages, all with CRC ok – the OSNMA field is empty
(all zeros) in every page, so these satellites did not transmit OSNMA at that
time. The other fields of the odd parts (SAR, spare, SSP) decode as expected.

### Real recording with OSNMA (360 s, 10 December 2026, 17:58 UTC)

E13 and E23 transmitted OSNMA (operational, chain 1, nominal); E18 did not.
Offline (`gnsslab nav`) both satellites together completed the DSM-KROOT 10
within the 6 minutes:

| Item | Result |
|---|---|
| Chain | SHA-256, HMAC-SHA-256, keys 128 bits, tags 40 bits, MACLT 34, GST0 WN 1424 TOW 406800 |
| Root key padding (PDK) | correct |
| TESLA keys | 12 of 12 hash back to the root key |
| Tags | 13 correct, 0 wrong; E23 ephemeris and clock authenticated |
| Not checked | 36 cross-authentication tags for satellites that were not tracked |

The signature of the root key was not checked: it needs the public key 2
from the GSC OSNMA server. In the live run only E23 was tracked at the time,
so its single DSM block per subframe did not complete the root key (6 blocks
in 6 minutes) – with one satellite a DSM-KROOT takes 4–7 minutes.

### Live with the public key (13 December 2026)

With the public key 2 and the Merkle tree of the GSC in the OSNMA folder,
the 60-minute live run (wideband, at a window, four Galileo satellites in
view) checked the whole chain:

| Item | Result |
|---|---|
| Root key | complete after 431 s (DSM-KROOT 8, chain 1); **ECDSA signature verified** with public key 2 |
| TESLA keys | 123 correct, 0 wrong |
| Tags | 446 correct, 37 wrong |
| Authenticated | E04, E19, E23, E28 |

All 37 wrong tags are ADKD 0 tags of E14 for its own data, every subframe
from its first ephemeris (IODnav 92) on. E14 flags itself as out of service
(E1-B health).

A second 60-minute run the same evening, with `--osnma-log`, gave the same
picture: two root keys (DSM-KROOT 10 and, after the change at 3501 s,
DSM-KROOT 11) with verified signatures, 160 keys and 340 tags correct (E23,
E26, E31 authenticated) – and 8 wrong ADKD 0 tags, all of E14. The replay of
the page log (`tools/osnma_replay.py FILE --words 14`) gives exactly these 8
and checks two explanations:

* **Word assembly:** E14 sent three versions of words 1–4 (IODnav 107 and
  108). No combination of the words it sent matches any of its tags.
* **Health bits:** none of the 64 values of the six signal health and data
  validity bits in word 5 makes a tag match.

The same code verifies every tag of the other satellites, so the tags of E14
are computed over data that E14 does not send. A public statement on this
was not found. Since then a wrong ADKD 0/12 tag of a satellite that flags
itself out of service (E1-B health ≠ 0) is counted separately
(`tags_unhealthy`): one note, the label “out of service” in grey, no guard
finding – such a satellite is not used for the position anyway. A wrong tag
of a healthy satellite stays a finding.

The recording found a fault: MACKs received before the root key was complete
were only queued again and their tags never checked in an offline run; and a
MACK with a slow-MAC tag (ADKD 12) held back all its tags for ten subframes.
Now each tag is checked as soon as its key is there.
