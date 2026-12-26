# Stage 7 – BeiDou B1C and B1I

BeiDou-3 (BDS-3) transmits its modern open signal B1C on 1575.42 MHz, the
carrier of GPS L1 and Galileo E1. Every recording made for GPS already
contains it. Only the MEO and IGSO satellites of BDS-3 send B1C, the GEO
satellites do not. Source of all signal and message details: the official
interface control document BDS-SIS-ICD-B1C-1.0 (China Satellite Navigation
Office, December 2017), see [references.md](references.md).

| Step | Content | Status |
|---|---|---|
| 1 | Weil codes, BOC replica, acquisition, synthetic signals | done |
| 2 | Tracking (pilot PLL, BOC DLL, 1800-chip secondary code) | done |
| 3 | B-CNAV1 message (BCH, LDPC, interleaver, CRC, ephemeris, BGTO) | done |
| 4 | Common GPS + Galileo + BeiDou position (time scales) | done |
| 5 | Live operation and user interface | done |
| 6 | Subframe 3, BDGIM, GPS–BeiDou bias, almanacs, search prediction | done |
| 7 | B1I with a wideband recording, D1 message, UTC from every system, BDGIM against IONEX | done |

## The signal

| | GPS L1 C/A | Galileo E1 OS | BeiDou B1C |
|---|---|---|---|
| Code length | 1023 chips = 1 ms | 4092 chips = 4 ms | 10230 chips = 10 ms |
| Codes | Gold codes (shift registers) | tables ("memory codes") | truncated Weil codes, computed |
| Modulation | BPSK | BOC(1,1) (CBOC) | data BOC(1,1), pilot QMBOC(6,1,4/33) |
| Power data : pilot | – | 1 : 1, in phase | 1 : 3, pilot in **quadrature** |
| Data | 50 bit/s | 250 symbols/s | 100 symbols/s (B-CNAV1) |
| Pilot secondary code | – | 25 chips = 100 ms | 1800 chips = 18 s = one message frame |
| Satellites | G01–G32 | E01–E36 | C19–C58 searched (BDS-3 MEO/IGSO) |

**Weil codes.** A Legendre sequence L(k) of prime length N is 1 where k ≠ 0
is a quadratic residue mod N. The Weil code W(k; w) = L(k) xor L((k + w) mod N)
is cut to 10230 chips from the truncation point p on. Each satellite has its
own w and p for data and pilot (N = 10243) and for the secondary code
(N = 3607, 1800 chips). The 189 parameter pairs of ICD tables 5-2 to 5-4
are in `gnsslab/resources/beidou_b1c_codes.txt`. The tests check every code
against the first and last 24 chips printed in the ICD.

**QMBOC.** The pilot is BOC(1,1) with 29/44 of the total power plus
BOC(6,1) with 1/11. At 4 MS/s the BOC(6,1) part (6.138 MHz) lies outside the
band, as the CBOC part of Galileo does. Both replicas are plain BOC(1,1).

## Acquisition

The search of stage 1 takes one code period as the coherent block and adds
the powers of the pilot and data replicas, as for Galileo.

| Parameter | Galileo | BeiDou |
|---|---|---|
| Block (coherent) | 4 ms | 10 ms |
| Doppler step | 125 Hz | 50 Hz |
| Default integration | 40 ms | 80 ms (8 blocks) |
| Frequency offset | taken over from the GPS search | taken over from the GPS search |

```bash
gnsslab acq recording.bin --system beidou              # 80 ms
gnsslab synth test.bin --count 5 --beidou 3            # synthetic GPS + BeiDou (file only)
```

## Tracking (step 2)

`gnsslab/bdstracking.py` reuses the Galileo channel (pilot PLL over 20 ms,
BOC DLL with 0.2 chip spacing, FLL during pull-in) with three changes:

- **Secondary code.** 1800 alignments instead of 25. Trying each with
  coherent sums, as for Galileo, lets one of the 1799 wrong ones win by
  chance too often. The channel uses differential detection instead:
  d_k = Re(p_k·p*_(k−1)) of neighbouring pilot prompts carries the product
  of two neighbouring secondary chips and does not depend on the carrier
  phase or a residual frequency error. Its correlation with the differential
  code c_j·c_(j−1) shows the true alignment after 1.5 s at least twice as
  strong as the best wrong one.
- **Frame start.** One secondary code period is one 18 s message frame,
  so the alignment also tells where each frame begins.
- **Data in quadrature.** With the PLL holding the pilot on the real axis
  the data lies in the imaginary part of the data prompt:
  symbol = −sign(Q_data), logic 0 = +1.

C/N0 is measured on the pilot and scaled to the whole in-band signal
(pilot 29/44 against data 1/4).

## B-CNAV1 message (step 3)

`gnsslab/bcnav1.py`. One frame has 1800 symbols:

| Part | Content | Coding |
|---|---|---|
| Subframe 1 (72 symbols) | PRN, seconds of hour (SOH, 18 s steps) | BCH(21,6) + BCH(51,8) |
| Subframe 2 (1200 symbols) | week, hour of week, IODE/IODC, ephemeris, clock, TGD/ISC, CRC-24Q | 64-ary LDPC(200,100) |
| Subframe 3 (528 symbols) | page 1–4: ionosphere, UTC, almanacs, EOP, BGTO; CRC-24Q | 64-ary LDPC(88,44) |

Subframes 2 and 3 are interleaved in a 36 × 48 block (written by rows, two
rows of subframe 2 and one of subframe 3 in turn, read by columns).

- **Subframe 1.** Both BCH codes are short, so the decoder correlates the
  72 soft symbols with all 64 and 256 code words and takes the best. That is
  maximum-likelihood decoding: it corrects up to 3 and 11 symbol errors.
- **LDPC.** The codes are systematic: the first half of the code word is the
  message. The parity-check matrices of the ICD are stored in
  `gnsslab/resources/beidou_bcnav1_ldpc.txt`. The receiver computes the
  syndrome over GF(64) with p(x) = 1 + x + x⁶. If it is not zero, it
  decodes by **belief propagation over GF(64)** (FFT-BP,
  `bcnav1.ldpc_decode`), the method the ICD suggests:
  - bit LLRs 2·A·y/σ² from the soft symbols (amplitude and noise from their
    moments), and from them a probability for each of the 64 symbols;
  - at the check nodes each message is permuted by its matrix element and
    Walsh–Hadamard transformed. In this domain the XOR convolution of the
    sum constraint becomes a product;
  - at most 40 iterations; it stops once the parity check holds.

  If BP does not converge, the older search follows: flipping up to three of
  the 12 least reliable bits. The CRC-24Q decides in the end.

  Simulated frame error rate (AWGN, 40 code words per point):

  | Code | Flip search needs | BP still decodes at |
  |---|---|---|
  | LDPC(200,100), subframe 2 | Es/N0 ≈ 7–8 dB | −1 dB (17 % FER at −2 dB) |
  | LDPC(96,48), B2a | Es/N0 ≈ 7 dB | −1 dB (20 % FER at −2 dB) |

  That is a gain of about 8 dB. With 100 symbols/s (B1C) the subframe 2 then
  decodes down to about 19 dB-Hz instead of about 27 dB-Hz. Decoding is no
  longer the limit; tracking is. A code word takes 1–10 ms. The encoder (H2⁻¹·H1 by Gauss–Jordan over GF(64)) reproduces both
  encoding examples of the ICD annex bit for bit, which checks the matrices
  and the field arithmetic.
- **Subframe 3** (step 6) is decoded completely; see the section below.

**Ephemeris.** 18 quasi-Keplerian parameters relative to a reference
semi-major axis (MEO 27 906 100 m, IGSO 42 162 200 m), with its rate Ȧ and
the rate of the mean motion difference Δṅ (ICD table 7-9). Each frame
carries the complete ephemeris and clock, so one frame of 18 s is enough.
IODE and the 8 low bits of IODC must match. Constants of BDCS/CGCS2000:
μ = 3.986004418·10¹⁴ m³/s², Ω̇e = 7.2921150·10⁻⁵ rad/s. BDCS and WGS 84
agree to a few centimetres.

**Clock.** Δt_SV = a0 + a1·Δt + a2·Δt² + Δt_r − TGD_B1Cp. a0 refers to the
B3I signal; the pseudorange comes from the pilot (B1C_p), hence TGD_B1Cp.

## Common position (step 4)

**Time scales.** BDT started on 1 January 2006 (GPS week 1356) and has no
leap seconds, so BDT = GPS time − 14 s. Page 3 of subframe 3 broadcasts the
remaining offset BDT − GPS (BGTO, a few nanoseconds). The receiver moves
every BeiDou time mark into GPS time: t_GPS = t_BDT + 14 s − BGTO. Orbits and
clocks are evaluated in BDT. Since step 6 the receiver's own GPS–BeiDou
delay is an unknown of its own, as for Galileo (see below).

**Satellite ids.** C01–C63 get the id 400 + PRN (Galileo 100 + PRN, SBAS
200 + PRN).

```bash
gnsslab nav recording.bin --system beidou    # frames, ephemeris, BGTO
gnsslab pos recording.bin --system all       # GPS + Galileo + BeiDou
```

`--system both` stays GPS + Galileo, `--system all` adds BeiDou.

## First real recording (11 December 2026, 4 min, window)

- **Acquisition.** C22, C30 and C36 were found at 34–36 dB-Hz, with a
  peak-to-side-peak ratio of 5.6 to 9.2, using the GPS frequency offset.
- **Tracking.** All three were in PLL after 1.75 s, at 37–39 dB-Hz and
  with 100 % lock over 60 s.
- **Subframe 1.** All frames decoded without a single symbol error. PRN
  field 22/30/36 and SOH 1296 s, then 1314 s (+18 s). This confirms frame
  start, data polarity and the BCH codes.
- **Subframes 2 and 3.** All CRCs were valid. Ephemerides of all three were
  complete after one frame: MEO, i0 54–57°, BDT week 1092 (= GPS week 2448).
  BGTO for GPS: −4.6 ns.
- **Position** over 60 s (`gnsslab pos`, spread = standard deviation of
  the epochs):

| | GPS | GPS + Galileo | GPS + Galileo + BeiDou |
|---|---|---|---|
| Satellites | 4 | 8 | 11 |
| PDOP | 9.6 | 4.9 | 3.0 |
| Spread east / north / up | 24.0 / 10.3 / 12.3 m | 4.0 / 5.0 / 4.1 m | 7.5 / 3.0 / 3.4 m |
| BeiDou residuals | – | – | +1.0 … +3.6 m |

BeiDou lowers the PDOP from 4.9 to 3.0, but the spread does not shrink
everywhere: east it grows from 4.0 to 7.5 m. Two of the three BeiDou
satellites stood low (C22 at 12°, C30 at 15° elevation) and are noisier.
One minute at one window is too little to judge this; a recording with a
free sky is still to come.

The Doppler check of all eleven satellites gives the same receiver offset
(−528 Hz ± 0.5 Hz). The BeiDou orbits and the time scale are thus correct.

## Live operation and user interface (step 5)

`gnsslab live --system beidou` or `--system all` (GUI: selector next to the
source, *BeiDou* or *GPS + Galileo + BeiDou*) takes BeiDou into live
operation:

- **Search.** The systems are searched in turn; BeiDou takes over the
  frequency offset of the GPS search or of the position fix. It searches
  10 ms blocks, at least 80 ms. With 50 Hz Doppler steps it is the slowest
  search: about 20 s of computing for 80 ms and 40 PRNs, in its own process.
  A satellite whose search result is older than 1 s is confirmed with a
  short search of 200 ms around its Doppler first, as for Galileo: the BOC
  DLL could otherwise lock onto a side peak.
- **Navigation.** B-CNAV1 is decoded only when a new 18 s frame is complete
  in the stored window (36 s). The last four frames are kept. The first frame
  gives the time mark, the ephemeris and, with page 3, the BDT − GPS offset.
- **Position.** The time mark moves to GPS time with 14 s and BGTO; the
  guard checks the BeiDou orbits (MEO 27 906 km, IGSO/GEO 42 162 km).
- **Display.** Channels as C22, C30 …; *Subframes/pages* counts the frames.

The step tabs of the user interface show BeiDou in every step: search
(bars after GPS and Galileo), tracking (data symbols in quadrature, pilot
I/Q), navigation (frames with SOH and SOW, red = CRC error; ephemeris, BGTO
and subframe 3 fields in the tree) and position.

**Replay of the real recording** (150 s, all three systems, as fast as
possible): 4 GPS, 4 Galileo and 3 BeiDou satellites. The BeiDou time marks
and ephemerides came at 39 s (the first complete frame after the search),
the first position at 33 s with GPS and Galileo. Over the last 31 solutions
(Kalman filter): PDOP 3.0, residuals RMS 2.6 m, all plausibility checks
passed, compute load 66 % of one core.

## Subframe 3, BDGIM and the GPS–BeiDou bias (step 6)

**Pages.** All four page types of subframe 3 are decoded (ICD 6.2.4,
bcnav1.parse_sf3; every page has 240 data bits before the CRC):

| Page | Content |
|---|---|
| 1 | SISAI_oe, SISAI_oc, BDGIM α1–α9 (74 bits), BDT–UTC (97 bits) |
| 2 | SISAI_oc, WN_a, t_oa, four reduced almanacs (38 bits each) |
| 3 | SISAI_oe, Earth orientation parameters (138 bits), BGTO (68 bits) |
| 4 | SISAI_oc, one midi almanac (156 bits) |

**Almanacs.** The midi almanac is a full Kepler set (e, δi relative to
0.30 π, √A, Ω0, Ω̇, ω, M0, af0, af1). The reduced almanac only has δA
(relative to the reference semi-major axis), Ω0 and Φ0 = M0 + ω, with 7-bit
angles. The rest is fixed by the ICD (e = 0, i = 55°, for GEOs 0°). With a
synthetic satellite the midi almanac lies 0.6 km from the ephemeris after
one hour and 6 km after a day. The reduced almanac lies about 700 km away,
which is enough to say whether a satellite is above the horizon.

**BDGIM** (ICD 7.8). The BeiDou global ionospheric model describes the
vertical electron content with 9 broadcast coefficients and 17 predicted
ones. The predicted ones come from fixed ICD tables (a mean and 12 periodic
terms with periods from 8 hours to 11 years), evaluated at the nearest odd hour.
Coordinates are the pierce point at 400 km height, turned into a geomagnetic
and sun-fixed frame; the terms are normalised Legendre functions. The slant
delay is MF · 40.28·10¹⁶/f² · VTEC (gnsslab/bdgim.py). `gnsslab pos` uses
BDGIM for the BeiDou satellites as soon as page 1 has arrived (note in the
output); `--klobuchar` switches back to the GPS model. GPS and Galileo keep
their own models.

**GPS–BeiDou bias.** The receiver's group delays differ between the
signals, and BGTO itself is only accurate to a few nanoseconds. With
`--isb auto` (default) the solution therefore estimates one more unknown
for BeiDou – just like for Galileo. The condition is ≥ 2 BeiDou satellites,
≥ 2 others and one measurement more than unknowns. If there are not enough
measurements for both biases, the BeiDou bias is dropped first. The Kalman
filter uses the averaged value. CLI, live line and GUI show it as
"GPS–BeiDou bias".

**Real recording** (11 December 2026, 4 min, window antenna; satellites
G18, G28, G31, E02, E03, E08, E32, E36, C30, C36):

- Almanacs received: 11 GPS, 9 Galileo and 17 BeiDou satellites. The GPS
  almanac of G28 lies 1.1 km from its ephemeris; the reduced almanac of C30
  lies 270 km off. Almanac elevations against the solution: G28 57.0° / 57.0°,
  C30 42.5° / 42.0°.
- The satellites that the almanac puts high in the sky but that were not
  found (G25, E25, C27, C28) all lie to the east. All tracked ones lie
  between 163° and 295° azimuth. This is the field of view of the window,
  not an error of the prediction.
- BDGIM: zenith delay 1.2 m (≈ 7.5 TECU); Klobuchar with its default values
  gives 3.6 m (no GPS page 18 was received during the 4 minutes).
- GPS–BeiDou bias +9.9 m (33 ns), spread 0.8 m, estimated in all 240
  epochs. With only two BeiDou satellites it also takes up the differences
  of the ionosphere model: with `--klobuchar` it is +6.7 m. Position and
  residuals do not change.
- EOP: polar motion 0.09″/0.34″, UT1 − UTC −0.10 s; BDT − UTC: 4 s.

## B1I, wideband recording and D1 (step 7)

**Why a second BeiDou signal.** B1I is the open signal of BeiDou-2, kept
on BeiDou-3: all MEO, IGSO and GEO satellites transmit it, so more
satellites are visible than on B1C. It lies on 1561.098 MHz, 14.322 MHz
below L1. Source: BDS-SIS-ICD-B1I-3.0 (February 2019), see
[references.md](references.md).

**Wideband recording.** `gnsslab record --wide` records 20 MS/s at
1568.259 MHz, exactly between the two carriers (±7.161 MHz), with the
HackRF baseband filter set to 20 MHz (`-b 20000000`; hackrf_transfer
would otherwise choose 0.75 × fs = 15 MHz and cut both bands at the edge).
That is 40 MB/s, 9.6 GB for 4 minutes. `gnsslab split` turns it into two
ordinary 4 MS/s files (gnsslab/wideband.py):

1. mix each band to 0 Hz with a phase-continuous table (7.161 MHz / 20 MHz
   = 7161/20000, so a table of 20000 samples repeats exactly);
2. low-pass with a 121-tap windowed sinc (Blackman-Harris, cut-off
   1.8 MHz; the other band, 14.3 MHz away, ends up far below the noise);
3. keep every fifth sample and write int8 with an RMS of 20 LSB.

Both band files come from the same samples, so their sample number *k*
means the same instant: the B1I tracks count on the time line of the L1
file, and the position mixes them like any other channel. The filter delay
(12 output samples) is the same for both and falls into the receiver clock.
`NAME_split.json` records the source, scaling and filter.

**Signal** (gnsslab/b1i.py). BPSK, 2.046 Mcps, a 2046-chip Gold code
(1 ms). It is made of two 11-bit shift registers, G1 = 1+X+X⁷+X⁸+X⁹+X¹⁰+X¹¹
and G2 = 1+X+X²+X³+X⁴+X⁵+X⁸+X⁹+X¹¹, initial state 01010101010, with the G2
phase taps of ICD table 4-1; the 2047-chip sequence is shortened by its
last chip. Autocorrelation side lobes and cross-correlation stay below
175/2046. The MEO/IGSO satellites carry the D1 message (50 bit/s) and,
on top, the 20-bit Neumann-Hoffman code 00000100110101001110 at 1 kbit/s.
The GEOs carry D2 (500 bit/s, no NH code).

**Acquisition and tracking.** The search is the GPS search with the
2046-chip code (`--system b1i`, 1 ms coherent). The tracker is the GPS
channel with other constants (gnsslab/b1itracking.py). The bit sync
counts sign changes between code periods as for GPS. With the NH code they
follow a fixed pattern of 11 changes per 20 ms, and its best position
among the 20 shifts is the bit start. From then on every prompt is
multiplied by its NH chip: the PLL integrates coherently over up to 20 ms
and the bits are formed as for GPS.

**D1 message** (gnsslab/d1nav.py). Subframes of 300 bits (6 s), frames of
five subframes (30 s). Word 1 has the preamble 11100010010 and 15 plain
bits, then one BCH(15,11) code word. Words 2–10 each hold two BCH(15,11)
words, bit-interleaved. The decoder corrects one error per code word.
Subframes 1–3 carry clock, ionosphere (BeiDou Klobuchar) and ephemeris;
subframes 4/5 carry 24 + 6 almanac pages (plus 13 extension pages for
PRN 31–63), health and the BDT–UTC parameters (subframe 5 page 10).
Ephemeris and clock are evaluated as for GPS, with the BeiDou constants
(μ, Ω̇e), BDT = GPS − 14 s, the group delay TGD1 and, for GEOs, the extra
rotation by −5° of the ICD.

**D2 message of the GEOs – beta, checked with one real recording**
(gnsslab/d2nav.py). The GEO satellites (C01–C05, C59–C63) send D2:
500 bit/s, one bit per 2 code periods, no NH code. Subframes have the same
300-bit word structure, preamble and BCH coding as D1 but last 0.6 s; a frame
of five subframes lasts 3 s, a superframe of 120 frames 6 min. The SOW of all
five subframes refers to the first preamble bit of subframe 1 (ICD 5.3.3.1),
so only subframe 1 gives the time mark. The bit allocation follows the ICD
figures 5-14 to 5-18; all field positions were checked against them.

| Subframe | Pages | Content | Used for |
|---|---|---|---|
| 1 | 1–10 (Pnum1), one per frame | health, AODC/AODE, week, clock, TGD1/2, Klobuchar α/β, ephemeris (long fields split over two pages; only the 150 MSBs carry data) | orbit and clock of the GEO; complete after 30 s, pages in any order of the cycle |
| 2–4 | 1–6 (Pnum2 in subframe 2), 18-s cycle | SatH2, BDID1–63 (which satellites have corrections), UDREI (every 3 s), RURAI and the equivalent clock correction Δt (13 bits, 0.1 m, every 18 s); values in ascending order of the SV ID, subframe 4 with the expanded set when BDEpID = 11 | Δt added to the B1I pseudoranges |
| 5 | 1–13, 61–73 | ionospheric grid: 320 points of 5° × 2.5° over 70–145° E, 7.5–55° N; vertical delay dτ on B1I (0.125 m) and GIVEI | ionosphere of all signals where the pierce point lies in the grid |
| 5 | 37–60, 95–100, 102 | almanac, UTC parameters | UTC (leap seconds) |

**Differential corrections.** For each B1I satellite the newest Δt received
up to the epoch (at most 60 s old) is added to its pseudorange, as the ICD
prescribes ("adding Δt to the observed pseudorange"). Not applied: Δt =
−4096 (not available), UDREI 14/15 (not monitored / not available), RURAI 15
(> 300 m) and frames whose SatH2 marks the corrections as bad. Δt refers to
the B1I signal only; B1C, GPS and Galileo are not changed by it.

**Ionospheric grid.** The pierce point is taken at 375 km (ICD 5.3.3.9.1).
The vertical delay is the weighted bilinear interpolation of ICD 5.3.3.9.3
over the four surrounding grid points; points marked "not monitored"
(63.750 m) or "not available" (63.875 m) or older than 15 min get weight
zero, and at least three must remain. The slant delay (× obliquity factor)
is scaled from 1561.098 MHz to the carrier of each signal. Order of the
models: EGNOS grid, then the D2 grid, then BDGIM / NeQuick G / Klobuchar.

| | Status |
|---|---|
| Tracking (`B1IGeoTracker`) | bit start among 2 code periods (sign changes fall only on the bit start), PLL coherent over one bit (2 ms) |
| Bit allocation | checked field by field against BDS-SIS-ICD-B1I-3.0 figures 5-14 to 5-18 and tables 5-24 to 5-28 |
| Tested with | the encoder in `d2nav.py` (all five subframes, 120 frames: no bit errors, ephemeris exact to the last bit, Δt/UDREI/RURAI per satellite, 320 grid points); a synthetic 36-s GEO signal (C03, 45 dB-Hz) through acquisition, tracking and decoding with the time mark on the code start; the effect on the measurement model (`tests/test_b1i.py`) |
| Real signals | one 60-s recording from Shanghai (2017, see below). From Central Europe no GEO is received (C05 at about 14° at most; none was found in the wideband recording of 11 December 2026) |

**Live test with synthetic signals** (`tests/test_b1i.py`). The receiver
is placed in Wuhan, with 6 GPS, 3 BeiDou MEO and the GEOs C01 and C03. The
signals of two MEO satellites carry an extra range error of +12 m and −8 m.
The GEOs broadcast Δt = −12 m and +8 m for them. The L1 and B1I band files
are fed into the live receiver on one sample axis, as the wideband mode
does. Results:

- the GEOs are found, tracked with 2-ms bits and decoded;
- their ephemerides are complete after 30 s;
- Δt for both satellites is received;
- with D2, all 11 satellites fit with residuals below 0.6 m;
- with `--no-d2`, the receiver throws the +12 m satellite out of the
  solution as an outlier, or the residuals grow beyond 5 m.

The live grid needs pages 1–13 and 61–73 of subframe 5, which are 3 minutes
apart. A short test therefore only covers the grid in the unit tests.

**Real GEO signals** – ION GNSS SDR sample data, data set "SJTU"
(`SJTU_Beidou2-B1.dat`, 750 MB, 60 s, Shanghai Jiao Tong University,
28 August 2017, 08:11 BDT). It is a public recording, not part of GNSS-Lab;
`tools/convert_sjtu_b1.py` turns it into a B1I band file.

The `.sdrx` metadata describe two 4-bit streams per byte at 25 MS/s each,
and a recording date of January 2016. Neither fits the file. The size
(12.5 MB/s for 60 s), the spectrum and the acquisition all show one real IF
stream instead: 25 MS/s, two consecutive samples per byte with the low
nibble first, IF 6.25 MHz without spectral inversion. The decoded time
(August 2017) matches the date on the ION page.

| Check | Result |
|---|---|
| Search | C01–C05 (GEO), C06, C08, C09, C13 (IGSO), C31 (BDS-3 test satellite); C17 lost after 3 s |
| D2 | all five GEOs: every subframe decoded, ephemeris complete (√A 6493.4–6493.6 √m ≈ 42 166 km, i0 3.3–5.3° in the ICD's GEO frame tilted by 5°), Δt for 15 satellites, 156 of 320 grid points |
| D1 | C06, C08, C09, C13, C31: ephemerides complete (C31 health 1: not used) |
| Doppler | measured minus orbit +92.6 Hz on all 9 satellites (spread 0.1 Hz): the common oscillator offset, which confirms the spectral orientation |
| Position, B1I only, 9 satellites, PDOP 2.5 | against the published antenna position of the data set, over 60 epochs (table below) |

| Solution | Horizontal | Height | Spread N | Residuals RMS |
|---|---|---|---|---|
| Kalman filter with D2 | 1.06 m | +2.27 m | 0.51 m | 0.3 m |
| Kalman filter, `--no-d2` | 0.55 m | +2.93 m | 0.13 m | 0.5 m |
| single epochs (LS) with D2 | 1.21 m | +1.83 m | 0.47 m | – |
| single epochs (LS), `--no-d2` | 0.51 m | +2.66 m | 0.13 m | – |

With the D2 corrections the measurements fit each other better: the
residuals fall from 0.5 to 0.3 m RMS, and the height moves 0.7–0.8 m
closer. The horizontal position, however, moves about 0.5 m further away
and spreads more. Δt is updated every 18 s and jumps by a few decimetres
each time. One minute from one site is too little to judge the benefit, and
how accurate the published antenna position is remains unknown. The
decoding itself, the orbit of the GEOs and the use of Δt are confirmed with
real signals.

**User interface.** The live tab has a tab *BeiDou D2 (beta)* beside
*Cloud* and *Radar*. It shows the GEOs, and for each satellite Δt, UDRE,
RURA and their age; grey means not usable. Below that is a map of the
ionospheric grid: the vertical delay on B1I for each valid grid point. In
the channel table, B1I satellites with a usable Δt are marked *D2 Δt*.

CLI (`gnsslab nav --system b1i`, `gnsslab pos`), the live log and the GUI
mark D2 results as "beta". `gnsslab pos --no-d2` and
`gnsslab live --wide --no-d2` switch the corrections off. Reports from users
in Asia and the Pacific, where the GEOs stand high, are welcome.

**Position.** B1I satellites get their own ids (500 + PRN, shown as
"C30i"). B1I is another signal than B1C, so the solution estimates a
third receiver bias, GPS–B1I, with the same rules as for Galileo and
B1C. If the measurements do not suffice, B1I is given up first, then B1C,
then Galileo. Ionosphere: BDGIM (from B1C), scaled to 1561.098 MHz,
otherwise the D1 Klobuchar parameters. Carrier smoothing, Doppler velocity
and the Doppler check use the wavelength of each signal.

```bash
gnsslab record gnss_w.bin --wide --duration 240          # 9.6 GB
gnsslab split gnss_w.bin                                 # gnss_w_l1.bin, gnss_w_b1i.bin
gnsslab acq gnss_w_b1i.bin --system b1i
gnsslab nav gnss_w_b1i.bin --system b1i
gnsslab pos gnss_w_l1.bin --system all --b1i gnss_w_b1i.bin
```

**Synthetic checks.** Two B1I satellites, 25 s: found with the right
Doppler and code phase, bit start from the NH pattern, D1 frames 1–3
decoded, ephemeris complete, time mark exactly on a code start
(tests/test_b1i.py). An orbit-consistent scenario with 7 GPS and 5 B1I
satellites in two band files: position 0.5 m RMS residuals, GPS–B1I bias
−0.1 m (true 0), Doppler check over both bands consistent to 0.000 ppm.

**Real wideband recording** (11 December 2026, 17:20 UTC, 4 min, window
antenna, 20 MS/s at 1568.259 MHz, level −27.5 dBFS, no clipping):

- **Sample gaps.** hackrf_transfer lost samples three times in the 240 s
  (at 49 s, 77 s and 197 s). The file shows nothing (the level stays
  constant), but all channels lose lock at the same moment, and a new search
  finds every satellite again shifted by the same number of samples (for
  example 2320 at 4 MS/s for all four GPS satellites at 49 s). The clean
  section 78–196 s was used: `--skip 78000 --duration 118`. Since then
  `gnsslab split` finds and fills such gaps itself – see
  [Dropped samples](#dropped-samples-gaps).
- **B1I found:** C11i (a BeiDou-2 MEO, which has no B1C), C29i, C36i, C39i.
  The search on the band file confirms the code generation (registers,
  phase taps, truncation) on real signals.
- **D1:** all four satellites have a complete ephemeris after the first
  frame; the subframes run 5 1 2 3 4 5 1 … without a BCH failure. TGD1
  between −20.7 and +19.3 ns.
- **Position** from 13 satellites (G16, G26, G27, G28, G31, E34, C29, C36,
  C39 on B1C, C11i, C29i, C36i, C39i): 118 epochs, residuals 1.8 m RMS, PDOP
  3.0. GPS–B1C bias +4.4 m, GPS–B1I bias +5.6 m (both spread about 2 m).
  The same satellite on B1C and B1I: residuals C29 +1.5 / +1.6 m,
  C36 +1.5 / −0.1 m, C39 −1.6 / +0.9 m.
- **Doppler check:** all 13 satellites −552.5 ± 0.2 Hz (B1I referred to L1),
  crystal +0.351 ppm against a clock drift of +0.344 ppm. The two bands of
  the split share one oscillator, as they should; the drift is the same as
  in the 4 MS/s recordings of the same day.
- **Leap seconds:** GPS page 18 did not arrive in the 2 minutes, the time
  came from Galileo word 6 ("GPS − UTC = 18 s, from Galileo").

**UTC from every system (open point 7).** GPS − UTC now comes from the first
system that has sent it: GPS subframe 4 page 18, else Galileo word 6, else
B-CNAV1 page 1 or D1 subframe 5 page 10 (BDT − UTC + 14 s). The output names
the source. The EOP (polar motion, UT1 − UTC) stay display-only: a receiver
that works in WGS-84/CGCS2000 and GPS time does not need them.

**Broadcast ionosphere models against an ionosphere map (open point 8).**
`tools/iono_vs_ionex.py` reads an IONEX map and compares the vertical TEC of
each broadcast model on its grid, for the map epochs within ±2 h of the
reception (`tools/bdgim_vs_ionex.py` does the same for BDGIM alone). The
reference is CODE's final map for 11 December 2026, computed after the fact
from about 120 dual-frequency stations; the parameters are those received on
that day (reception 17:20 UTC): BDGIM from B-CNAV1 page 1, Klobuchar from
D1 subframe 1 and NeQuick G's ai0–ai2 from I/NAV word 5 of the wideband
recording ([stage 6](stage6_galileo.md)), GPS Klobuchar from the ephemeris
cache of that evening's live runs (subframe 4 page 18 comes only every
12.5 minutes, the recording is 4 minutes long). The header of an IGS
station's navigation file for that day (BKG archive) carries the same
values for GPS and Galileo. Model minus map, mean and RMS in TECU
(1 TECU ≈ 0.16 m on L1):

| Region, 16–19 UTC | map mean | Klobuchar GPS | Klobuchar D1 | BDGIM | NeQuick G |
|---|---|---|---|---|---|
| Europe (35–70° N, 10° W–30° E) | 6.4 | +12.5 / 13.8 | +7.3 / 8.1 | −1.4 / 2.1 | +2.0 / 3.3 |
| 60° S–60° N (every 2nd grid point) | 20.8 | +1.2 / 9.0 | −1.6 / 7.8 | −2.1 / 5.6 | −0.1 / 6.6 |

In the European evening the map shows only 5–8 TECU; Klobuchar still has
its daytime cosine there (it peaks at 14:00 local time and stays above the
night value for at least ±5 h) on top of its constant 5 ns ≈ 9 TECU, so it
overestimates by more than the whole delay. BDGIM follows the map to
0.3 m RMS, NeQuick G to 0.5 m. Globally, where the day side dominates,
Klobuchar is unbiased but scatters with 1.3–1.5 m RMS; BDGIM (0.9 m) and
NeQuick G (1.1 m, without bias) are better. CODE's rapid map, used here until
23 December 2026, gave the same picture: over Europe within 0.3 TECU, globally up to
0.6 TECU less scatter. Against CODE's predicted
map of the day before the numbers hardly change either (Europe: BDGIM −1.6 / 2.5,
NeQuick G +1.8 / 3.2; global: BDGIM −2.7 / 6.0, NeQuick G −0.8 / 7.0): for
this day the prediction was good. An
earlier version of this section compared at 14–17 UTC, three hours before
the actual reception, and gave −2.8 / 3.4 TECU for BDGIM over Europe.

## Dropped samples (gaps)

At 20 MS/s the USB link of the HackRF cannot always keep up. hackrf_transfer
then drops data and counts an "overrun"; the file simply continues, and
everything after the gap arrives too early. gnsslab/gaps.py finds such gaps
in a 4-MS/s L1 file:

1. the strongest GPS satellites are searched at the start;
2. every 0.25 s a 20-ms non-coherent correlation gives each satellite's code
   phase, predicted from the two previous probes (code Doppler), the Doppler
   followed from the phase rotation;
3. where at least two satellites jump by the same amount, the summed power of
   all satellites at the old and the new code phase decides, row by row of
   1 ms, where the gap is – a wrong measurement of one satellite does not
   pass this test;
4. the code phase gives the size modulo 1 ms (one C/A period). The whole
   milliseconds come from the data bits: their 20-ms edges move earlier by the
   missing samples. The edges are measured 2 s before and after the gap.

`gnsslab split` runs the search on the L1 band after splitting. If there are
gaps, it splits again and inserts zeros where samples were missing (positions
and counts in input samples, `gaps_filled` in NAME_split.json); the mixer
phase and every satellite's timing then run on without a jump. A last search
checks the result. `gnsslab gaps FILE` does the same for any L1 recording (and, since
December 2026, for L5-band and GLONASS recordings – see stages 9 and 10)
(`--repair OUT` writes a copy with the zeros). `gnsslab record` now keeps the
overruns that hackrf_transfer reports (time and longest one) in
NAME.rec.json and warns at the end.

| Check | Result |
|---|---|
| synthetic, 6 satellites, gap of 3062 / 37 680 / 53 680 samples (0.77 / 9.42 / 13.42 ms) | found at the right place (± 1 ms), size exact to 0.1 sample, whole ms right |
| real wideband recording (240 s) | gaps at 49.05 s (10.42 ms), 76.31 s (10.77 ms), 197.95 s (7.96 ms) – the three known ones; 12 s of computing |
| after filling | no gap left; position from 78 s to the end (240 s) with all 12 satellites (GPS, B1C, B1I) through the gap at 198 s, where all channels used to lose lock; residuals RMS 2.2 m |

Galileo E34 is at the detection threshold in this recording: the search at
78 s found it in the original band file but not in the filled one (Doppler
grid and frequency offset differ slightly); `--system all` now continues
without a system that has no satellite.

### Where the gaps come from (18 December 2026)

hackrf_transfer writes exactly the requested number of samples and reports
no overrun, yet signal is missing: the samples are lost before they reach it
– in the HackRF or on the USB path. Test recordings at 1575.42 MHz (receive
only), each searched with `gnsslab gaps`:

| Condition | Time | Gaps | per minute |
|---|---|---|---|
| 20 MS/s to the SSD, written directly | 300 s | 7 (0.6–11.6 ms) | 1.4 |
| 20 MS/s to the SSD through the RAM buffer | 360 s | 4 (5.2–17.0 ms) | 0.7 |
| 20 MS/s to the SSD, hackrf_transfer at raised priority (`taskpolicy -t 0 -l 0`) | 360 s | 8 (1.9–18.3 ms) | 1.3 |
| 20 MS/s to the SSD, with CPU load | 180 s | 1 | 0.3 |
| 20 MS/s to a RAM disk | 240 s | 0 | 0 |
| 10 MS/s to the SSD | 180 s | 0 | 0 |
| live, 20 MS/s through a pipe (two 60-min runs) | 7200 s | 3 and 6 | 0.05–0.1 |

* **Not the disk:** the RAM buffer of `gnsslab record` never held more than
  2 MB – the SSD kept up – and the gaps came all the same.
* **Not the priority** of hackrf_transfer.
* **The rate matters:** none at 10 MS/s in this test (the GLONASS recording
  of 17 December 2026 at 10 MS/s had two, though).
* **In clusters:** in the case checked, four gaps within 15 s came with a
  burst of background work of macOS (system log 7 times as busy: Wi-Fi,
  Spotlight, Mail, Photos, on-device model services). Less or none with CPU
  load and on the RAM disk may be chance with so few runs.

The cause lies outside GNSS-Lab and stays open. In practice: check every
20-MS/s recording with `gnsslab gaps` and fill with `--repair`; record at
10 MS/s where it suffices. Live operation bridges the gaps anyway.

**RAM buffer:** `gnsslab record` (and the recording in the user interface)
lets the program that reads the HackRF (since 25 December 2026 our own with libhackrf,
[stage 5](stage5_live.md), before that hackrf_transfer) write into a pipe; a thread keeps it empty
and another writes to disk, with up to `--buffer-mb` (default 1024 MB, 25 s
at 20 MS/s) in between. It takes up stalls of a slow or full disk; it does
not prevent the gaps above. How full it got is printed at the end and kept
in NAME.rec.json (`ram_buffer`) – a full buffer means the disk could not
keep up.

## B1I in live operation

`gnsslab live --wide` (GUI: *B1I (wideband)* next to the system selector)
runs the HackRF at 20 MS/s on 1568.259 MHz with the 20 MHz filter, or
replays a wideband recording with `--file`. A `WideSource` splits every
block as it arrives (`wideband.Splitter`, the streaming form of `split`:
the mixer phase follows the absolute input sample, the filter keeps its
last 120 samples), delivers the L1 band to the usual pipeline and keeps
the B1I band beside it. The split runs in its own process and hands both
bands back as int8, like the band files: the first live test split in a
thread, which competed with the tracking loops for Python's interpreter
lock – the receiver fell behind real time and lost all channels twice in
90 s. In its own process the split takes about a third of a core (FFT
convolution, `scipy.signal.oaconvolve`), and the same test ran without a
dropped block: GPS, Galileo, B1C and B1I together, 10 satellites in the
solution, residuals 1.9 m RMS, PDOP 2.7. Both bands share one sample axis, so the B1I
channels track in a second ring buffer and their pseudoranges join the
same epoch. Input samples the HackRF dropped are filled with zeros before
the filter (counted in `filled`), which keeps the time axis continuous –
the gap repair of `gnsslab gaps` happens on the fly as far as the dropped
count is known. That is the case for a source that knows its sample
count; hackrf_transfer only reports how many overruns happened and the
longest one, so a live HackRF stream silently gets shorter. Such a gap
shows up as a clock jump (guard: *receiver clock*) and as lost channels
that the next search picks up again; `gnsslab gaps` repairs a captured
stream afterwards.

Longer live tests at the antenna (11/12 December 2026, receive only) showed
three more limits, now handled:

- **Compute load.** The tracking loops run in one Python thread, once per
  code period and channel. With GPS, Galileo, B1C and B1I (13 channels) the
  receiver needed 93 % of a core and fell behind real time. The carrier
  replica now comes from a 1024-step table instead of a complex exponential
  (four times faster for that step, at most 0.18° off); 12 channels then
  need about 45 %. The live search uses two FFT threads instead of all
  cores and runs at lower priority, the wideband queue holds 10 s as int8,
  and above 80 % load no further channels are taken.
- **Signal jumps.** About every 6 minutes all channels dropped at once while
  the level stayed – the sample stream jumped (240 µs plus whole ms, as in
  the gaps of the recordings), without an overrun report from
  hackrf_transfer. The receiver now treats this as a data gap:
  - **Early detection:** every 0.2 s it checks whether at least three
    channels, and half of all, have just faded (C/N0 below 30 dB-Hz and
    more than 10 dB under their own level). A 40-ms search for the strongest
    of them at its known Doppler decides: found with at least 33 dB-Hz, the
    signal is there and only the trackers sit on the wrong code phase – a
    gap. Not found, it is a real shadow, and the trackers keep coasting.
    As a fallback, three channels lost within 5 s count too.
  - **All channels:** a gap shifts every channel, also one that happens to
    keep tracking (a gap of whole code periods) – its time mark would be
    off by the gap. So every satellite is re-acquired at its known Doppler
    and keeps its ephemeris; the time mark returns with the next subframe.
  - **Guard:** the gap is a note, not a finding, with two thresholds (see
    [stage 6 guard](stage6_guard.md)).

  Details that a replay with a synthetic jump (3.24 ms skipped,
  `test_signal_jump_recovery`) brought out:
  - The Doppler comes from the last second at full level – the weak phase
    before a declared loss can last several seconds, and the loop wanders
    off in it. The search only supplies the code phase: from 1-ms blocks
    its Doppler is good to some ten Hz, and a start that far off left a
    channel without bit sync.
  - A channel whose C/N0 just fell below 30 dB-Hz and more than 10 dB under
    its own level is left out of the position: without that, the 4–5 s
    between the jump and the declared loss gave positions 0.5–1.3 km off.
  - The Kalman filter, the carrier smoothing and the code-minus-carrier
    history are restarted: the clock jumped, and continuing the filter gave
    a first position 480 km off.

  Result for jumps at 7 s and at 10 s: the gap is seen 0.2–0.5 s after the
  jump, all five satellites are back within another 0.2 s and catch the
  next subframe, the positions are within 2–4 m again, and the guard stays
  green. Before the early detection the losses were only declared after
  2–5 s; a satellite then often missed the next subframe, and with four
  satellites in the meantime the error grew to 20–60 m.
- **Diagnostics.** Overruns, blocks dropped because the receiver fell
  behind, and signal that is shorter than the wall clock are reported the
  moment they happen.

**60-minute run (13 December 2026).** 29 data gaps, all detected; the short
ones (3–42 ms) bridged as planned. Most gaps came in bursts during satellite
searches: the tracking then reached 132 % of a core, the thread collecting
the split bands got too little time, the split process stalled, and the
buffer of `hackrf_transfer` overflowed – 5.6 s of signal in the hour. Since
then the queue between split process and receiver holds 10 s instead of 2 s,
and on macOS the search process ran in the background band (efficiency
cores; since 25 December 2026 only when the receiver falls behind). Epochs with PDOP above 100 are dropped (`LiveParams.max_pdop`): after
the losses, fixes with PDOP 749 and 3592 had reached the display, up to
1845 km off.

**Second 60-minute run (the same evening).** The split process lost no
signal at all (first run: 5.6 s). 12 data gaps remained (first run 29), of
3–45 ms, mostly during satellite searches, 9 satellite losses (41), positions
within 0.6 m east, 0.3 m north and 0.2 m up. Some of the gaps may have come
from test runs started on the same Mac during the run. Four guard alarms
were still consequences of gaps; three causes are fixed since:

* A piece lost below the 0.2 s that are reported still stepped the clock by
  108 ms. The guard now gets the deficit of the signal against the wall clock
  with every block, and a clock step after a gap may be as long as the
  deficit grew since the last step.
* The common C/N0 alarm came 1.2 s before the receiver detected the gap (the
  channels fade first). A gap now withdraws a C/N0 alarm of the last 6 s.
* With the 10-s queue, signal on its way from the split process was taken for
  lost signal. The backlog now counts the band samples the split process has
  already sent.

The fifth alarm was a real one: a narrow line 441 kHz below L1, 22 dB above
the noise, probably a device nearby; no satellite was affected.

The B1I search uses the frequency offset of the GPS search scaled to
1561.098 MHz; D1 is decoded every 2 s from the stored window, subframes
are collected by absolute code period, the ephemeris is complete after
subframes 1–3 of one frame (at most 30 s). The BeiDou Klobuchar of D1 is
used if no BDGIM came from B1C. The streaming split agrees bit for bit
with the file split in a thread; through the process the bands are int8
like the band files (tests `tests/test_live_wide.py`).

### Wideband mode read through libhackrf (25 December 2026)

First runs at 20 MS/s with the reading program of our own ([stage 5](stage5_live.md)); one
HackRF, L1 antenna indoors at the window; other programs took 6 to 7 cores in the mean.

* **Recording, 180 s:** complete, no overrun. Whether it had gaps is not known: an earlier
  version of this text said "no gap", but the search had looked at the centre of the recording
  (1568.259 MHz), where there is no GPS signal. The recording is deleted. For a valid check
  see [below](#ten-minutes-at-20-mss-checked-for-gaps-25-december-2026).
* **Live, 300 s:** 7 overruns, the longest 655104 bytes (16 ms). All satellites were lost
  or jumped several times, the first position came after 165.8 s.

**Most likely cause of the overruns.** The HackRF has transfers for 26 ms at 20 MS/s. libusb's
own thread, which takes the finished ones, ran at normal priority (seen with the real
HackRF, not receiving). In the live mode split, tracking and search together with the other
programs kept all cores busy. Test with the recording played back by a stand-in for the library
that has such a thread, 26 threads of other programs for 54 s, one run each:

| The thread of the library | lost | latest |
|---|---|---|
| normal priority | 16.6 s | 150 ms |
| with precedence (`priority.prefer_all`) | 0 | 0.05 ms |

**Second finding.** In the same test the split process dropped 5 s, because its queue holds
2 s and the split took almost a whole core. It now lets the samples wait in the reading program
(up to 10 s more); then nothing was dropped, with up to 9.7 s waiting. Waiting samples count as
backlog, so the receiver does not report them as lost.

**Repeated live with the same HackRF** (18:13, 300 s, both changes in):

| | 17:09, before | 18:13, after |
|---|---|---|
| Overruns | 7 | 0 |
| First position | 165.8 s | 47.8 s |
| Positions | 105 | 252 |
| Horizontal error, median / 95 % | 12.6 / 58 m | 7.3 / 24 m |
| Load of the split process | 76 % of a core | 30 % |
| Other programs, mean / highest | 6.1 / 8.9 cores | 1.0 / 6.3 cores |

Of the satellites tracked, G26 (28 dB-Hz) and C36 (no secondary code sync) were lost, neither
at an overrun. The computer was far less busy in the second run, so a third one followed.

**Under full load** (18:32, 300 s, the same HackRF): from 60 to 240 s, 26 threads of a load program
ran as well; programs other than GNSS-Lab took 8.7 of the 10 cores in the mean.

* **No overrun, nothing dropped or filled.** The run of 17:09 had 7 overruns with 6.1 cores taken.
  Precedence for all threads of the reading process therefore also holds with a real HackRF.
* First position after 38.8 s, 261 positions, horizontal error 7.3 m median, 40 m at 95 %.
* The five satellites tracked before the load all stayed through it; G27 (27 dB-Hz) was
  lost at 290 s, after the load.
* **What suffers is the satellite search:** it ran without precedence on purpose. The BeiDou search
  took 211 s and ended only with the load. Its 4 satellites (B1C) were taken then, at
  240 s; until then five satellites had to do, which explains the larger error at 95 % at
  least in part. Four satellites of the next search (B1I, 254 s) were refused, because the
  compute load was just above the limit (86 %, limit 80 %); other programs took up to 6.6
  cores at that time. (An earlier version of this text had mixed up the two searches.)
  The cause and the change: [stage 5](stage5_live.md#search-on-the-fast-cores-25-december-2026).

**Repeated with the search on the fast cores** (22:26, 300 s, same load from 60 to 240 s, an
emulator took about 5 more cores until the load began): **a failure, 85 of 300 s of signal lost.**

* The searches were fast (GPS 2.2 s, Galileo 1.7 s, BeiDou 15.9 s, B1I 0.9 s), 8 satellites after 24 s,
  first position after 47.8 s.
* 7 overruns, 6 at 4.5 s and 1 at 55.6 s, both times before the load and while a search ran on
  the fast cores. Whether the search causes them is open.
* From 56 s on the receiver was behind and the search went to the efficiency cores, as
  planned. From 123 s on signal was lost all the same, until no satellite was left.
* **Cause of the large loss: the split into the two bands has no reserve.** It took 85 % of a core in
  this run and 79 % in the good one of 18:32 (without load 30 %); above 100 % the RAM buffer of 10 s
  runs full. In a replay under the same load the split took 73 and 90 % with the
  new search, 96 and 89 % with the old one: the search is not the reason.
* The computer itself gets slower under lasting load: the same calculation in a thread with
  precedence took 47 ms before, 65 ms at the start and 82 ms after 80 s of load. Precedence gives
  a thread a core, not a fast one.

### Split with a sixth to a third of the computing (25 December 2026)

Until then each band was mixed and filtered on its own at 20 MS/s, with a large Fourier
transform forth and back. Now (`wideband.BandFilter`) one transform of 20 000 samples (1 ms, bins of
1 kHz) serves both bands: mixing is a shift by ±7161 bins, the low-pass a product, the decimation an
inverse transform of only 4000 points, and the bins beyond ±2.6 MHz (below −110 dB)
are left out. The pieces fit into the processor's cache.

| Split, share of a core | before | now |
|---|---|---|
| alone, two passes | 44 / 26 % | 7.6 / 7.9 % |
| live replay under 26 load threads, 66 s, two runs each | 73–96 % | 18 / 17 % |

The bands are the same: largest difference 0.0004 LSB, 99.998 % of the int8 values identical,
the rest differ by one step on the edge of rounding. Nothing was dropped in the replays, and the
receiver no longer fell more than 1 s behind (before in both runs that report it).

**With the HackRF** (23:00, 300 s, the failed run of 22:26 repeated: 26 load threads from 60 to 240 s; other
programs took up to 7.9 cores in the first minute as well):

* **No overrun, nothing dropped or filled.** Split 18 % of a core over the whole run (85 and
  79 % in the two runs before), tracking 39 %.
* First position after 35.8 s, 264 positions without a pause; horizontal error 4.8 m median, 19 m at
  95 % (the run of 18:32 against the same reference: 6.4 and 41 m).
* The 7 overruns of the run at 22:26 did not come back, although searches ran on the fast cores in
  the first minute with 5 to 8 cores taken by other programs. One run does not rule the search out.
* **Under full load the search still starves:** the BeiDou search took 218.8 s, as before the change
  (211 s), and ended with the load. It begins before the load, but the load threads have a
  higher priority. After the load: B1I 7.3 s, GPS 0.9 s, Galileo 7.9 s.
* No satellite was refused for load, so taking them later was not seen in this run.

**Once more with the search at the priority of a window** (26 December 2026, 00:40, same load from
60 to 240 s; other programs took about 5 cores before and after it):

* No overrun, nothing dropped or filled; split 20 % of a core. 261 positions without a pause,
  the first after 39.8 s; horizontal error 9.8 m median, 18 m at 95 %.
* The BeiDou search took 25.7 s and was finished before the load. **Whether a search now gets on
  under full load was not shown:** from 52 s on the tracking load was mostly above the limit of 80 %, so
  no further search started.
* Refused satellites seen live for the first time: 6 found satellites were refused, 3 of them were
  taken 10 to 97 s later (C34 on B1I, C31, C21), two of them under full load. All 11 channels
  stayed to the end.
* The tracking took 85 % of a core for 10.3 channels under load, 8.2 % per channel; in the runs of
  18:32 and 23:00 it was 7.3 % under load. The run of 18:13 without load threads needed 3.9 %.

**Why a channel costs twice as much beside other programs.** The same calculation with the
precedence of the tracking, repeated for 5 s each (26 December 2026, an emulator with 2.5 cores
running beside it; compute time is a share of the time):

| Other load | Compute time | Clock of the core | Duration |
|---|---|---|---|
| none added | 25 % | 2.18 GHz | 9.5 ms |
| none added | 85 % | 4.09 GHz | 5.2 ms |
| 4 threads | 85 % | 3.63 GHz | 5.6 ms |
| 16 threads | 85 % | 3.30 GHz | 6.3 ms |
| 26 threads as in the live runs | 85 % | 2.51 GHz | 8.4 ms |

The calculation always ran on a fast core and did the same work per clock cycle (7.1 to 7.4
instructions), and in a run before it the CPU time was equal to the elapsed time: it does not wait, the Mac
lowers the clock. It does so when all cores are busy, the more the longer it lasts, and also
when there is little to do. The precedence cannot change that; only less computing per
channel helps. The clock was not recorded in the live runs themselves.

**With the cheaper tracking** ([stage 2](stage2_tracking.md#replicas-used-again-26-december-2026);
26 December 2026, 01:45, HackRF B, same load threads from 60 to 240 s):

| | 00:40 | 01:45 |
|---|---|---|
| Channels under load | 10.3 | 11.4 |
| Tracking under load (mean, maximum) | 85, 93 % | 60, 78 % |
| per channel | 8.2 % | 5.2 % |
| Satellites refused for load | 6 | 0 |
| Overruns, dropped, filled | 0 | 0 |
| Horizontal error, median and 95 % | 9.8 and 18 m | 8.7 and 33 m |

* **A search under full load was seen for the first time since the new priority:** BeiDou, 7 PRNs
  with 200 ms, started and finished within the load after 82.6 s; it found C34, which was tracked from then on.
  That is still slow. The 211 and 219 s before were searches of two stages, so the
  times cannot be compared directly.
* The largest errors (up to 43 m) belong to the first minute; under load the median was 5.2 m.
* At 189.7 s, under load, the receiver was 1.1 s behind real time for a moment. It caught up, nothing was
  lost. No search was running then; the cause is open.
* C42 was lost after 266 s at 21 dB-Hz.

### Ten minutes at 20 MS/s checked for gaps (25 December 2026)

Recording of 600 s (18:40, HackRF B, wideband plan, read through libhackrf): complete, 0
overruns, RAM buffer at most 4 MB. Other programs took 2.8 cores in the mean, 9.1 at most.

* **`gnsslab gaps` could not check it.** On the wideband file it searched at the wrong
  frequency; on the L1 band taken out with `gnsslab split` the satellites (31–35 dB-Hz) were
  too weak for its probes of 20 ms. Not one probe was usable, yet it said "no gaps found". It
  now refuses a recording whose centre is not L1, counts the usable probes and says "not
  checked" below 80 %. (Since the same evening it can check such recordings, see below.)
* **Checked instead** with a script: code phase of 2 to 4 satellites every 0.25 s from 120 ms
  each, a gap being the same jump in at least two of them. 2364 of 2366 steps could be tested:
  **no gap.** Blind only for gaps of whole milliseconds and below about 0.6 µs.
* **Control:** in copies of ten sections of 60 s, 0.05, 0.6 and 5.2 ms were cut out; all 30 cuts
  were found and nothing else (the first section with probes of 60 ms).

Recordings on 18 December had 0.3 to 1.4 gaps per minute, so about 3 to 14 would have been
expected here. That speaks for the new way of reading, but gaps came in clusters, and it is
one recording. Of the entries "0 gaps" of that table, the one at 10 MS/s is most likely
right: the saved result shows 6 satellites found, and minutes before and after the same search
found gaps with almost the same ones. For the RAM disk no result was kept: not verifiable.

**Built into `gnsslab gaps` and `gnsslab split`.** If fewer than 80 % of the short probes are
usable on L1, the search repeats itself with long ones (120 ms every 0.25 s, satellites
searched anew every two minutes). The change from the old to the new code phase must stand
out by 4 sigma on both sides of the gap; the whole ms come from the bit edges of at least
two satellites. Tried with:

| signal | cut out | result |
|---|---|---|
| artificial, 30–33 dB-Hz, 5 recordings of 30 s | 15 gaps: 0.05, 0.6 and 5.2 ms | all found, moment within 2 ms, length within 0.1 samples |
| artificial, 31–33 dB-Hz, 30 s | nothing | no gap |
| artificial, 24–25 dB-Hz | 0.77 ms | "not checked" |
| L1 recording of 21 December (4 MS/s), 3 sections of 60 s | 9 gaps, as above | all found, moment within 2 ms, length within 0.1 samples |
| the same recording, all 600 s | nothing | no gap, 2397 of 2397 steps checked (short probes: 1 of 2401 usable) |

**Older recordings checked again.** All 13 kept recordings of 11 to 22 December for which the
search has a band, 30 to 240 s long: every earlier result was right.

| Recording | usable probes | gaps |
|---|---|---|
| L1, 11 December, wideband (split) | 960 of 960 | the three known ones |
| L1, 14 December, 184 s | 735 of 735 | none |
| L1, 17 December, 60 s | 240 of 240 | none |
| L1, 21 December, 60 s (stage 16, step 1) | long ones needed: 212 of 233 | none |
| L1, 21 December, 180 s | long ones needed: 714 of 714 | none |
| L1, 21 December, 2 × 30 s | long ones needed: 113 of 113 each | none |
| L2C, 20 December | 500 of 500 | none |
| L5, 17 December | 480 of 480 | the known one (9.039 ms) |
| E5b, 19 December | 480 of 480 | the known one (22.358 ms) |
| B3I, 22 December | 480 of 480 | the known one (11 µs) |
| GLONASS, 12 December | 240 of 240 | none |
| GLONASS, 17 December | 480 of 480 | the two known ones |

On the four L1 recordings that needed the long probes the old search would have had too few
usable ones for its "no gaps found".

It takes about 6 minutes for 10 minutes of recording at 4 MS/s. Limits: a gap of exactly
whole milliseconds does not move the code phase and stays unseen; two gaps within about a
second may be reported as one or not at all; the other bands have only the short probes.

## Open

- D2 (GEO satellites on B1I, with the differential corrections and the
  ionospheric grid over China) is a **beta** feature, tested only with
  synthetic signals (see above); it needs a real GEO recording from Asia or
  the Pacific.
