# Stage 7 – BeiDou B1C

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
  syndrome over GF(64) with p(x) = 1 + x + x⁶. If it is not zero, it tries
  flipping up to three of the 12 least reliable bits. The CRC-24Q decides in
  the end. The encoder (H2⁻¹·H1 by Gauss–Jordan over GF(64)) reproduces both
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

## Open

- The EOP and BDT–UTC parameters are only decoded and shown; the receiver
  does not need them (UTC comes from the GPS leap seconds).
- BDGIM against an independent ionosphere map (for example an IGS map) has
  only been compared on synthetic values and one real recording.
- B1I (BeiDou-2 and the BDS-3 GEOs) is on another frequency (1561.098 MHz)
  and outside the HackRF's band at the GPS centre frequency and 4 MS/s.
