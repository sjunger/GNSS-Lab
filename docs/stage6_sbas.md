# Stage 6D – EGNOS / SBAS

EGNOS satellites are geostationary and transmit on L1 with C/A codes of the
GPS family. They transmit no ranging message here. What they carry is corrections and
integrity data for GPS. This stage receives them from the same recording as
GPS and applies the satellite corrections in the position.

```bash
gnsslab sbas rec.bin --doppler -500          # decode, list the corrections
gnsslab pos  rec.bin --sbas                  # position with EGNOS corrections
```

`--doppler` is the receiver's frequency offset (the Doppler of a GEO
satellite is only a few Hz). Without it the search covers ±6 kHz.

## Codes

SBAS PRNs use the GPS Gold codes. The G2 sequence is delayed by a fixed
number of chips instead of being tapped (RTCA DO-229). `cacode.py` holds the delays for
PRN 120–148. The test checks the first 10 chips of all of them against a
second, independent table. For PRN 149–158 the two tables at hand disagree,
so these PRNs are left out. EGNOS uses PRNs in the range 120–138.

## Signal and decoding

- 250 bit/s, convolutional code rate 1/2, K = 7 (171/133 octal) → 500
  symbols/s, one symbol per 2 code periods, no interleaving.
- Tracking: the GPS loop with a symbol boundary at 2 ms (`SbasTracker`):
  - coherent integration over one symbol;
  - PLL 5 Hz, FLL assist 0.5 Hz;
  - the false-lock detector of GPS (made for 20 ms bits) is switched off.
- Viterbi over the continuous stream (unknown start state). Both symbol
  pairings and both polarities are tried.
- Message: preamble (0x53, 0x9A, 0xC6 in turn), 6-bit type, 212 data
  bits, CRC-24Q.
- Symbol boundary: the phase reversals of consecutive code periods pile up
  at one of the two positions. The boundary is accepted when the difference
  of the two counts exceeds 6 × √(sum), i.e. 6 standard deviations of pure
  noise. A fixed ratio failed for S148 at 30 dB-Hz (2143 against 1588 after
  20 s). At that level the statistics need about 9 s, so an SBAS channel is
  given up only after 15 s without a boundary.

Every SBAS satellite keeps its own state: mask, fast and long-term
corrections, test mode. Providers use different masks, and one may be in
test mode while another is operational. For each GPS satellite the newest
fast correction from a satellite that is not in test mode is used.

## Corrections

| Type | Content | Use |
|------|---------|-----|
| 0 | do not use (test) | corrections of *this* SBAS satellite are not used for 60 s (`--sbas-test` overrides) |
| 1 | PRN mask, IODP | order of the corrections |
| 2–5 | fast corrections PRC (0.125 m), UDREI | added to the pseudorange; timeout 18 s; UDREI 14/15 = not used |
| 24/25 | long-term: δx, δy, δz, δaf0 (and rates) per IODE | added to satellite position and clock if the IODE matches the broadcast ephemeris |
| 18 | IGP mask per band, IODI | which grid points the delays of type 26 belong to |
| 26 | vertical delays (0.125 m) and GIVEI of 15 grid points | slant delay at the pierce point replaces Klobuchar (all satellites, GPS and Galileo); timeout 600 s |
| 7 | system latency, degradation factor AI per satellite | ε_fc in the error budget |
| 10 | degradation parameters | ε_ltc, ε_er, ε_iono and the RSS flags in the error budget |
| 9 | GEO position, velocity, acceleration, clock, URA | SBAS satellite as ranging source (`--sbas-ranging`) |
| 27 | service message: regions, priority, δUDRE inside/outside | σ_UDRE × δUDRE at the user position |
| 12 | SBAS network time − UTC, GPS time of the message | SNT − GPS in the GEO clock (ranging); shown by `gnsslab sbas` |
| others | time, almanac | counted |

Range-rate correction (RRC): not applied. In the recording of 11 December
2026 EGNOS sends B_rrc = 0. Its fast corrections change in steps of
0.125 m, and only in about 5 % of the 4-s updates. A rate taken from two
messages would be mostly quantisation noise (0 or ±3 cm/s). Its degradation
term ε_rrc (DO-229 A.4.5.1.2) is in the error budget all the same:
- ε_rrc is 0 when the IODFs of the last two fast corrections follow each
  other (mod 3), that is, when no correction was missed.
- The formula is the same as on the gAGE/UPC SBAS slides. Those slides write
  "mod 2" for the IODF test. Since the IODF counts 0, 1, 2 (3 = alarm), that
  would flag every step from 2 to 0 as a gap, so mod 3 is kept.
- Otherwise ε_rrc = (a·I_fc/4 + B_rrc/Δt)·(t − t_of).
- With IODF 3 (alarm) the rule around I_fc/2 applies.
- For EGNOS it is 0 almost always.

I_fc is the precision approach time-out of the fast corrections, from type
7 (ICAO Annex 10 App. B, table B-95). The draft ICAO SBAS authentication
SARPs say so in a note to the broadcast interval table, and set the maximum
broadcast interval of fast corrections to I_fc/2. Up to 11 December 2026
GNSS-Lab took I_fc as that broadcast interval (6 s for EGNOS). The time-outs
were the same either way, but ε_rrc was too small by a factor of 2 in the
a·I_fc/4 term, and the IODF 3 rule tested Δt against 3 s instead of 6 s.
Now: fast correction time-out 1.5·I_fc, ε_er threshold I_fc; EGNOS AI 15 →
I_fc 12 s, so 18 s and 12 s as before. See
[sbas_message_types.md](sbas_message_types.md) for which rows are confirmed.

Type 12: SNT − GPS = (A0 + A1·Δt) of type 12 minus that of the GPS UTC
parameters. It goes into the GEO clock when SBAS satellites are used as
ranging sources, and only below 1 µs. The message also carries the GPS week
and time of week. In the recording they match the reception time exactly,
which confirms the field layout (see [sbas_message_types.md](sbas_message_types.md)).

Not done: the covariance term of type 28 (EGNOS does not send type 28).
Not checked against a source: I_fc for AI 1–13 and the corners of a type 27
triangle; see [Open points](sbas_message_types.md#open-points).

## Service regions (type 27, δUDRE)

A set of 1–8 type 27 messages with the same IODS describes regions, each
by two corners (latitude 8 bits, longitude 9 bits, in degrees) and a shape
bit (quadrangle or triangle), and per message a priority code and two
δUDRE indicators (inside, outside). The indicator maps to a factor
1, 1.1, 1.25, 1.5, 2, 3, 4, 5, 6, 8, 10, 20, 30, 40, 50, 100.

- Only a complete set counts (all message numbers 1…N with one IODS); a
  new IODS voids the old set. Timeout: 86 400 s.
- Of the regions that contain the user, the one with the highest priority
  wins, then the smallest factor. Outside all regions: the outside factor of
  the messages with the highest priority.
- σ_UDRE is multiplied by δUDRE before the degradation terms are added.
- A quadrangle has the corners (lat1, lon1), (lat1, lon2), (lat2, lon1),
  (lat2, lon2).
- Triangle: coordinates 1 and 2 are two of its corners. The third is
  (lat1, lon2) or (lat2, lon1); no freely available source says which.
  Points on the diagonal are inside either way. Elsewhere in the rectangle
  the program uses the larger of the two possible δUDRE values, which is
  conservative. EGNOS sends quadrangles only (see below), so this does not
  matter here.

Received on 11 December 2026 from S121 and S136: one message (1 of 1,
IODS 0, priority 0) with one quadrangle 20°…72° N, 40° W…40° E; δUDRE
inside 1, outside 100. That is the EGNOS service area: inside nothing
changes, outside the corrections are practically useless for integrity.

## Ionospheric grid

Type 18 says, per IGP band, which grid points (IGPs) are in use; type 26
sends their vertical delay and GIVEI, 15 per block, in mask order. The band
definitions (11 bands, 201 mask bits each: meridians every 5° or 10° for
bands 0–8, parallels from 60° N/S for bands 9–10) are those of RTCA DO-229
appendix A. They were taken from RTKLIB `src/sbas.c` (T. Takasu,
BSD-2-Clause) as a table of facts; the code here is new.

Per satellite:
1. Pierce point at 350 km height and obliquity
   F_pp = 1/√(1 − (R_E·cos E / (R_E + 350 km))²).
2. The four surrounding grid points (5° cells within ±55° latitude, 10°
   up to ±75°); with one missing, the triangle of three (DO-229 A.4.4.10).
   Between 75° and 85° the values on the 85° parallel are interpolated from
   the grid points 90° apart; beyond 85° the four 85° points around the pole
   are weighted with x = (λ − λ₁)/90°·(1 − 2y) + y, y = (|φ| − 85°)/10°
   (equal weights at the pole).
3. Bilinear weights: vertical delay τ = Σ w·τ_IGP and
   σ²_UIVE = Σ w·σ²_GIVE.
4. Slant delay F_pp·τ, variance F_pp²·σ²_UIVE.

The grid comes from the newest SBAS satellite not in test mode. Where the
pierce point is not covered, the Klobuchar model stays. The grid is used for
Galileo too: the delay depends only on the frequency, which is the same.

On the recording (10 December 2026, evening) EGNOS sent grid points in bands
3, 4, 5, 6 and 9, 287 in all, over Europe, North Africa and the Atlantic.
Near Düsseldorf the slant delay from the grid was 0.5–1.3 m at night.
A full set of grid points takes several minutes: types 18 and 26 come
every few seconds, but there are many blocks.

## Integrity: protection levels

With `--sbas` (pos and live) and the check box *EGNOS*, every position gets a
horizontal and a vertical protection level (RTCA DO-229, appendix J,
simplified). They are computed over the GPS satellites of the solution that
have an EGNOS correction. Galileo and uncorrected satellites are not covered
by EGNOS integrity and are listed as "not covered".

Error budget per satellite (σ², added):

| Term | Model |
|------|-------|
| UDRE | σ²_flt = (σ_UDRE·δUDRE + ε_fc + ε_rrc + ε_ltc + ε_er)², or the sum of the squares if type 10 sets RSS_UDRE. σ_UDRE per UDREI (UDREI 5 → 0.91 m); ε_fc = a·(t − t_u + t_lat)²/2 with a from type 7 (without type 7 the largest, 0.0058 m/s²); ε_ltc from the age of the long-term correction (type 10: C_ltc, I_ltc; for GEO C_geo, I_geo); ε_er = C_er beyond the precision-approach time-outs (fast I_fc, long-term 240 s); ε_rrc (see Corrections) |
| ionosphere | EGNOS grid: F_pp²·σ²_UIVE, per grid point (σ_GIVE + ε_iono)² or σ²_GIVE + ε²_iono (RSS_iono), ε_iono = C_iono_step·⌊Δt/I_iono⌋ + C_iono_ramp·Δt. Where the grid does not cover the pierce point: Klobuchar, max((T/5)², (F_pp · τ_vert)²), τ_vert = 4.5 m at 20–55° latitude |
| troposphere | (0.12 m · mapping function)² |
| receiver | DLL noise of this receiver (spacing 1 chip, 0.5 Hz, from C/N0) plus the DO-229 multipath model 0.13 + 0.53·e^(−el/10°) m |

Weighted geometry D = (Gᵀ W G)⁻¹ in east/north/up/clock:
- HPL = 6.18 · d_major (en route / non-precision; 6.0 for precision
  approach is given as `hpl_pa`);
- VPL = 5.33 · d_U.

The protection levels describe a weighted single-epoch solution with this
error budget. The displayed position (Kalman filter, carrier smoothing) is
usually better, so the levels bound it conservatively.

Without the EGNOS grid the ionosphere dominates. A certified receiver also
needs the type 10 degradation terms and its own certified noise model.

Replay of the recording, Klobuchar ionosphere only (first version, 300 s,
mostly 4–5 GPS satellites, PDOP about 5.8):

| | median | maximum |
|---|---|---|
| HPL | 166 m | 275 m |
| VPL | 106 m | 240 m |

- Available in 141 of 173 epochs. Before that, fewer than 4 satellites had
  EGNOS corrections.
- σ in the middle epoch: UDRE 0.91 m, ionosphere 5.5–11.4 m (low satellites
  highest), troposphere 0.15–0.48 m, receiver 1.6–4.9 m.
- The deviation from the mean position never exceeded HPL or VPL. The mean
  stands in for the unknown true position.

With the grid and type 7 (whole recording, 890 s):

| | median | maximum |
|---|---|---|
| HPL | 85 m | 275 m |
| VPL | 75 m | 240 m |

- Available in 731 of 763 epochs; the grid covered 71 % of the satellites
  (Klobuchar for the rest, mostly in the first minutes).
- Ionosphere σ per satellite dropped from 5.5–11.4 m to 0.8–1.8 m. Now the
  receiver noise (1.9–3.9 m at 30–41 dB-Hz) dominates, then UDRE (1.0 m).
- Once all five satellites were in use (PDOP 3.3): HPL 55 m, VPL 32 m.
- The deviation from the mean position never exceeded HPL or VPL.
- The maxima are from the first minutes, before the grid had arrived.
- Position, same replay without `--sbas` for comparison: the mean of the
  last 30 solutions differs by 1.5 m horizontally and 3.5 m in height
  (higher with EGNOS: the grid delay at night is smaller than the Klobuchar
  minimum). The spread at the end (9.5 m east) is the same in both runs; it
  comes from PRN 26 joining with 30 dB-Hz, not from EGNOS. Without a
  surveyed reference point it is not possible to say which is closer.

## SBAS satellites as ranging sources

With `--sbas-ranging` (pos and live) the SBAS satellites are used like
GPS satellites: they carry a C/A code and are tracked anyway.

- Satellite id S120–S158 (internally 200 + PRN, so that they do not
  collide with Galileo E20–E36).
- Orbit: the state vector of type 9 at t0 (time of day, ×16 s):
  x = x₀ + v·Δt + a·Δt²/2. Clock: a_f0 + a_f1·Δt. The data set with the
  nearest t0 is used; older than 360 s: not used.
- Satellite time: the first symbol of each message leaves the satellite at
  a whole second of SBAS network time (DO-229 A.4.3.2). The second is the
  one about 0.125 s before the reception time (known from the GPS
  satellites); from there 1 ms per code period.
- Corrections: fast and long-term corrections apply if the SBAS satellite
  is in the PRN mask; then it also counts in the protection levels.
- URA 15 in type 9 means "not for ranging". Such a satellite is not used;
  `--sbas-ranging-anyway` uses it anyway, as an experiment.

The tests check the model (an exact solution with a GEO satellite) and
the time mark. With a real recording (11 December 2026) EGNOS indeed
sends URA 15 for S121 and S136, with velocity, acceleration and clock
terms all zero: only a coarse position. `--sbas-ranging-anyway` shows
what that means. S121 is rejected in nearly every epoch with a residual
of about −1.6 km. S136 is kept, since with only 5–6 GPS satellites it
cannot be outvoted. It then pulls the position about 3 km sideways and
4 km down, and pushes GPS satellites out as outliers. So EGNOS cannot
serve as a ranging source, which is what URA 15 says. The default (not
used) is right.

## Live operation

```bash
gnsslab live --system both --sbas            # or tab 6, check box "EGNOS"
```

- The SBAS search waits until the receiver's frequency offset is known
  (position fix, GPS search or stored drift). It then searches PRN 120–148
  in 200 ms within ±1.5 kHz of the offset, as a background job like the
  satellite search. Without a known offset it searches ±6 kHz after 60 s.
  Up to three SBAS satellites are tracked; the others are searched again
  every 2 minutes. A search without any result is repeated after 20 s, with
  ±6 kHz until the first fix (the offset from the GPS search can be 2–3 kHz
  off), and again right after the first fix.
- Every 2 s each SBAS channel decodes the newest 2000 symbols (4 s). Every
  message lies whole in one of these windows; messages already taken are
  recognised by their time stamp. The symbol pairing is kept in absolute
  symbol numbers. Kept relative to the window, it broke as soon as the window
  start moved by an odd number of symbols: in the first replay only one
  message per satellite was decoded.
- The messages get their GPS time from the position fix. Before the first
  fix they take it coarsely from the time mark of a GPS satellite plus 75 ms
  travel time (a few 10 ms off, enough for the ages of the corrections).
  The corrections and the ionospheric grid thus build up before the fix.
  Without any time mark the newest 600 messages wait. Checked on a 3-minute
  recording (11 December 2026): the coarse time of each of the 4 GPS
  satellites was −0.3 … +8.6 ms off the time of the later fixes. The SBAS
  messages were used from 14.7 s, the first fix came at 66.8 s.
- Display: a line "EGNOS: …" with the state of each SBAS satellite, and in the
  channel table "EGNOS" for every GPS satellite whose correction applies
  now (column OSNMA/EGNOS).

Replay of the 15-minute recording (240 s, as fast as possible):
- S121, S136 and S148 found 5 s after the search started. The first
  messages came 4 s later.
- S148 recognised as test mode.
- 12 GPS satellites corrected.
- Mean position with EGNOS 0.6 m east and 1 m higher than without, same
  spread.
- Compute load 41 % of one core (the SBAS search runs in the search process).

## Result with a real recording (10 December 2026, 15 min)

| Satellite | messages with valid CRC |
|-----------|-------------------------|
| S121 (EGNOS) | 877 of 898 |
| S136 (EGNOS) | 895 of 898 |
| S148 (about 30 dB-Hz) | 72 of 116 in 2 minutes, all type 0 (test mode) |

- No type 0: EGNOS was operational.
- Mask: GPS 1–32 plus S121 and S136.
- Fast corrections for 12 GPS satellites, mostly within ±1.3 m.
- Long-term corrections in the metre range.
- The IODEs of the long-term corrections are those of the broadcast
  ephemerides decoded from the same recording: G02 59, G08 45 and G16 41.
  This confirms the field layout.

Position, 592 epochs with only 4 GPS satellites (PDOP 5.6):
- With EGNOS the mean moved by about 1 m.
- The spread (about 20 m east) is dominated by code noise at 33 dB-Hz.
- With this weak sky an accuracy gain cannot be measured. That needs a
  recording with more satellites.

Before the tracking was changed, half of the messages failed the CRC. With the
GPS false-lock detector, 180° phase slips occurred, which broke the
messages around them.

## Second recording (11 December 2026, 15 min)

| Satellite | C/N0 (median) | messages |
|-----------|---------------|----------|
| S121 (EGNOS) | 36 dB-Hz | corrections for 14 GPS satellites, grid 140 points |
| S136 (EGNOS) | 38 dB-Hz | the same |
| S148 | 34 dB-Hz | 897 messages, all type 0 (test mode) |

Messages per type: 0 897, 1 23, 2–4 about 450 each, 7 23, 9 23, 10 23,
12 10, 17 10, 18 48, 25 94, 26 185, 27 9.

- Type 7: t_lat = 3 s; a_I index 15 (5.8 mm/s²) for every satellite. That
  is the value assumed so far when type 7 was missing.
- Type 10: B_rrc 0, C_ltc_lsb 0.358 m, C_ltc_v0 0.958 m, I_ltc 120 s,
  C_geo_lsb 0.177 m, C_er 0, C_iono_step 0.657 m, I_iono 300 s,
  C_iono_ramp 0. RSS_UDRE and RSS_iono are not set.
- Type 9: URA 15 (see "SBAS satellites as ranging sources").

Live replay, 863 epochs, on average 5.7 GPS satellites, PDOP 5.4 (median):

| | without EGNOS | with EGNOS |
|---|---|---|
| spread east / north / up (1 σ) | 4.0 / 6.3 / 13.1 m | 4.0 / 6.7 / 13.4 m |
| residuals RMS (median) | 1.61 m | 1.55 m |

- With EGNOS the solution moves by 1.1 m to the west on average, and
  0.5 m in height (σ of the difference 0.5 / 0.6 / 1.9 m).
- The spread comes from the weak geometry and from code noise, so an
  accuracy gain cannot be measured here either.
- Protection levels: available in 862 of 863 epochs; EGNOS grid for
  82 % of the satellites; HPL median 46 m, VPL median 85 m. The deviation
  from the mean position never exceeded them. The maxima (HPL 323 m,
  VPL 761 m) are right after the first fix (PDOP 18). For the first
  three minutes HPL stays near 150 m while the ionospheric grid is still
  incomplete (see below); after that 40–55 m.

Build-up of the ionospheric grid after the start (third recording, 11
December 2026; pierce points for 12 azimuths × 3 elevations at 51.2° N
6.8° E):

| time after start | grid points | pierce points covered |
|---|---|---|
| 0–110 s | 0 | 0 of 36 |
| 120 s | 14 | 5 of 36 |
| 150 s | 63 | 27 of 36 |
| 240 s | 93 | 28 of 36 |
| 270 s | 132 | 36 of 36 |

EGNOS sends the IGP masks (type 18) band by band, and the delays (type 26)
only count once the mask of their band is known. For the first 2 minutes
the ionosphere therefore comes from Klobuchar with its large σ, and the
protection levels are larger (second recording: HPL about 150 m for
the first three minutes, then 40–55 m). The live status line and
the user interface now say so ("ionosphere: no EGNOS grid yet, Klobuchar"
or "EGNOS grid for 3 of 6 satellites").

In this recording only 1–3 GPS satellites could be tracked at the window,
so there was no position fix and no GPS time. The EGNOS messages were
received (S121, S136, S148 found 60 s after the start) but held back; the
summary now says "not used yet: GPS time unknown" instead of "no SBAS
messages".

Fourth recording (11 December 2026, 6 min, 4 GPS satellites, PDOP 8–10):
- The first SBAS search at 10 s used the offset of the GPS search (+2085 Hz;
  the true offset was −544 Hz) and found nothing. Before, the next search
  came only at 130 s. With the retry at ±6 kHz, S121, S136 and S148 were found
  at 35 s, before the first fix at 51 s.
- Protection levels then in 296 of 309 epochs (before: 187).
- Until the grid was complete (about 240 s) the status line said
  "ionosphere: no EGNOS grid yet, Klobuchar", with HPL about 400 m. After
  that HPL was 120 m and VPL 40 m.
- Type 12: SNT − UTC = 18 s + 21.4 ns; GPS week 400 and the TOW in the
  message match the reception time.
