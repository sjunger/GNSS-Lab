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
| 18/26 | ionospheric grid | counted, **not applied** (the broadcast Klobuchar model stays) |
| others | integrity, degradation, GEO navigation, time, almanac | counted |

Not done:
- The ionospheric grid. The IGP band tables were not available reliably here.
- Degradation terms (types 7 and 10). The UDRE variance is used without them.
- Using the GEO satellites as ranging sources.

## Integrity: protection levels

With `--sbas` (pos and live) and the check box *EGNOS*, every position gets a
horizontal and a vertical protection level (RTCA DO-229, appendix J,
simplified). They are computed over the GPS satellites of the solution that
have an EGNOS correction. Galileo and uncorrected satellites are not covered
by EGNOS integrity and are listed as "not covered".

Error budget per satellite (σ², added):

| Term | Model |
|------|-------|
| UDRE | variance per UDREI from the fast corrections (UDREI 5 → σ 0.91 m) |
| ionosphere | Klobuchar instead of the EGNOS grid: max((T/5)², (F_pp · τ_vert)²), τ_vert = 4.5 m at 20–55° latitude |
| troposphere | (0.12 m · mapping function)² |
| receiver | DLL noise of this receiver (spacing 1 chip, 0.5 Hz, from C/N0) plus the DO-229 multipath model 0.13 + 0.53·e^(−el/10°) m |

Weighted geometry D = (Gᵀ W G)⁻¹ in east/north/up/clock:
- HPL = 6.18 · d_major (en route / non-precision; 6.0 for precision
  approach is given as `hpl_pa`);
- VPL = 5.33 · d_U.

The protection levels describe a weighted single-epoch solution with this
error budget. The displayed position (Kalman filter, carrier smoothing) is
usually better, so the levels bound it conservatively.

Without the EGNOS grid the ionosphere dominates. This is a NPA-level
budget, not the one of an EGNOS precision approach. A certified receiver also
needs the degradation terms and its own certified noise model.

Replay of the recording (300 s, mostly 4–5 GPS satellites, PDOP about 5.8):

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

## Live operation

```bash
gnsslab live --system both --sbas            # or tab 6, check box "EGNOS"
```

- The SBAS search waits until the receiver's frequency offset is known
  (position fix, GPS search or stored drift). It then searches PRN 120–148
  in 200 ms within ±1.5 kHz of the offset, as a background job like the
  satellite search. Without a known offset it searches ±6 kHz after 60 s.
  Up to three SBAS satellites are tracked; the others are searched again
  every 2 minutes.
- Every 2 s each SBAS channel decodes the newest 2000 symbols (4 s). Every
  message lies whole in one of these windows; messages already taken are
  recognised by their time stamp. The symbol pairing is kept in absolute
  symbol numbers. Kept relative to the window, it broke as soon as the window
  start moved by an odd number of symbols: in the first replay only one
  message per satellite was decoded.
- The messages get their GPS time from the position fix. Before the first
  fix the newest 60 messages wait.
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
