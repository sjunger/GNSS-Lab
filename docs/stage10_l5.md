# Stage 10 – GPS L5 and Galileo E5a (later BeiDou B2a)

The L5 band on 1176.45 MHz, from the band recording to a position: GPS L5
(source **IS-GPS-705J**, 1 August 2022) and Galileo E5a (source **Galileo
OS SIS ICD, issue 2.1**, November 2023) – alone or together from the same
file. BeiDou B2a shares the carrier and is the next step.

| Step | Content | Status |
|---|---|---|
| 1 | L5 codes I5/Q5 (XA/XB registers), NH10/NH20, test signal generator | done |
| 2 | Acquisition (I5 + Q5), tracking of I5 with NH10 symbol sync | done |
| 3 | CNAV: Viterbi, CRC-24Q, message types 10/11/30, orbit and clock | done |
| 4 | L5-only position, command line | done |
| 5 | Galileo E5a: codes, CS20 symbol sync, F/NAV, E5a-only and joint L5 + E5a position | done |
| 6 | Live operation and user interface | open |
| 7 | BeiDou B2a (B-CNAV2) | open |
| 8 | Real signals | open – needs a multi-band antenna |

Only synthetic signals so far: the antenna used for development covers
1561–1602 MHz, L5 lies 400 MHz below.

## Signal (IS-GPS-705J, 3.2–3.3)

Two components of equal power in quadrature, both 10230 chips at
10.23 Mchip/s (1 ms):

- **I5** carries CNAV at 50 bit/s, convolutionally coded (rate ½,
  constraint length 7, 171/133 octal) to 100 symbols/s. Every symbol is
  multiplied by **NH10** = 0000110101, one chip per millisecond.
- **Q5** is a data-free pilot with **NH20** = 00000100110101001110.

The codes are the modulo-2 sum of two 13-stage registers. XA
(1 + x⁹ + x¹⁰ + x¹² + x¹³) starts with all ones and is cut short after 8190
chips; XB (1 + x + x³ + x⁴ + x⁶ + x⁷ + x⁸ + x¹² + x¹³) runs its full 8191
chips and starts in a state of its own per satellite: all ones advanced by
the number of chips in table 3-Ia. The table also lists the first 13 XB
chips; `tests/test_l5.py` checks the generator against both columns.

## Band

| | |
|---|---|
| Centre | 1176.45 MHz (`gnsslab record --band l5`) |
| Sample rate | 20 MS/s, 20 MHz baseband filter |
| Main lobe | ±10.23 MHz – the HackRF keeps ±10 MHz of it |

Synthetic files can use less (`--fs 12M`); below about 10 MS/s the code is
cut too hard.

## Acquisition and tracking

The search correlates 1-ms blocks with both codes and adds their powers;
the NH codes do not matter for blocks summed non-coherently. Code Doppler
and the conversion of the frequency offset to ppm use the L5 carrier.

The tracker (`l5tracking.py`) follows **I5** like BeiDou B1I: in the FLL
phase the sign changes from millisecond to millisecond follow the NH10
pattern (changes where two neighbouring NH chips differ, plus symbol
changes at the symbol start). The position of that pattern is the symbol
start; from then on every prompt is multiplied by its NH chip and the PLL
integrates up to 10 ms coherently. The track's "bits" are the 10-ms CNAV
symbols.

The pilot Q5 is not tracked yet. That leaves half of the signal power
unused (C/N0 3 dB below the total) – a pilot tracker would be the next
improvement, and the condition for weak signals.

## CNAV (`cnav.py`, IS-GPS-705J 20.3)

Messages of 300 bits (6 s): preamble 10001011, PRN, type, TOW count, alert
flag, 238 bits of content, CRC-24Q. The convolutional code runs continuously
across message boundaries. A receiver that tracks I5 alone knows neither
which symbol of a pair is G1 nor the sign of the Costas loop: both pairings
are decoded, the preamble is searched in both polarities, and only messages
with a valid CRC and the satellite's own PRN count.

| Type | Content used |
|---|---|
| 10 | week, L1/L2/L5 health, t_oe, ΔA, Ȧ, Δn₀, Δṅ₀, M₀, e, ω |
| 11 | t_oe, Ω₀, i₀, ΔΩ̇, i̇, Cis, Cic, Crs, Crc, Cus, Cuc |
| 30 | clock (t_oc, af0–af2), T_GD, ISC_L1C/A, ISC_L2C, ISC_L5I5, ISC_L5Q5, Klobuchar α/β |
| 31–37 | clock only (the first 89 bits are the same) |

The TOW count × 6 s is the time at the start of the *next* message, so the
first symbol of a message is at 6 · TOW − 6 s – the time mark.

Orbit (table 20-II): semi-major axis A_REF + ΔA (A_REF = 26 559 710 m) with
its rate, mean motion Δn₀ with its rate, Ω̇ = Ω̇_REF + ΔΩ̇
(Ω̇_REF = −2.6·10⁻⁹ semicircles/s). Clock of the L5-I5 user (20.3.3.3.1.2.1):
Δt_SV = af0 + af1·Δt + af2·Δt² + Δt_r − T_GD + ISC_L5I5. The Klobuchar
delay is scaled by (1575.42 / 1176.45)² = 1.79.

The example signals send the types 10, 11 and 30 in turn, so a complete
ephemeris takes 18 s (real satellites vary the order; types 10 and 11 at
least every 48 s).

## Position

An L5 position is a GPS position with another signal: satellite ids
`L5_ID + PRN` (labels "G05 L5"), no inter-system bias. Synthetic result
(7 satellites, 22 s at 12 MS/s, Kalman filter): 0.00 km from the true
position, residuals 0.1 m RMS, clock drift exactly the simulated
+0.500 ppm.

A dual-frequency (L1 + L5, ionosphere-free) position needs both bands at
the same time – a second HackRF with a coupled clock (see the README).

## Galileo E5a (`e5a.py`, `e5atracking.py`, `fnav.py`)

E5a is the lower half of the AltBOC E5 signal; around its own centre
(1176.45 MHz, the L5 carrier) it looks like L5: E5a-I with data and E5a-Q
as pilot, both 10230 chips at 10.23 Mchip/s.

**Codes** (ICD 3.4.1, tables 15–17): two 14-stage registers, feedback taps
40503 and 50661 (octal), register 1 all ones, register 2 with the start
value of the satellite; reset after 10230 chips. Bit j of the octal tap
word is the tap of stage j, bit j−1 of the start value the start of stage j,
output stage 14 – the generator reproduces the first 24 chips of all 100
codes in tables 16 and 17.

**Secondary codes** (3.5, tables 20–22): E5a-I carries CS20 = 842E9 (hex)
on every 20-ms symbol, the same for all satellites; E5a-Q carries a 100-chip
code of its own (CS100n). The tracker finds CS20 from the sign changes like
NH10 on L5 and integrates up to 20 ms coherently.

**Search.** A 1-ms search block that does not start at the code start
straddles a code period boundary; where the secondary chip flips, the two
parts of the correlation cancel partly, which shifts the Doppler peak by up
to some hundred Hz – too much for the tracking loop. After the search, the
Doppler of L5 and E5a satellites is therefore refined with blocks that start
at the found code start (`acquisition.aligned_doppler`, 25 Hz grid, both
components).

**F/NAV** (4.2, tables 26–33): pages of 10 s = 500 symbols at 50 sps –
sync 101101110000 and 488 coded symbols (the 244 page bits, convolutional
code of I/NAV, block interleaver of 61 columns × 8 rows). Annex D.1 of the
ICD gives a coding example; `tests/test_e5a.py` reproduces it bit for bit.

| Page | Content used |
|---|---|
| 1 | SVID, IODnav, clock (t_oc, af0–af2 of the E1/E5a pair), SISA, NeQuick ai0–ai2, BGD(E1,E5a), E5a health and validity, week, TOW |
| 2 | M₀, Ω̇, e, √A, Ω₀, i̇, week, TOW |
| 3 | i₀, ω, Δn, Cuc, Cus, Crc, Crs, t_oe, week, TOW |
| 4 | Cic, Cis, GST–UTC, GST–GPS (GGTO), TOW |
| 5, 6 | almanacs (decoded, not yet used) |

A subframe of 50 s carries pages 1–4 and then 5 or 6: a complete
ephemeris takes 40 s after a subframe start, up to 90 s from a random
start (I/NAV on E1 needs 30 s). The TOW of pages 1–4 is the GST at the
page start – the time mark.

**Clock** of the single-frequency E5a user (ICD equation 18):
Δt_SV(E5a) = Δt_SV(E1,E5a) − (f_E1/f_E5a)² · BGD(E1,E5a), factor 1.793.
The orbit is the Galileo Keplerian orbit of I/NAV (μ = 3.986004418·10¹⁴).

**Position.** Satellite ids `E5A_ID + n` (labels "E08 E5a"); Galileo time
is moved to GPS time with the GGTO of page 4. With GPS L5 from the same file
(`--system l5+e5a`) a receiver bias L5 ↔ E5a is estimated (GGTO error plus
the signal delays in the receiver). The ionosphere comes from NeQuick G
(ai0–ai2 of page 1, scaled to 1176.45 MHz) when its files are there, else
Klobuchar.

Synthetic result (5 GPS L5 + 5 Galileo E5a satellites, 42 s at 10 MS/s,
Kalman filter): 0.00 km from the true position, clock drift exactly the
simulated +0.500 ppm. With `--klobuchar` the residuals are 0.3 m RMS and the
L5–E5a bias 1.0 m = 3.4 ns – the 3 ns GGTO the example pages send. With
NeQuick the residuals grow to 1.0 m and the bias to 2.8 m: the synthetic
file models the ionosphere of all satellites with Klobuchar, so the
difference between the two models lands in the Galileo rows.

## Usage

```bash
# synthetic L5 band file (file only – never transmit)
gnsslab synth l5.bin --l5 --locator JN58 --fs 12M --duration 22 --tow 345596.5
gnsslab acq l5.bin --system l5
gnsslab nav l5.bin --system l5
gnsslab pos l5.bin --system l5

# GPS L5 and Galileo E5a in one file (an E5a ephemeris needs ≥ 40 s)
gnsslab synth band.bin --l5 --e5a --locator JN58 --fs 10M --duration 42 --tow 345598.5 --count 5
gnsslab nav band.bin --system e5a
gnsslab pos band.bin --system l5+e5a

# recording at the antenna (multi-band antenna needed; receive only)
gnsslab record l5_60s.bin --band l5 --duration 60
gnsslab pos l5_60s.bin --system l5+e5a
```

Without `--fs` the commands take the sample rate from `NAME.rec.json` or
`NAME.json`.

## Sources

- IS-GPS-705J, *Navstar GPS Space Segment / User Segment L5 Interfaces*,
  1 August 2022 (copy from navcen.uscg.gov): tables 3-Ia/3-Ib, figures 3-2
  to 3-7, sections 3.3.2–3.3.3, 20.3.1–20.3.3.3, tables 20-I to 20-IV.
- Galileo OS SIS ICD, issue 2.1, November 2023 (copy from gsc-europa.eu):
  sections 2.3, 3.3–3.5 (tables 15–22), 4.1–4.2 (tables 24–34), 5.1
  (equation 18, tables 60–76), annex D.1.
