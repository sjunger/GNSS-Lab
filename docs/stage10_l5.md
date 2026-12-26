# Stage 10 – GPS L5, Galileo E5a and BeiDou B2a

The L5 band on 1176.45 MHz, from the band recording to a position: GPS L5
(source **IS-GPS-705J**, 1 August 2022), Galileo E5a (source **Galileo
OS SIS ICD, issue 2.1**, November 2023) and BeiDou B2a (source
**BDS-SIS-ICD-B2a-1.0**, December 2017) – alone or together from the same
file.

| Step | Content | Status |
|---|---|---|
| 1 | L5 codes I5/Q5 (XA/XB registers), NH10/NH20, test signal generator | done |
| 2 | Acquisition (I5 + Q5), tracking of I5 with NH10 symbol sync | done |
| 3 | CNAV: Viterbi, CRC-24Q, message types 10/11/30, orbit and clock | done |
| 4 | L5-only position, command line | done |
| 5 | Galileo E5a: codes, CS20 symbol sync, F/NAV, E5a-only and joint L5 + E5a position | done |
| 6 | BeiDou B2a: codes, 00010 symbol sync, B-CNAV2 (LDPC), B2a-only and joint position | done |
| 7 | Live operation and user interface | done |
| 8 | Real signals | done – public recording (13 December 2026), own antenna (17 December 2026) |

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

That is the start without the pilot. Normally the pilot Q5 is found in the first
200 ms and followed from then on.

### Tracking on the pilots (Q5, E5a-Q, B2a_pilot)

The same method as for E5b-Q ([stage 14](stage14_e5b.md)): the first 200 ms are searched
for the start of the secondary code and the frequency, which also gives the symbol
start. Then the loops integrate 20 ms coherently on the pilot, and the data symbols
join with the sign the pilot gives them. The secondary codes are NH20 for L5, CS100
for E5a-Q and the 100-chip Weil code for B2a_pilot. `--no-pilot` follows the data
component alone.

Recording of 17 December 2026, first 24 s, 11 satellites, partly with noise added:

| Noise added | Pilot followed to the end | C/N0 of one component [dB-Hz] |
|---|---|---|
| none | 11 of 11 | 32–45 |
| +5 dB | 11 of 11, all messages read | 26–39 |
| +8 dB | 10 of 11 (GPS 14 at 23.5 dB-Hz lost) | 24–36 |
| +10 dB | 7 of 11 (the others at about 25 dB-Hz or less) | 24–34 |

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

**GPS L5 does not count for the position at present.** The satellites flag their L5
signal as unhealthy in CNAV type 10 (L5 health); GNSS-Lab respects this. The
satellites are tracked and decoded, but only Galileo E5a and BeiDou B2a give the
position. A satellite is used as soon as it sends the flag as healthy
([FAQ](faq.md#why-is-gps-l5-received-but-not-used-for-the-position)).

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
code of its own (CS100n). The tracker follows E5a-Q (see above); without the pilot it
finds CS20 from the sign changes like NH10 on L5 and integrates up to 20 ms coherently.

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

## BeiDou B2a (`b2a.py`, `b2atracking.py`, `bcnav2.py`)

B2a is sent by the BeiDou-3 MEO and IGSO satellites (not by the GEOs). Like
L5 it has two BPSK(10) components of equal power in quadrature with
10230-chip codes (1 ms): **B2a_data** with the B-CNAV2 message and
**B2a_pilot** (ICD 4.2–4.3).

**Codes** (5.2.1): Gold codes from two 13-stage registers, register 1 reset
after 8190 chips, register 2 starts with the value of table 5-2 (data) or
5-3 (pilot); data and pilot have their own polynomials. Output stage 13,
feedback of the stages of the polynomial exponents into stage 1. The tables
also give the first and last 24 chips in octal: all 63 data and 63 pilot
codes match.

**Secondary codes** (5.2.2): B2a_data carries 00010 on every 5-ms symbol
(the same for all satellites); B2a_pilot a 100-chip truncated Weil code of
length 1021 (phase difference w and truncation point p per satellite,
table 5-4 – all 63 match; the Weil code is the one of B1C). GNSS-Lab tracks
the B2a pilot (see above); without it B2a_data is followed like L5 I5: the change pattern 00010 in the FLL phase gives the
symbol start, coherent integration over 1 or 5 ms. The search sums data and
pilot and integrates 20 ms by default – the pilot's secondary code changes
sign at about half of the code periods.

**B-CNAV2** (6.2): frames of 3 s = 600 symbols at 200 sps – a 24-symbol
preamble E24DE8 (hex), then 576 symbols of a 64-ary LDPC(96,48) code over
GF(2⁶) (p(x) = 1 + x + x⁶). The 288 message bits: PRN (6), message type (6),
SOW (18, in 3-s units – the BDT of the frame's first chip, the time mark),
234 bits of the type and CRC-24Q. No interleaver. The LDPC code is that of
B-CNAV1 with its own 48 × 96 parity-check matrix; the ICD's encoding example
(annex) is reproduced bit for bit by `tests/test_b2a.py`. The preamble also
gives the polarity of the Costas loop. As in B-CNAV1, code words that fail
the parity check are decoded by belief propagation over GF(64) (see stage 7).
That works down to Es/N0 ≈ −1 dB, i.e. about 22 dB-Hz at 200 symbols/s;
flipping the twelve least reliable bits needed about 7 dB more. The CRC
decides.

| Type | Content |
|---|---|
| 10 | week, DIF/SIF/AIF and SISMAI of B2a and B1C, IODE, ephemeris I (t_oe, SatType, ΔA, Ȧ, Δn₀, Δṅ₀, M₀, e, ω) |
| 11 | health, ephemeris II (Ω₀, i₀, Ω̇, i̇, Cis/Cic/Crs/Crc/Cus/Cuc) – follows type 10 |
| 30 | clock (t_oc, a0–a2), IODC, TGD_B2ap, ISC_B2ad, BDGIM α1–α9, TGD_B1Cp |
| 31 | clock, IODC, three reduced almanacs |
| 32 | clock, IODC, Earth orientation (EOP) |
| 33 | clock, BDT–GNSS offset (BGTO), one reduced almanac |
| 34 | SISAI_oc, clock, IODC, BDT–UTC |
| 40 | SISAI_oe, SISAI_oc, midi almanac |

The data blocks have the fields and scale factors of B-CNAV1, so orbit and
almanacs are computed as for B1C. The ephemeris needs a type 10 directly
followed by a type 11 and a clock (types 30–34) whose IODC matches the IODE
– at least 9 s of signal, in practice 15–20 s.

**Clock** of the single-frequency B2a data user (ICD equation 7-5):
Δt_SV,B2ad = Δt_SV − T_GD,B2ap + ISC_B2ad; the reference of a0 is B3I.

**Position.** Satellite ids `B2A_ID + n` (labels "C19 B2a"); BDT is moved
to GPS time with the 14 s and the BGTO of type 33. With other systems of the
same file (`--system l5+b2a`, `l5+e5a+b2a`) a receiver bias L5 ↔ B2a is
estimated. The ionosphere comes from BDGIM (type 30, scaled to 1176.45 MHz),
`--klobuchar` switches to Klobuchar.

Synthetic results (10 MS/s, example orbits, crystal +0.5 ppm):

| File | Result |
|---|---|
| 5 B2a + 5 L5, 21 s, `--system l5+b2a` (L5 too short for CNAV) | B2a alone: 0.0 m residuals, height and clock drift as simulated |
| 5 L5 + 5 E5a + 5 B2a, 42 s, `--system l5+e5a+b2a --klobuchar` | 13 satellites, PDOP 2.8, residuals ≤ 0.6 m, L5–E5a bias 3.5 ns (GGTO 3 ns), L5–B2a bias 2.7 ns |
| the same, `--system l5+b2a --klobuchar --solver ls` | L5–B2a bias 0.2 ns |

The measured satellite times of L5 and B2a agree with the scenario's truth
within 4 cm; the L5–B2a bias of the Kalman filter (2.7 ns) is its slowly
converging bias state with only three L5 satellites, the per-epoch solution
gives 0.2 ns. With BDGIM and NeQuick instead of Klobuchar the residuals grow
to about 2 m: the synthetic file models the ionosphere of all satellites
with Klobuchar.

## Live operation and user interface

`gnsslab live --system l5+e5a+b2a` (or one system alone, or two of them)
runs the HackRF at **10 MS/s on 1176.45 MHz with a 9 MHz filter**. That is
half the rate of the `record --band l5` plan. 10 MS/s keeps enough of the
main lobe of the 10.23 Mchip/s codes and halves the tracking load: at
20 MS/s a channel costs about twice as much. A replay
(`--file`) takes the rate from the recording's description, so 20 MS/s
files work too. `--wide`, `--sbas` and `--fc` are refused: the band has its
own recording.

- **Search.** The three systems take turns: 20 ms first, then 200 ms. E5a
  and B2a take over the frequency offset of the GPS L5 search (scaled to
  the carrier). The load limiter counts a channel at 10 MS/s as 2.5 times
  one at 4 MS/s.
- **Navigation.** Each window (36 s) is decoded with `cnav`, `fnav` or
  `bcnav2`. The messages are kept per channel by their absolute code
  period, about 100 s of them, and assembled again after every window. An
  E5a ephemeris needs pages 1–4 (40 s), more than one window holds, so it
  only comes together this way.
- **Time.** L5 gives GPS time; E5a gives GST, converted with GGTO from
  F/NAV page 4; B2a gives BDT, converted with BGTO from B-CNAV2.
  BDGIM (B2a), NeQuick G (E5a) and the GPS CNAV ionosphere (type 30) are
  taken as they arrive.
- **Guard.** It judges the orbits of the L5-band ephemerides by their
  system. GPS CNAV gives ΔA against the reference 26 559 710 m instead of
  √A.

In the user interface choose one of the **L5 band** entries as system:
all three, GPS L5, Galileo E5a or BeiDou B2a (tabs 2–5 and live). The step
tabs show the messages per satellite: CNAV message types, F/NAV pages or
B-CNAV2 frames, with their fields in the tree.

Synthetic replay (55 s, 5 L5, 5 E5a and 2 B2a satellites, 10 MS/s, as fast
as possible): the B2a ephemerides came after 13 s and L5 after 20 s. The
first position came after 20.8 s. 34 solutions with 7 satellites had
residuals of 0.2 m RMS and PDOP 3.0, at a compute load of 85 % of one
core. E5a alone delivered all five ephemerides after 42 s. In the joint
run, page 1 began just after the start of tracking and was lost. The next
page 1 comes 50 s later, after the end of the 55 s file: with real signals
an E5a ephemeris takes 40–90 s depending on where the subframe stands.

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

# all three systems of the band (--count per system)
gnsslab synth band3.bin --l5 --e5a --b2a --locator JN58 --fs 10M --duration 42 --tow 345598.5 --count 5
gnsslab nav band3.bin --system b2a
gnsslab pos band3.bin --system l5+e5a+b2a

# recording at the antenna (multi-band antenna needed; receive only)
gnsslab record l5_60s.bin --band l5 --duration 60
gnsslab pos l5_60s.bin --system l5+e5a+b2a

# live: replay of a band file, or the HackRF at 10 MS/s on 1176.45 MHz
gnsslab live --file band3.bin --system l5+e5a+b2a --speed 0
gnsslab live --system l5+e5a+b2a
```

Without `--fs` the commands take the sample rate from `NAME.rec.json` or
`NAME.json`.

## Real signals: FGI-SpoofRepo (13 December 2026)

The Finnish Geospatial Research Institute publishes recordings of spoofing
scenarios, each with an L1/E1 and an L5/E5a file (FGI-SpoofRepo, CC BY 4.0,
[Fairdata](https://etsin.fairdata.fi/dataset/367379a8-7d78-4b08-91f0-8027ce7a621b)).
The L5/E5a file of the scenario TG_SFMC (`TGS_L5_E5a.dat`, 20.2 GB, 389 s,
3 October 2023, NSL stereo front-end) holds complex 8-bit samples at
26 MS/s on 1176.45 MHz, values within ±7. Only L1/E1 is spoofed in this
scenario; the L5 band is genuine.

`tools/convert_fgi_l5.py` reads it as a stream (no copy needed), filters
to 5.6 MHz, halves the rate to 13 MS/s and keeps the first seconds:

```bash
python -I tools/convert_fgi_l5.py TGS_L5_E5a.dat fgi_l5.bin 120
gnsslab pos fgi_l5.bin --fs 13e6 --fc 1176.45e6 --system l5+e5a+b2a --no-stored-drift
```

**The spectrum is mirrored.** The search found the satellites either way
(at the negated Doppler), but every channel was lost after 3–6 s; G30 L5
reached 26 dB-Hz with 6 % lock. Conjugated, the same channel tracks at
52.9 dB-Hz with 100 % lock – the front-end delivers I and Q swapped. The
converter therefore conjugates (`--no-conjugate` keeps the samples).

Result of the first 120 s:

| | |
|---|---|
| Found | GPS L5: 6, Galileo E5a: 11, BeiDou B2a: 9 |
| Tracked over 120 s | all 26 |
| Ephemeris and time mark | E5a: 9, B2a: 9 (E13 E5a: ephemeris incomplete) |
| Used | 18 (9 E5a + 9 B2a), 120 epochs |
| Not used | the 6 GPS L5 satellites and E18 – flagged unhealthy in their own messages (E18 is out of service; GPS L5 was not yet declared operational) |
| Position | within 0.1 m east and north, 0.3 m up over 120 s; PDOP 1.1; residuals 3.2 m RMS; at the FGI site in Espoo |
| Time | 2023-10-03 14:18:42 UTC, GPS − UTC from B-CNAV2 |
| Receiver oscillator | −1.535 ppm (clock) and −1.524 ppm (carrier Doppler), spread 0.1 Hz |
| Ionosphere | NeQuick G from F/NAV, BDGIM from B-CNAV2 |

These are the first real signals of the L5 band in GNSS-Lab: acquisition,
tracking, F/NAV and B-CNAV2 decoding, the E5a + B2a position and the
inter-system bias all work. The residuals show a pattern (E5a about −3 m,
B2a about +3 m): the estimated E5a–B2a bias has not settled completely in
120 s. GPS L5 could not be checked in the position, since the satellites
flag their L5 signal as unhealthy.

Over all 389 s the L5 band stays steady (spread 0.2 m east and north), while
the spoofer moves the L1/E1 position of the same front-end by 70 m – see
"Real attack" in `docs/stage6_guard.md`.

Side finding: `pos` took the stored clock drift of the own HackRF as the
start value of the frequency offset; for recordings of other receivers
`--no-stored-drift` was needed. Since 21 December 2026 the stored drift is only
used for the own recordings: a converted recording (its `NAME.json` names the
`source`, as the converters in `tools/` write it) or another format than int8
gets none, and a recording whose `NAME.rec.json` names a HackRF gets that
HackRF's drift. Checked with 3 s of TGS_L5_E5a.dat: "stored clock drift not
used: a recording of another receiver (FGI-SpoofRepo …)", all satellites found.

## Own signals (17 December 2026)

First own recording of the band: HackRF One with a SparkFun SPK6618H
multi-band antenna indoors at a window, 2 m H155 cable, power from the bias
tee, LNA 24 dB, VGA 30 dB (level −21.6 dBFS, no clipping), 120 s at 20 MS/s:

```bash
gnsslab record l5.bin --band l5 --duration 120 --lna 24 --vga 30
gnsslab pos l5.bin --fs 20e6 --fc 1176.45e6 --system l5+e5a+b2a --skip 27000
```

| | |
|---|---|
| Found | GPS L5: 3 (G01, G08, G14), Galileo E5a: 4 (E18, E21, E23, E26), BeiDou B2a: 4 (C21, C24, C25, C34) |
| C/N0 | L5 32–46, E5a 38–43, B2a 33–38 dB-Hz |
| Tracked | all 11 over the 93 s after the gap (see below) |
| Position | 7 satellites (3 E5a, 4 B2a), PDOP 3.2, residuals 0.8 m RMS; spread 0.6 m east, 0.4 m north, 1.2 m up |
| Against L1 | 2 m horizontally from the positions on L1 of the same evening, about 6–8 m higher |
| Not used | the 3 GPS L5 satellites and E18, flagged unhealthy |
| Oscillator | +0.343 ppm, as on L1 (+0.344 ppm) |

**Gap:** from the start of the file all 11 satellites are lost within 2 s,
after 24.4–26.2 s, although hackrf_transfer reported no overrun.
`gnsslab gaps` finds 9.039 ms (180 784 samples) missing at 22.49 s; six
satellites agree on the size, and six on the 9 whole ms. In the copy with
zeros in their place (`--repair`) all 11 satellites track over the full
120 s and give 120 positions (residuals 0.8 m RMS). The receiver clock runs
on smoothly across the filled place (1.9 m from the line fitted after it);
one wrong millisecond would show as 300 km.

### Live with the HackRF (18 December 2026)

`gnsslab live --system l5+e5a+b2a --lna 24 --vga 30` (10 MS/s, 9 MHz filter,
SPK6618H at the window), 10 min: G01 and G08 L5 (34–41 dB-Hz, flagged
unhealthy, not used), E02, E30, E34 E5a (39–44 dB-Hz), C24, C26, C35, later
C31 B2a (32–38 dB-Hz). Time marks, ephemerides, NeQuick G, BDGIM, the CNAV
ionosphere and the GPS–Galileo and GPS–BeiDou time offsets arrived; 362
positions from 5–6 satellites, residuals 0.4 m, height as on L1 (the 6–8 m
of the recording did not show). Load 46–64 % of one core; one data gap
(3.3 ms) bridged; no guard finding with `--stationary`.

**Start:** the first position came only after 217 s. The search began with
GPS L5 (unusable today) over all 32 PRNs and waited for a fourth satellite
of one system (long 200-ms stage: 154–195 s). Now the live search takes GPS
L5 last, needs only two satellites per system in its first round on the L5
band (E5a and B2a together give the position), and predicts the visible L5,
E5a, B2a (and B1I) satellites from the almanacs of GPS, Galileo and BeiDou on
L1. Control run: E5a after 18 s, B2a after 37 s, **first position after
46 s**. (The almanacs were missing in that run – the cache had been emptied
– so the prediction had nothing to skip yet.)

### Longer runs: data gaps with few weak satellites (18/19 December 2026)

Two live runs of 30 min with almanacs (after a 30-min L1 run had filled
them). The prediction skips 16 E5a, 12–13 B2a and 19–21 GPS L5 satellites at
the start.

| Run | channels | load | data gaps | what happened |
|---|---|---|---|---|
| A | up to 9, three of them GPS L5 (unhealthy) | mean 58 %, up to 94 % | 27 | every gap noticed at once, no finding; 4.8 s of signal dropped after gaps (re-acquiring all satellites takes longer than real time); 14 of 30 status lines without a current position |
| B | 3–5, unhealthy satellites released | mean 35 % | 4 | gaps noticed about 3 s late: positions up to 13 km off, false spoofing alarm |

Run B was a step back, and it showed a weakness that run A had hidden. A gap
was recognised by three channels whose C/N0 falls by more than 10 dB. E5a and
B2a come in with 34–38 dB-Hz at the window, and an empty channel still reads
25–28 dB-Hz: the fall is smaller than that. The stronger GPS L5 satellites,
useless for the position, had triggered the detection.

Now, on the L5 band, a fall of 5 dB (to less than 31 dB-Hz) in at least two
channels and half of all is enough to look closer: two satellites are
searched at their known Doppler. If both are there and their codes lie away
from the trackers by the same amount, samples are missing. Shadowing shifts
no code. Checked with the real recording of 17 December (10 MS/s, the four
weakest satellites only, three pieces cut out):

| Missing | noticed before | noticed now |
|---|---|---|
| 3.29 ms | after 1.6 s | after 0.9 s |
| 0.79 ms | after 1.4 s | after 0.4 s |
| 16.68 ms | after 2.2 s | after 0.5 s |

On undisturbed channels the search and the tracker agree within 0.3 samples;
the two gaps found this way gave 2100 and 3200 samples. A channel in such a
dip no longer contributes to the position.

Further changes for the L5 band in real time:

* Satellites flagged unhealthy are released only when the compute load limits
  the channels: the weakest first, one at a time, at least five channels
  stay. They are looked at again after one hour.
* With four healthy satellites a search is followed by a pause of twice its
  duration.
* All satellites, also those below the horizon, are searched every 12th time
  instead of every 4th (such a search takes 130–160 s).

**Control run C** (19 December 2026, 30 min, all of this in place): mean load
42 %, 0.1 s of signal dropped, 3 data gaps (12.87, 5.22 and 0.39 ms), all
found by the common code shift, no position jump and no finding at any of
them; 1202 positions, 3 of 29 status lines without a current one. Other
satellites were in view than in runs A and B, so the number of gaps and the
share of current positions are not a strict comparison. What it showed:

* The first position took 300 s: the short search stage found too few
  satellites, the long one needed 137 and 148 s.
* After the gaps, 1 of 6 and 3 of 7 satellites were not found again in the
  one short search (satellites at 33–36 dB-Hz) and had to wait for the next
  full one; the position was missing for over 3 min after the second gap.
* With four or five satellites at the window the geometry is weak (PDOP 16–80
  most of the time), the height was off by up to about 100 m; `--stationary`
  reported a moving antenna once, at PDOP 70–80: a false finding.

**Finding weak satellites again.** Each satellite now gets up to four
attempts within 5 s: 80, 80, 120 and 200 ms (before: one of 40 ms). On the
real recording a B2a satellite at 35 dB-Hz was found in 16 of 25 searches of
40 ms and in 25 of 25 of 80 ms; satellites that are not there were never
"found". The attempts are cheaper than before (95 ms of computing instead of
250 ms), because the fine Doppler search is left out: the Doppler from before
the gap is better anyway. If a satellite stays away, a new search for its
system starts at once.

`--stationary` no longer judges positions above PDOP 20 (stage 13).

**Control run D** (19 December 2026, 30 min, around noon): 16 data gaps,
1136 positions, mean load 50 %, no signal dropped. Every satellite searched
after a gap came back, five times at the second to fourth attempt. Seven of
29 status lines had no current position, at most 26 s old: after each gap
the receiver waits for the next time marks. First position after 332 s.
Median distance from the mean position 10 m, 95 % within 22 m.

Two of the 16 gaps were still noticed 3–4 s late (six positions more than
100 m off, up to 10 km, one false alarm "position jump"). Three causes, all
fixed after the run:

* Without any signal the C/N0 estimate gives no value at all instead of a
  low one. Such channels, the clearest sign of a gap, were left out. They now
  count as 20 dB-Hz.
* With three channels down by 10 dB one satellite was asked whether the
  signal is still there. If that one was too weak, the check ended. Now the
  code phases decide.
* Two satellites given up just before the gap was noticed were not searched
  again with the others (one stayed away to the end of the run).

The case is rebuilt as a test with the values from the log; on the real
recording nine gaps cut out 4.5 s apart are all noticed after 0.4–0.5 s.

**Control run E** (19 December 2026, 30 min, early afternoon, with these
fixes): first position after 30 s (more satellites in view, ephemerides still
in the cache). 40 data gaps, none of them followed by a wrong position: no
position more than 100 m from the mean one (median 4 m, 95 % within 14 m), no
guard finding; residuals 0.4 m. One satellite at 30–32 dB-Hz was given up
once. Mean load 62 %, no signal dropped. Because of the many gaps 12 of 29
status lines had no current position.

### The gaps followed the first position; a reading process of its own

The 40 gaps of run E are not random. 28 of them came within 1 s after the
first position that follows a pause; by chance it would be about one. Run A
shows the same (9 of 27, by chance 0.4), run D too (5 of 16, by chance 0.1).
A gap costs the time marks, 20–30 s later the next first position comes, and
with it often the next gap: so one gap leads to the next (every 21 and 29 s
for over ten minutes).

What is known:

* The samples are really missing: the receiver clock steps by 0.08–9.4 ms. A
  piece of 3.29 ms cut out of a recording is measured as 3.290 ms.
* It could not be provoked without the HackRF. A stand-in for
  `hackrf_transfer` fed 88 s of the recording of 17 December at 20 MB/s
  through the same pipe, with positions before and after a gap: its writes
  were never blocked for more than 20 ms (28 ms once in an earlier attempt),
  no extra gap. But it was only one such moment.

**The change.** The pipe of `hackrf_transfer` is now emptied by a process of
its own that does nothing else (`gnsslab/hackrfreader.py`), as the split
process of the wideband mode does (30-min L1 run of 18 December at 20 MS/s: no
gap). A test keeps Python's interpreter lock busy in the receiver: with the
reading thread the pipe blocks, with the process it does not.

**Control run F** (19 December 2026, 14:25, 30 min, directly comparable with
run E 70 minutes earlier): **no data gap**, 1771 positions without a pause
longer than 3 s (run E: 882). First position after 29 s; distance from the
median position 2.2 m (median), 11 m (95 %), at most 24 m (run E: 2.4, 13 and
63 m); no guard finding. Mean load 57 %.

**Control run G** (the same day, 14:58, 60 min): again **no data gap**, 3563
positions without a pause longer than 3 s, first position after 37 s. Only five
to seven satellites, poor geometry (median PDOP 13): distance from the median
position 2.7 m (median), 7 m (95 %), at most 9 m. The guard reported one new
spectral line at +4131 kHz for 10 s. Mean load 51 %.

**Control run H** (20 December 2026, 17:59, 10 min, the first live run with
tracking on the pilots): no data gap. First position after 47 s (three
ephemerides of B2a after 20 s, E5a needs 40 s), then 553 positions. All six
satellites of the first position were held to the end, E21 and E23 E5a at
31–36 dB-Hz; C28 B2a was found later at 28–30 dB-Hz and held too. After
the first minute the position spread by 0.7 m east, 0.4 m north and 0.8 m up
(PDOP 4.1), residuals 0.4 m. Mean load 65 %. G26 and G27 L5 and E14 E5a
were flagged unhealthy, not used and released.

* **Height:** 98 m above the ellipsoid. The long runs on L1 of 17 and
  18 December lie within 3 m of it (mean values 0.5 m lower to 2.6 m higher).
  The 6–8 m of the recording of 17 December are not a property of the band.
* **E5a–B2a bias:** from the first position on within 2.5 m of the mean one,
  no slow settling to be seen. With three satellites of each system it is well
  determined; runs with few satellites of one system still need time.

So 90 min without a gap, after 3–40 gaps in each of the five 30-min runs with
the reading thread. The exact step that held the thread up is not identified.
Recordings at 20 MS/s had gaps without any live processing (stage 7), so a
second cause remains.

**Live run with the cheaper tracking** (26 December 2026, 15:28, 10 min, HackRF A, antenna indoors at
the window; code replicas used again, [stage 2](stage2_tracking.md)): no data gap. First
position after 62.8 s, then 537 without a break, 9 satellites at the end (6 E5a, 3 B2a), PDOP 2.7.
All satellites in use were held, the weakest (E26 E5a, C37 B2a) at 30 to 32 dB-Hz; only C37 was lost once
after 6 s at the start and found again.

* **Position:** 1.6 m (median) and 2.9 m (95 %) from the mean position of control run H; that is
  a comparison of two runs, not with a surveyed point. The height was 7.8 m too low in the median
  against the antenna height from a topographic map; the cause of this is open.
* **Computing load:** 58 % in the mean with 9.2 channels, 6.3 % of a core per channel for everything
  the receiver does; control run H took 64 % with 6.3 channels, 10.1 % each. Other programs took 2 cores in
  the mean and up to 8 this time; for run H that was not noted.
* The flagged satellites (G18, G26, G28 L5, E09 and E14 E5a) were not used and released.

### One time mark is enough after a gap

After a gap each satellite had to decode its own next time mark: B2a within
6 s, E5a within 20 s. BeiDou was ready, Galileo was still waiting, and the
position was missing for 20–30 s. Now the first satellite with a time mark
gives the time to the others (`LiveReceiver._share_time`): with the last
position and the orbits the receiver time follows from it, and from that the
transmit time of every other satellite to some µs. Two checks guard against
errors: the result must lie on a whole code period within 0.1 ms, and the
symbols must begin where the code period says. The satellite's own time mark
replaces the calculated one as soon as it is decoded. The last position
may be up to 2 min old. It works on the L5 and the E5b band.

Checked with the recording of 17 December, replayed through the live
receiver with another 5.5 ms cut out after 100 s:

| Gap noticed | Position again |
|---|---|
| 22.9 s (in the recording) | after 6 s with the 4 B2a satellites (no E5a ephemeris yet; their own time marks came after 18 s) |
| 100.5 s (cut out) | after 6.5 s with 7 satellites, 3 of them E5a with the calculated time |

The receiver clock stepped by 5.500 ms, the length of the piece cut out. For
the B2a satellites the calculated and the decoded time marks agree exactly.
Live with a real gap this has not been seen yet: since the reading process
there were none.

Two messages were wrong and are corrected: "signal 0.37 s shorter than the
time that passed" after every start (the comparison with the wall clock now
begins after 6 s, and only a deficit that stays for 3 s counts), and "G27:
signal now unhealthy" (that is the flag of L5, see
[stage 12](stage12_satstatus.md)).

### Gap search on the L5 band

`gnsslab gaps FILE` takes the band from the centre frequency in
`NAME.rec.json` (or `--band l5`). It uses the pilots: Q5 of GPS L5, E5a-Q
and the B2a pilot. Their secondary codes (NH20, CS100, the 100-chip Weil
code of B2a) give the whole ms of a gap modulo 20 or 100, more than the
data bits of L1 (modulo 20). Two things differ from L1:

* the secondary code flips the sign in about every second code period, so
  each 1-ms row of the correlation must hold one whole period – the rows
  start at the satellite's code phase, otherwise the two halves cancel;
* at 10.23 Mcps the code moves fast: at 2.3 kHz Doppler by about 20 chips
  per second. Narrowing the gap down to 1 ms follows this drift row by row.

| Check | Result |
|---|---|
| synthetic, 10 MS/s, L5 + 2 × E5a + B2a at 40–43 dB-Hz, 9.04 ms missing | found within 1 ms, size exact to 4 samples, 9 whole ms from the secondary codes |
| real recording of 17 Dec 2026 (20 MS/s, 120 s) | one gap at 22.49 s, 9.039 ms; about 4 min of computing |
| the filled copy searched again | no gap |

## Sources

- IS-GPS-705J, *Navstar GPS Space Segment / User Segment L5 Interfaces*,
  1 August 2022 (copy from navcen.uscg.gov): tables 3-Ia/3-Ib, figures 3-2
  to 3-7, sections 3.3.2–3.3.3, 20.3.1–20.3.3.3, tables 20-I to 20-IV.
- Galileo OS SIS ICD, issue 2.1, November 2023 (copy from gsc-europa.eu):
  sections 2.3, 3.3–3.5 (tables 15–22), 4.1–4.2 (tables 24–34), 5.1
  (equation 18, tables 60–76), annex D.1.
- BDS-SIS-ICD-B2a-1.0, *BeiDou Navigation Satellite System Signal In Space
  Interface Control Document, Open Service Signal B2a*, China Satellite
  Navigation Office, December 2017 (copy from en.beidou.gov.cn): sections
  4–5 (tables 5-2 to 5-4), 6 (CRC-24Q, LDPC(96,48), figures 6-1 to 6-20),
  7 (parameters, equations 7-4/7-5), annex (LDPC example).
