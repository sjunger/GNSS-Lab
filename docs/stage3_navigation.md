# Stage 3 – Navigation message

## Theory in brief

Every satellite transmits a navigation message at 50 bit/s. One bit lasts
20 code periods (20 ms). In PLL operation the tracking delivers prompt I
values whose sign carries the bits. Stage 3 turns them into time and orbit
data.

**Structure (IS-GPS-200).** The message consists of subframes of 300 bits
(6 s). Every subframe has 10 words of 30 bits: 24 data bits and 6 parity bits.

| Part | Content |
|---|---|
| word 1 (TLM) | preamble `10001011`, telemetry |
| word 2 (HOW) | TOW count (transmit time of the **next** subframe in 6 s steps), subframe number 1–5 |
| subframe 1 | GPS week (10 bits), health, accuracy, clock correction a_f0/a_f1/a_f2, t_oc, group delay T_GD |
| subframes 2 and 3 | ephemerides: orbital elements (√A, e, i₀, Ω₀, ω, M₀, …) and corrections, reference time t_oe |
| subframes 4 and 5 | 25 alternating pages: almanac, ionosphere/UTC (page 18 of subframe 4), health |

Subframes 1, 2 and 3 together take 18 s. Depending on the starting point it
takes up to 30 s until all three have been received completely once.

## Procedure

1. **Form bits.** From the bit boundary of stage 2, 20 prompt I values each
   are summed, only in PLL operation. For every bit the sample at which its
   first code period starts is stored.
2. **Search for the preamble.** The search looks for `10001011` and the
   inverted form `01110100`, because the Costas PLL locks with a 180°
   ambiguity. The preamble occurs in random data about every 128 bits. A hit
   therefore only counts if TLM and HOW pass the parity check and the subframe
   number is valid.
3. **Check parity.** For every word the Hamming equations of IS-GPS-200,
   table 20-XIV, apply. The last two bits of the previous word (D29\*, D30\*)
   are included. If D30\* is set, the data bits of the word are transmitted
   inverted. This makes the check independent of the PLL polarity. A single
   bit error is always detected.
4. **Continue the grid.** Once a subframe is established, the search
   continues 300 bits before and after it. There a valid HOW whose number and
   TOW fit the neighbour is enough. This keeps a subframe whose preamble has a
   bit error. That happens in the real recording right after lock.
5. **Read fields.** Bit positions, signs and scalings are in a field table in
   `navigation.py`. Decoder and encoder use the same table. Angles are
   converted from semicircles to radians. Fields are also read from incomplete
   subframes if their words pass the parity check. So the GPS week is known
   already after word 3 of subframe 1.
6. **Assemble the ephemeris.** The newest set from subframes 1, 2 and 3 with
   IODC (lower 8 bits) = IODE = IODE is used.
7. **Resolve the week.** The week has only 10 bits and rolls over every 1024
   weeks, most recently in April 2019. The full week closest to the
   modification time of the recording file is chosen.

**Time mark.** For every satellite there is a pair of sample and GPS transmit
time at the start of the first subframe found. Together with the code periods
from the tracking this gives the transmit time of every sample in stage 4,
and from it the pseudoranges.

**Clock correction.** The clock error of the satellite at transmit time t is

```
Δt_SV = a_f0 + a_f1·(t − t_oc) + a_f2·(t − t_oc)² + Δt_r − T_GD
Δt_r  = F·e·√A·sin E          (relativistic, F = −4.442807633·10⁻¹⁰ s/√m)
```

The eccentric anomaly E comes from Kepler's equation M = E − e·sin E.
For L1 receivers T_GD is subtracted.

## Result with `gps_l1.bin` (10 s, window SW/W/NW)

```
 PRN   bits  subframes  words ok  week  first transmit time
  10    431  5 1*          14/14  2448  2026-12-09 11:30:24 GPS
  13    432  5* 1*         13/14  2448  2026-12-09 11:30:24 GPS
  23    431  5 1*          14/14  2448  2026-12-09 11:30:24 GPS
  25    431  5 1*          14/14  2448  2026-12-09 11:30:24 GPS
```

* All four satellites deliver a complete subframe 5 (almanac page of SV 21)
  and the first 4 words of subframe 1. The recording ends there.
* 55 of 56 words pass the parity check. The one error is the TLM word of
  PRN 13: two bits right after the PLL locked were weak and one of them was
  wrong. The HOW was fine, the subframe was found via the grid.
* GPS week 2448 and TOW 300624 s give Wednesday, 09.12.2026, 11:30:24 GPS
  time. UTC is 18 s earlier (leap seconds).
* The transmit time 300624 s arrives at the four satellites at samples up to
  12.7 ms apart. That corresponds to path differences of up to about 3800 km.
  Stage 4 turns this into pseudoranges.
* **10 s are not enough for ephemerides.** Stage 4 needs a recording of at
  least 40 s, better 60 s (480 MB at 4 MS/s):

```bash
hackrf_transfer -r gps_l1_60s.bin -f 1575420000 -s 4000000 -a 0 -l 32 -g 30 -p 1 -n 240000000
```

## Command line

```bash
gnsslab nav ~/gps_l1.bin                                   # searches, tracks and decodes
gnsslab nav ~/gps_l1.bin --tracks results/tracks.npz       # use saved tracks
gnsslab nav ~/gps_l1.bin --json results/nav.json --save results/nav.png
```

`--json` saves, per satellite, all subframes with parity result and fields,
week, time mark, ephemeris and ionosphere/UTC. This is the hand-over to
stage 4. The tracking options (`--prn`, `--duration`, `--bn-pll`, …) apply as
for `gnsslab track`.

Synthetic recordings contain a real navigation message with parity, TOW and
example ephemerides. `gnsslab nav` automatically compares with the expected
values:

```bash
gnsslab synth syn.bin --duration 25 --fs 2e6 --tow 300626   # subframe 1 from 4 s
gnsslab nav syn.bin --fs 2e6
```

`--tow` sets the transmit time at the start of the file, `--week` the GPS
week, `--random-bits` switches back to random bits. The encoder always fills
subframe 4 with page 18 (ionosphere/UTC) and subframe 5 with an almanac page
with random content. Real almanacs are not generated.

## User interface

Tab **4 · Navigation**:

* **Table:** subframes per satellite, words with valid parity, week and first
  transmit time.
* **Plot:** bit stream with coloured subframes. Words with a parity error are
  red.
* **Tree view:** time mark, ephemeris with clock correction and all fields of
  every subframe.

If there is no tracking result yet, satellite search and tracking run
automatically first. *File → Generate test signal* can create a recording with
a real navigation message. Subframe 1 starts there after 2 s; for a complete
ephemeris choose a duration of at least 21 s.

## Which satellite sends L2C and L5

Page 25 of subframe 4 (SV ID 63, once in 12.5 minutes) gives every GPS satellite 4 bits: the
anti-spoof flag and a configuration code (IS-GPS-200, 20.3.3.5.1.4).

| Code | Block | L2C | L5 |
|---|---|---|---|
| 1 | IIR and older | – | – |
| 2 | IIR-M | yes | – |
| 3 | IIF | yes | yes |
| 4 | III | yes | yes |
| 5 | IIIF | yes | yes |

`gnsslab nav` prints them, a live run reports the number once and keeps the list in its cache. The sky
forecast for L2C and L5 (`gnsslab sky`, tab 8) uses it, so that NAVCEN's page from the internet is no
longer needed; if both are there, the signal wins. The search of a live run does not use it.

**Real check** (1 January 2027, 60 s of L1 recorded over the page): seven satellites sent the same page,
and all 32 blocks agree with NAVCEN's table of 21 December 2026: 4 IIR, 7 IIR-M, 11 IIF, 10 III, so 28
satellites with L2C and 21 with L5. Code 5 has not been seen yet, and the message in a live run only with
synthetic signals.

The page comes when the GPS time of week is 738 s after a multiple of 750 s.

## Tests

`tests/test_navigation.py`:

* **Real test vector:** a subframe from the real recording, normal and
  inverted. It checks the parity table independently of our own encoder.
* **Parity:** every single bit error is detected. An inverted word including
  the previous bits gives the same data.
* **Round trip:** all fields of subframes 1–3 and page 18 are encoded and read
  back, exact up to the quantisation.
* **Disturbed bit stream:** with inverted polarity, a disturbed preamble and a
  bit error in a data word, the subframes are found, the ephemeris is complete
  and the errors are counted correctly.
* **No false hits:** no subframe is found in 3000 random bits.
* **Week and clock:** week rollover, Kepler's equation, clock correction and
  week change.
* **End to end:** generate, track and decode a signal (22 s, 2 MS/s, 36 and
  40 dB-Hz). The ephemeris is complete. At the sample of the time mark the
  generator starts exactly the bit that was transmitted at the given transmit
  time (accurate to 0.05 chips).
