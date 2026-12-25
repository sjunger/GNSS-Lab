# Stage 14 – E5b band: Galileo E5b and BeiDou B2b

The band on 1207.14 MHz, from the band recording to a position, live
operation and the user interface: Galileo E5b (source **Galileo OS SIS ICD,
issue 2.3**, December 2026) and BeiDou B2b (source **BDS-SIS-ICD-B2b-1.0**,
July 2020) – alone or together from the same file.

| Step | Content | Status |
|---|---|---|
| 1 | Codes of both signals, test signal generator | done |
| 2 | Acquisition, tracking (E5b-I with CS4, B2b_I) | done |
| 3 | Messages: I/NAV on E5b, B-CNAV3 with LDPC(162,81) | done |
| 4 | Position of each system alone or jointly, command line | done |
| 5 | Live operation, gap search, user interface | done |
| 6 | Real signals | done – own antenna, recording and live (19 December 2026) |

Synthetic test signals are only ever written to files, never transmitted.

```bash
gnsslab record e5b.bin --band e5b --duration 120     # multi-band antenna needed
gnsslab pos e5b.bin --system e5b+b2b
gnsslab live --system e5b+b2b --lna 24
gnsslab synth test.bin --e5b --b2b --locator JN58 --fs 10M --duration 40 --count 4
```

In the user interface: system *E5b band: Galileo E5b + BeiDou B2b* (or one of
them alone) in tabs 2 to 6.

## Galileo E5b (`e5b.py`, `e5btracking.py`, `inav.py`)

E5b is the upper half of the AltBOC E5 signal; around its own centre it looks
like E5a: E5b-I with data, E5b-Q as a pilot, both 10230 chips at 10.23 Mchip/s.

- **Codes:** two 14-stage registers, feedback taps 64021 and 51445 (E5b-I) or
  43143 (E5b-Q), octal. The generator reproduces the first 24 chips of all 100
  codes in tables 19 and 20.
- **Secondary codes:** E5b-I carries CS4 = 1110 on every 4-ms symbol, E5b-Q a
  100-chip code per satellite (CS100 number 50 + SVID).
- **Tracking** on the pilot over 20 ms (see below), or of E5b-I alone, coherent over up to
  4 ms. The pilot is also used in the
  search and the gap search.
- **Message:** the I/NAV of E1-B with the same pages, coding and words. Three
  things differ: a symbol lasts 4 code periods instead of one, even page parts
  start at even seconds of GST (on E1-B at odd ones), and there is no OSNMA
  (the field is reserved).
- **Clock:** the group delay of a single-frequency E5b user is
  (f_E1/f_E5b)² · BGD(E1,E5b). Health comes from the E5b fields of word 5.

## BeiDou B2b (`b2b.py`, `b2btracking.py`, `bcnav3.py`)

B2b_I of the BeiDou-3 MEO and IGSO satellites: 10230 chips at 10.23 Mchip/s,
1000 symbols/s.

- **Codes:** Gold codes from two 13-stage registers, register 1 reset after
  8190 chips. All 53 codes (PRN 6–58) match the first and last 24 chips of
  table 5-1.
- **One symbol per code period** and no secondary code. The PLL therefore
  integrates over 1 ms only, less than for any other signal of this band or
  the L5 band: weak satellites are lost earlier.
- **Frames** of 1 s: 16 symbols preamble (0xEB90), 6 symbols PRN, 6 reserved,
  972 symbols of a 64-ary LDPC(162,81) code; 486 message bits with CRC-24Q.
  The encoding example of the ICD is reproduced bit for bit.
- **Message types:** 10 ephemeris, 30 clock, group delay, BDGIM ionosphere,
  BDT–UTC, EOP and health, 40 BDT–GNSS offset and almanacs. There is no issue
  number: ephemeris and clock belong together when t_oe equals t_oc.
- **Clock:** Δt_SV − T_GD,B2bI; the reference of the clock is B3I.

Table 7-2 of the ICD prints a scale factor of 3 for the seconds of week (SOW).
With 20 bits, a range up to 604799 s and one frame per second the field can
only count single seconds, so GNSS-Lab reads it that way. The real recording
below confirms it.

**PPP-B2b: stage 18.** The GEO satellites send precise orbit and clock
corrections on this carrier, specified in a document of their own; stage 18
([docs](stage18_pppb2b.md)) decodes and applies them – checked with synthetic
signals only, since from Central Europe just one GEO rises above the horizon.

## Position

Satellite ids `E5B_ID + PRN` and `B2B_ID + PRN` (labels "E11 E5b",
"C25 B2b"). There is no GPS signal in this band: the system with more
satellites is the clock reference, the other one gets a receiver bias. The
broadcast offsets to GPS time (GGTO, BGTO) are applied first. Ionosphere:
NeQuick G for E5b and BDGIM for B2b, scaled to 1207.14 MHz.

## Live

Built from the start like the L5 band: 10 MS/s with a 9 MHz filter, the
HackRF is read by a process of its own, gaps are detected from the common code
shift of the satellites, and each satellite gets up to four attempts after a
gap. Tracking takes about 8.5 % of a core per channel, the same as E5a and B2a.

**Gaps of whole code periods** need a check of their own here. Such a gap does
not move the code phase. On B2b nothing marks the millisecond, and CS4 of E5b
repeats every 4 ms – the tracking simply continues, with time marks that are
off by the length of the gap. The receiver therefore compares the newest time
mark of a satellite with the oldest one kept; if they moved against each
other, all channels start anew. To see it soon, only the newest seconds are
decoded once the first messages are there. The test leaves out 8 ms 11 s after
the start of a synthetic recording.

`gnsslab gaps` knows the band as well (`--band e5b`, or from the centre
frequency). The whole milliseconds come from the E5b pilot only.

## First real signals (19 December 2026)

120 s at 20 MS/s with the SPK6618H indoors at a window (LNA 24 dB, VGA 30 dB,
level −16 dBFS). One gap of 22.36 ms at 110 s, found by `gnsslab gaps`; the
tracking was evaluated up to there.

| Satellite | C/N0 [dB-Hz] | Messages with valid CRC |
|---|---|---|
| E10, E12, E16 | 39–40 | 54 of 54 pages each |
| E31 | 33.5 | 46 of 47 pages |
| E25 | 29.5 | lost after 29 s, no ephemeris |
| C36 | 43.9 | 109 of 110 frames |
| C29 | 34.9 | 78 of 110 frames |
| C30 | 34.3 | 44 of 110 frames |
| C40 | 34.2 | 29 of 88 frames, lost after 90 s |
| C39 | 31.8 | lost after 8 s, none |

- **Position** with 4 E5b and 4 B2b satellites: 90 epochs, residuals 0.5 m,
  spread 1.0 / 0.9 / 1.4 m (east / north / up), PDOP 4.2, inside the square of
  the reference. Bias between the two systems: −0.1 m.
- **Time:** the page timing of E5b and the B2b seconds of week (one count per
  frame) give the same time for all satellites, within their travel times.
- **Doppler:** orbits and carriers agree within 1.3 Hz for all eight satellites.
- **Weak B2b satellites** lose many frames: at 34–35 dB-Hz 33 to 71 % were
  decoded, the E5b satellite at 33.5 dB-Hz lost one page. The message still
  came through, since every type is repeated every few seconds.
- The B2b satellites also send message types 1 and 4, which the ICD of 2020
  does not describe. They are counted, but not read.

### Weak B2b satellites: smoothed carrier phase

The frames were not lost in the LDPC decoder, which already works with soft
values, but before it: a symbol lasts 1 ms, so the PLL works on single code
periods, and with weak signals its phase error puts part of every symbol into Q.
Before the decoding the phase is now taken from the squared prompt values (no
data in them), averaged over 21 ms, and the symbols are turned by it. Frames that
still fail get a second try with the phase of the PLL, which is the better one
if the phase error changes within a few ms (simulation). Same recording:

| Satellite | C/N0 [dB-Hz] | Frames before | Frames now |
|---|---|---|---|
| C29 | 34.9 | 78 of 110 | 108 |
| C30 | 34.3 | 44 of 110 | 108 |
| C40 | 34.2 | 29 of 88 | 88 |
| C39 | 31.8 | 0 of 6 | 6 |
| C36 | 43.9 | 109 of 110 | 109 |

C39 now has time mark and ephemeris, but was tracked for 8 s only. Such a short
satellite used to end the positions of all others in `pos`; now it counts while
it is there. The position itself stays the same (90 epochs, spread 1.0 / 0.9 /
1.4 m). The change works on the decoding only, not on the tracking loop.

Live with the HackRF (19 December 2026, 10 min, no stored ephemerides): first
position after 29 s, then one every second (571), no data gap, no lost channel,
no finding of the guard, compute load 52 % with 6 channels as before. Both
tracked B2b satellites (C29, C39) had 35 to 40 dB-Hz and gave their ephemeris
after 11 s. None was as weak as the 34 dB-Hz of the recording, so the gain for
such satellites is not shown live. The geometry was poor (PDOP 15); the height
moved by 13 m during the run.

### Satellites found, but not confirmed

A long search is over a minute old when it ends, so each satellite it found is
looked for again in the current signal. That took 40 ms of signal, the search
200 ms: weak satellites were found and dropped every time. Measured on the
recording (11 places, ±250 Hz around the known Doppler):

| Satellite | C/N0 in the search [dB-Hz] | confirmed with 40 ms | with 200 ms |
|---|---|---|---|
| E31 | 34 | 5 of 11 | 11 of 11 |
| C29 | 31 | 2 of 11 | 11 of 11 |
| E25 | 31 | 0 of 11 | 8 of 11 |
| C39, C40, C30 | 30 | 0 of 33 | 30 of 33 |

L5 and E5b band now: if 40 ms show nothing, 200 ms follow with a threshold of 8
instead of 10. Without a signal the significance stayed below 7 in 1848 tries.
On the L5
recording of 17 December 2026 it stayed below 6 in 873 tries, and the two weak
satellites C24 and G14 went from 1 of 9 to 9 of 9. It takes 0.15 s per weak satellite. In the replay C39, C40, C30 and E25 are now
all taken. The tracking does not hold all of them: C40 was lost after 5 s, C39
after 15 s, C30 after 74 s.

Live with the HackRF (19 December 2026, 21:43, 10 min, no stored ephemerides):

- The long searches brought in C29, C39 (29–30 dB-Hz in the search) and later
  E10 (34 dB-Hz); none was dropped as "not confirmed". C36 and E31 were not
  found at all this time.
- C39 and E10 were kept to the end, C29 was lost twice, after 150 and 166 s.
- First position after 29 s, then one every second (571), no data gap, no finding
  of the guard, compute load 49 to 59 %. Only three satellites were strong: with
  them and C35 alone there would have been no position at that time.
- **The position was poor:** residuals around 3 m (below 1 m in the runs before),
  about 20 m away from the mean of the first live run, and 25 m of drift in the
  last minute. Two causes, judged by the satellite errors at the position of the
  first run: the strong E11 and E25 were off by a constant −5 and +4 m
  (reflections at the window are likely, not proven), and the weak C35 and E10
  wandered by 5 to 10 m. With 6 to 7 satellites for 5 unknowns nothing averages
  this out.

**Would another weighting help?** No. The filter scales the noise with
10^(ΔC/N0 / 20) ("now"). Steeper (/10: weak satellites count less) and flatter
laws were compared, on sets of 5 to 7 satellites from two recordings against the
solution with all satellites, and on the live run above (its measurements
rebuilt from the saved residuals, solved epoch by epoch without the filter,
against the mean of the first live run):

| Weighting | E5b recording, 88 sets: median error | L1 recording (17 December), 26 sets | Live run above: mean offset |
|---|---|---|---|
| steeper (/10) | 3.1 m | 19.1 m | 51 m |
| **now (/20)** | 3.4 m | 16.3 m | 21 m |
| flatter (/40) | 3.8 m | 18.3 m | – |
| all equal | 4.2 m | 21.1 m | 11 m |

No law is better everywhere, so the filter stays as it is. The errors at this
window hardly follow the signal strength: strong satellites are off by metres as
well, and counting the weak ones less leaves a worse geometry. Fixing the
E5b–B2b bias to zero did not help either (E5b recording: 3.9 m instead of 3.5 m).
The references are not surveyed, and the L5 recording could not be used (only three
satellites with an ephemeris).

### Tracking on the pilot E5b-Q

E5b-Q has the same power as the data component, 90° ahead of it, and carries no data.
In the recording all five satellites show it with the CS100 code in step with the
4-ms symbols (power ratio Q/I 0.94–1.03, angle 90–93°).

- **Start:** the first 200 ms of pilot prompts are searched for the 100 possible starts of
  CS100 and for the frequency (±75 Hz about the acquisition and about the loop). The result
  gives the 4-ms symbol boundary and sets the carrier loop. If nothing is found, the next
  200 ms are tried, and meanwhile the start on E5b-I (FLL, CS4 from the sign changes)
  goes on. Starting on E5b-I first failed on weak signals: the FLL followed the
  noise by more than 100 Hz and the sign changes gave a wrong symbol boundary.
- **Loops:** 20 ms coherent instead of 4. The pilot has no sign changes, so the phase is
  known over the full circle (`angle` instead of a Costas loop). The data symbols
  join with the sign the pilot gives them.
- **False lock:** judged on 5-ms sums instead of 1 ms; before, its noise alone
  (19 Hz at 28 dB-Hz) set off "corrections" that pushed weak satellites out of lock.
- **Samples missing:** after a gap that is not a multiple of 100 ms the pilot is out of
  step. After 0.4 s the channel goes back to E5b-I and searches the pilot again.
- `--no-pilot` (track, nav, pos) follows the data component alone.

Recording of 19 December 2026, first 60 s, partly with noise added (the C/N0 is that of
one component as measured with the pilot):

| Satellite | C/N0 [dB-Hz] | Data component alone: pages | With the pilot: pages |
|---|---|---|---|
| E25 | 28.7 | lost after 32 s | 29 of 29 |
| E10, noise +5 dB | 32.4 | 22 of 22 | 29 of 29 |
| E31, noise +5 dB | 27.1 | lost after 4 s | 29 of 29 |
| E10, E12, E16, noise +8 dB | 29–30 | 3 of 8, lost after 54 s, 11 of 14 | 29 of 29 each |
| E10, E12, E16, noise +10 dB | 27–28 | lost after 4, 4 and 15 s | 29 of 29 each |
| E10, E12, E16, noise +12 dB | 25–26 | not tried | 25 of 25, 29 of 29, 29 of 29 |

Synthetic signals, ten noise patterns each, 8 s: from 26 to 29 dB-Hz per component all
were held, at 25 dB-Hz 6 of 10; with the data component alone none.

With E25 (17° elevation) the whole recording has 5 E5b satellites in the position, PDOP 2.3
instead of 4.2 (C40 also held longer this time). The spread stays about the same
(1.2 / 0.8 / 1.6 m, over 111 instead of 90 s). Compute load: 9.9 instead of 7.4 %
of a core per channel at 10 MS/s.

Found on the way: saved tracks (`--npz`) of two systems with the same satellite number
(E21 E5a and C21 B2a, say) overwrote each other. They are now kept apart; old files
can still be read.

#### Live with the HackRF (20 December 2026)

Ten minutes with the SPK6618H indoors at the window: three E5b and three B2b satellites
(35–45 dB-Hz), none lost, nothing dropped, compute load 56 % of a core (52–59 %
without the pilot with 6–7 channels). First position after 35 s, at the end a spread of
1.1 / 0.6 / 0.7 m with PDOP 3.8. No weak E5b satellite was found, so the run does not
show the gain of the pilot.

It did show a mistake: the C/N0 of the strong E5b satellites jumped between 39 and
50 dB-Hz and was 0 at times. The amplitude came from the pilot, the total power from the
data component; with a strong signal a few per cent of difference between them are more
than the noise. Both now come from the pilot. In the recording the middle 90 % of the
values of E10, E12 and E16 lie within 1.3–1.7 dB instead of 6–8 dB. The run was made
before this correction.

Second run the same day (10 min, with the correction), at a time chosen from the almanacs
because several Galileo satellites were low (elevation from the first position on):

| Satellite | Elevation | C/N0 [dB-Hz], median (range) | Held |
|---|---|---|---|
| E29 | 13° → 10° | 34 (31–36) | from 2 s to the end |
| E13 | 9° → 12° | 34.5 (32–36) | from 32 s to the end |
| E21 | 33° → 36° | 35 (32–36) | lost 6 s after the first start, then from 77 s to the end |
| E14 | 15° → 17° | 32 (29–34) | from 77 s to the end |

All four gave their ephemerides and were used in the position together with C28 and C37.
The C/N0 was steady, without jumps and zeros. First position after 65 s, compute load
59–60 % of a core with six channels, nothing dropped, residuals 0.5 m (RMS). The height
wandered slowly between about 91 and 108 m, the mean position lies 12 m from that of the
first run: the known size of the differences between runs at the window. E19 and E28
(15–22° in the west and north-west) were not found. Without a recording of the same
signal the run cannot say what the data component alone would have done, nor why E21 was
lost at first.

## First live run (19 December 2026)

10 min with the HackRF at the same window (10 MS/s, `--lna 24 --vga 30
--stationary`): no data gap, no lost channel, no finding of the guard.

- First position after 98 s, then one every second to the end (502), with 5 to
  7 satellites (4 E5b, 3 B2b) and residuals of 0.3 m at the end.
- Compute load 57 % of a core with 7 channels.
- **The searches set the pace:** Galileo took 10 s; three satellites were ready
  after 45 s. The B2b search went on to its 200-ms stage and took 81 s, and the
  position had to wait for it. B2b satellites then need only 4 s for time mark
  and ephemeris.
- Two weak satellites (C29, E25) were found but not confirmed after these long
  searches; C29 came with the next one.

### Faster first position

The same B2b search took 16 s in a replay instead of 81 s live. Reason: live on
macOS the search process runs on the efficiency cores, so that it does not slow
down the tracking (stage 7). Changed for the L5 and the E5b band in real time:

- Until the first position the search runs on the fast cores, as long as the
  compute load stays below 60 %; afterwards on the efficiency cores again. (Since
  25 December 2026 it stays on the fast cores in all bands, unless the receiver falls behind.)
- The first search of each system has only its short stage (20 ms). What it
  finds is tracked at once. The 200-ms searches follow, first for the system
  with the fewest satellites.

Replay of the recording above in real time (10 MS/s, search priority as with the
HackRF, no stored ephemerides): before, no position within 107 s; after, the
first position at 27 s in two runs. What remains is the time the satellites need
to send their ephemerides.

Confirmed with the HackRF (19 December 2026, 3 min each, no stored
ephemerides, no data gap):

| Band | First position | Satellites | Searches until then |
|---|---|---|---|
| E5b + B2b | 27 s (98 s before) | 3 E5b, 3 B2b | 1.7 s, 1.3 s, then 10.7 s long |
| L5 + E5a + B2a | 58 s | 2 E5a, 3 B2a | 1.6 s, 2.3 s, 1.1 s, then 10.9 s long |

In the L5 band all five satellites were found after 5 s; the position waited for
the Galileo ephemerides (pages 1–4 of F/NAV take up to 50 s). The first long
search went to GPS L5, whose satellites are flagged unhealthy – it now goes to
Galileo or BeiDou.

## Open

- Show the gain of the smoothed carrier phase live with B2b satellites of 34 dB-Hz
  or less; the loop itself still loses the weakest ones (C39, C40 in the recording).
- BeiDou B2I of the BeiDou-2 satellites on the same carrier (band plan only).
