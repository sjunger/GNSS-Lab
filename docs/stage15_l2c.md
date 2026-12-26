# Stage 15 – GPS L2C

The civil GPS signal on L2 (1227.60 MHz), from the band recording to a position,
live operation and the user interface. Source: **IS-GPS-200** (signal structure,
codes, CNAV).

| Step | Content | Status |
|---|---|---|
| 1 | CM and CL codes, test signal generator | done |
| 2 | Acquisition, tracking on the CL pilot | done |
| 3 | CNAV message at 25 bit/s | done |
| 4 | Position, command line | done |
| 5 | Live operation, gap search, user interface | done |
| 6 | Real signals | recording and one live run done (20 December 2026); position only with four satellites in poor geometry |

Synthetic test signals are only ever written to files, never transmitted.

```bash
gnsslab record l2.bin --band l2 --duration 120       # multi-band antenna needed
gnsslab pos l2.bin --system l2c
gnsslab live --system l2c
gnsslab synth test.bin --l2c --locator JN58 --duration 60 --count 6
```

In the user interface: system *L2 band: GPS L2C* in tabs 2 to 6. Satellites are
shown as G07 L2C. Only satellites of Block IIR-M and later send this signal, so
fewer are found than on L1.

## Signal (`l2c.py`)

Two codes of 511.5 kchip/s take turns chip by chip on the same carrier phase,
together 1.023 Mchip/s. 4 MS/s are enough, as on L1.

- **CM:** 10230 chips, 20 ms, carries one CNAV symbol per period.
- **CL:** 767250 chips, 1.5 s, no data – the pilot. It starts at every multiple
  of 1.5 s of GPS time.

Both come from one 27-stage register, short-cycled with an initial state per
satellite. The test compares the states at the end of both codes with the
table for PRN 1 and 2. That the CM chip comes first is taken from the
specification and was confirmed with real satellites on 20 December 2026.

## Search

CM is 20 ms long, so one coherent block has 20 ms and the Doppler step is
25 Hz. A symbol change inside a block can cancel it; at least five blocks
(100 ms) are added. The signal is brought to 2.048 MS/s first.

The detection threshold depends on the number of blocks: the power of five
blocks scatters far more than that of 100. It is set for about one false
detection in a thousand full searches.

A search of all 32 PRNs in the live receiver takes about 13 s (100 ms of
signal) or 26 s (200 ms). Once a position has given the receiver's frequency
offset, the Doppler range shrinks and 200 ms take about 15 s.

## Tracking (`l2ctracking.py`)

The GPS tracking in steps of 1 ms, with another piece of the code in every
step. The search already gives the start of the 20-ms period and with it the
symbol start.

CL can be at 75 positions. All of them are correlated in the first 200 ms and
the right one is taken; after that code and carrier follow CL, 20 ms coherently.
Synthetic, 33 dB-Hz for CM and CL together: CL found at once, all symbols
right, steady lock. Without the pilot the same satellite slips by half cycles
and no message is decoded.

## Message (`cnav.py`)

The CNAV of GPS L5 (types 10, 11 and 30 and the same orbit), but at half the
speed: a message lasts 12 s instead of 6. The ephemeris needs three messages
(36 to 60 s). Clock: −T_GD + ISC_L2C. The L2 health bit decides about the use.

**Live, only the next message is decoded** (26 December 2026; GPS L5, E5a and B2a too). Until then the whole
stored window went through the Viterbi decoder every 2 s, in four variants, about a quarter of the
computing of the first process in a run with two HackRFs. The messages follow each other without a
break: once one is known, the receiver waits until the next is complete and decodes it alone. If it is
not where it should be (weak signal, a gap), the whole window is searched as before.

150 s of the real recording of 21 December, 4 satellites: the same 48 messages at the same time, 0.2 instead of 7.6 s
of computing. GPS L5, 45 s of the recording of 17 December, 3 satellites: the same 12 messages, 0.4 instead of 1.6 s.

Galileo E5a (pages of 10 s) and BeiDou B2a (frames of 3 s) work the same way. Same recording: E5a, 45 s, the same 12
pages, 0.03 instead of 0.18 s; B2a, 30 s, the same 32 frames, 0.01 instead of 0.15 s. That was little computing already.

## Live

4 MS/s, with the HackRF read by a process of its own from the start. A data gap
is noticed by the common shift of the codes, modulo 20 ms.

**Time after a gap.** Waiting for the next message would take 12 to 24 s.
The CL code gives the time at once, but for multiples of 1.5 s; those follow
from the last position. At least two satellites must show the same shift to
0.1 ms, otherwise the message is awaited. A decoded message always replaces the
calculated time.

Replay of a synthetic recording in real time, 6 satellites, 5.5 ms cut out at
70 s: first position after 63 s, gap noticed within half a second, all
satellites back 0.2 s later, position again 1 s after the gap, compute load
below 40 % of one core.

`gnsslab gaps FILE --band l2c` finds the same gap with its length (5.500 ms). Its
moment is known to 20 ms only, its length modulo 20 ms.

## Real signals (20 December 2026)

HackRF One, multi-band antenna indoors at a window.

**Recording, 120 s, no gaps.** G07, G08 and G26 (26 to 35 dB-Hz) were followed to
the end, all nine messages of each were decoded, the ephemerides are complete and
L2 is flagged healthy. G30 (23 dB-Hz) was lost after 12 s. Three satellites give no
position; with the position known from the L5 band, their ranges agree within
3 m (after removing the common clock error, spread 3 to 5 m).

**Live, 10 minutes.** No data gap, compute load 30 % of one core. G01, G07 and G08
were held to the end, G30 (mostly 17 to 29 dB-Hz) for 428 s. All four ephemerides after
66 s. 128 positions, almost all between 312 and 443 s:

- G01 was below the elevation mask of 5° until 312 s, which left three usable
  satellites. The log only said "geometry too weak (PDOP inf)"; now it names the
  satellite and its elevation.
- After 443 s G30 was lost and three satellites were left again.
- Position error against the L5 band: 23 m horizontally (median, at most 37 m),
  about 13 m too low. PDOP 7, three of the four satellites below 11°, one of them very weak.

**False spoofing alarm.** At 435 s the guard check "Doppler/orbit" reported a spread of
98 Hz. Most likely the cause was the weak G30: in the recording its carrier slips and
the frequency jumps by up to 97 Hz, while the other three stay within 1.4 Hz. Without
further positions the check was not repeated, so the alarm stayed until the end.

Changed since: a satellite whose carrier wanders by more than 20 Hz within a second
is left out of this check (in the recording: the three satellites in lock 2 Hz at most,
G30 typically 50 Hz), and a finding that is not confirmed for 60 s is lowered. Tested
with synthetic data and with the carriers of the recording, not yet live.

**Second live run (21 December 2026, 11:15, 10 min).** Seven satellites (G10, G12, G13,
G15, G20, G23, G25; G20 lost after 514 s), PDOP 2.8 (4.1 with six), first position after
56 s, 544 positions, no gaps, compute load 42 %. Against the position of the L5 band:
8.5 m horizontally (median, 95 % below 25 m, at most 30 m), about 7 m higher.
At 316 s "Doppler/orbit" reported a spread of 50 Hz (crystal offset +0.50 ppm instead of
+0.34 ppm) for 10 s, during a satellite search and without any satellite losing lock.
The message did not say which satellite was off, so the cause is unknown. It now names
the satellite furthest from the common crystal offset, how far the others are, and which
ones were left out as unsteady (not yet live). The note "only n of 4 satellites usable"
did not appear: there were always six or more.

## Limits

- Not yet seen with real signals: a data gap in live operation.
- No joint position of L1 and L2C (one HackRF receives one band at a time), and
  therefore no ionosphere-free combination.
- L2P(Y) and the M code on the same carrier are not civil signals and not used.
