# Stage 22 – BeiDou B2I

The older BeiDou signal on 1207.14 MHz, the carrier of Galileo E5b and BeiDou B2b.

Source: **BDS-SIS-ICD-2.0** (December 2013), open service signals B1I and B2I.

**Synthetic signals only so far.** Compared with the ICD on 31 December 2026: carrier, one code
generator for B1I and B2I with all 37 entries of its phase table, Neumann-Hoffman code, T_GD2 and the
ionospheric factor are as in the program. Version 2.1 (November 2016) was not read. That only the
BeiDou-2 satellites (C01–C18) send B2I is not in the ICD, which is older than BeiDou-3. Three
real recordings hold no B2I signal (below).

| Step | Content | Status |
|---|---|---|
| 1 | Codes, test signal generator | done |
| 2 | Acquisition, tracking | done (synthetic) |
| 3 | D1 and D2 (beta), clock with T_GD2, position, command line | done (synthetic) |
| 4 | Live operation, user interface, guard pair with B1C or B1I | done (synthetic) |
| 5 | Check against the ICD | done with version 2.0 (31 December 2026) |
| 6 | Real recording | three searched (31 December 2026 to 1 January 2027), no B2I found; by the almanac only C09 and C10 send it normally |
| 7 | Live run with the HackRF | open |

Synthetic test signals are only ever written to files, never transmitted.

```bash
gnsslab record e5b.bin --band e5b --duration 120     # multi-band antenna needed
gnsslab acq e5b.bin --system b2i
gnsslab pos e5b.bin --system e5b+b2b+b2i
gnsslab live --system e5b+b2b+b2i
gnsslab synth test.bin --b2i --locator KN25 --duration 40 --count 4 --fs 4M
```

In the user interface: *E5b band: Galileo E5b + BeiDou B2b + BeiDou B2I* or *E5b band: BeiDou
B2I* in tabs 2 to 6, also for the second HackRF. Satellites are shown as C11 B2I.

## Signal (`b2i.py`, `b2itracking.py`)

2046 chips at 2.046 Mchip/s, 1 ms. D1 (50 bit/s with the Neumann-Hoffman code) from the
MEO and IGSO satellites, D2 (500 bit/s) from the GEOs. Tracking and decoding are those of B1I
([stage 7](stage7_beidou.md)) on another carrier.

The satellites are few: from Central Europe the MEO and IGSO satellites of BeiDou-2 are seen at
times, the GEOs hardly. B2I therefore adds satellites to E5b and B2b rather than giving a
position of its own.

## Clock and biases

The clock a0 refers to B3I. B2I takes off T_GD2 from the same message (B1I: T_GD1).

In the position B2I has a bias of its own (`isb_b2i_m`), with two or more satellites. The
filter keeps it against Galileo E5b, whichever of E5b and B2b is the clock reference of the moment.
B2I itself is the reference only if nothing else is received.

## Live

One HackRF receives the whole E5b band (10 MS/s) with the reading process of its own that the
band has already. The choice *E5b + B2b* is kept: the third system costs search time.

Gaps are found on E5b and B2b; live, the time marks of B2I are checked as well. A recording with
B2I alone cannot be searched for gaps.

## First real recording: nothing found (31 December 2026)

The E5b recording of 19 December (120 s, [stage 14](stage14_e5b.md)) was searched. Of the
BeiDou-2 satellites with a known almanac only C11 was up, at 44°; a B2b satellite close to it
in the sky came in at 44 dB-Hz.

| Search | Result |
|---|---|
| `gnsslab acq --system b2i`, 200 ms, three times | nothing; B2b in the same file: 5 satellites |
| 10 s added up, C01–C18, twice | nothing; an added test signal of 22 dB-Hz stands out with 23 σ |
| Squared signal, 12 s, no code needed | no line at the Doppler of C11; an added signal of 40 dB-Hz with an unknown code is clear, the limit is roughly 35 dB-Hz |

So C11 was at least about 20 dB weaker than its neighbour if it used the B1I code, and there is
no sign of a signal with another code either. Whether C11 sends nothing here or was
blocked is open. The almanac of D1 and D2 has a health bit for B2I (table 5-15, "10 dB lower than
nominal"); the program reads it since 1 January 2027 (see the end of this page).

Long sums need care: at 6 to 9 σ the codes of C11, C16 and others seemed to be there, with a code
phase that moved as it should. It was cross-correlation from strong B2b and E5b
satellites, which repeat every millisecond as well: the same frequency came up with codes that
no BeiDou-2 satellite uses. The receiver's own search does not add up that long.

## Second real recording: nothing found (1 January 2027)

120 s at 0:45 local time, no samples lost. By the almanacs C14 was up at 81°, C13 at 34° and C07 at
22°. `gnsslab acq` found four B2b satellites, up to 44 dB-Hz, and no B2I. The long search (10 s,
twice) found an added test signal of 22 dB-Hz with 17 σ, but none of the three at its expected
Doppler. What came up at 6 to 8 σ lay at the Doppler of the strongest B2b satellite, with the codes 21,
40 and 55 as well: cross-correlation.

So C11, C13 and C14, all of them high enough, did not show in two recordings. A satellite can be blocked at
a window, but three of them make it more likely that they send no B2I, or only weakly. The health
bit in the almanac would tell (it does: last section).

## Third real recording: nothing found (1 January 2027, evening)

120 s at 19:45 local time, no samples lost. By the almanacs C11 was up at 46° and C12 at 28°.
`gnsslab acq` found five B2b satellites, up to 41 dB-Hz, and no B2I. The long search (10 s, twice)
found an added test signal of 22 dB-Hz with 16 σ, but neither C11 nor C12 at its expected Doppler. The
strongest remaining hits (6 to 7 σ) lay at the Doppler of E25 (E5b, 45 dB-Hz) and came up with the codes
21, 40, 45 and 50 as well, which no BeiDou-2 satellite uses: cross-correlation.

This recording says less about C11 than the first one: no B2b satellite was received close to it, and
C29, 27° away and higher up, was missing too, so that part of the sky may have been blocked. C19, 17°
from C12, came in, but weakly (30 dB-Hz).

## Health of the signals from the almanac

Every BeiDou satellite that sends D1 or D2 also tells the health of all the others, signal by signal
(9 bits each, B3I ICD table 5-16): clock, B1I, B2I, B3I, message. A signal with its bit set is "abnormal", "10 dB
below nominal". So B1I or B3I can say whether a satellite is meant to send B2I at all.

- **When:** D1 sends the pages 7 and 8 of subframe 5 (C01 to C30) once in 12 minutes, from all
  satellites at the same time: 3:20 and 3:50 minutes after 0, 12, 24, 36 and 48 minutes past the hour
  (UTC, with today's 18 leap seconds). C31 on: page 24. D2: pages 35, 36 and 116, every 6 minutes.
- **Where:** `gnsslab nav` prints a line *Health from the almanac*; live it stands in the log once and
  again when it changes, and in `satstatus.json`/`.txt` ([stage 12](stage12_satstatus.md)).
- Only subframes without a corrected bit count: the code of D1 cannot tell two wrong bits from one.
- It is shown, not used: no satellite is left out because of it.
- Live, page 116 of D2 is not evaluated: the pages that announce it are 48 s older, and 36 s are kept.

**Real almanac, 1 January 2027.** 120 s of B3I over the two pages (20 MS/s, no samples lost). C22, C24,
C26 and C31 were received (29 to 39 dB-Hz), each with both pages free of errors, and all four sent the
same 30 words:

| Word (bits 9 to 1) | Satellites | Meaning |
|---|---|---|
| `001011000` | C01–C04, C06–C08, C11–C14, C19–C30 | B2I abnormal; bits 5 and 4, reserved in the B3I ICD 1.0, are set too |
| `000000000` | C09, C10 | normal, B2I included |
| `100000000` | C15, C17 | clock unavailable |
| `100000010` | C05, C16 | reserved code |
| `111111110` | C18 | reserved code |

So BeiDou itself reports B2I as abnormal for C11 to C14, the satellites searched for above, which fits the
empty recordings. The bit does not say whether they send nothing or a weak signal: C19 to C30, which
are BeiDou-3 and have no B2I, carry it as well.

Only C09 and C10 are left. Their orbits came with the same recording: here they rise to
43° and 29°. C09 was up at about 42° on 19 December and in the evening of 1 January, C10 at 20° in the night of
1 January; a search at the expected Doppler found neither. That says nothing about their B2I: none of
the Galileo and BeiDou satellites near them was received either, so they were probably blocked.
**A real check of B2I needs a place outdoors with a free view.**
