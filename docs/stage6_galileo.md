# Stage 6B – Galileo E1

Galileo transmits its open signal E1 on the same frequency as GPS L1
(1575.42 MHz). Every recording made for GPS already contains it. Using it
roughly doubles the number of usable satellites, which matters at a window
antenna that sees only part of the sky.

Stage 6B is built in steps. Each step is tested on its own:

| Step | Content | Status |
|---|---|---|
| 1 | Codes, BOC replica, acquisition, synthetic signals | done |
| 2 | Tracking (BOC-aware DLL, pilot PLL, secondary code) | next |
| 3 | I/NAV message (Viterbi, deinterleaving, CRC, ephemerides, GST) | later |
| 4 | Common GPS + Galileo position (system time offset) | later |
| 5 | Live operation and GUI | later |
| 6 | Optional: OSNMA (authenticated navigation data) in the guard | later |

## The signal

| | GPS L1 C/A | Galileo E1 OS |
|---|---|---|
| Code length | 1023 chips = 1 ms | 4092 chips = 4 ms |
| Codes | generated (Gold codes) | tables ("memory codes") |
| Modulation | BPSK | BOC(1,1) (actually CBOC) |
| Components | one, with data | E1-B with data, E1-C pilot without data |
| Data | 50 bit/s | 250 symbols/s (I/NAV, convolutionally coded) |
| Pilot | – | secondary code, 25 chips = 100 ms |

**Codes.** The 50 E1-B and 50 E1-C primary codes are published in the
Galileo OS SIS ICD (Annex C) as hex tables. GPS-Lab stores them in
`gpslab/resources/galileo_e1_codes.txt`, taken from the open-source receiver
GNSS-SDR (GPL-3.0-or-later). The tests check:

- the first chips against the ICD (E1-B PRN 1 starts with `F5D710`);
- balance (each code has as many +1 as −1);
- cross-correlation of all pairs below 6 %.

**BOC(1,1).** Every chip is multiplied by a square wave: +1 in the first half,
−1 in the second. The spectrum then has two lobes at ±1.023 MHz instead of
one in the centre, and the correlation peak is narrower, with negative side
lobes at ±0.5 chip. The real signal (CBOC) also contains a small component
at 6.138 MHz. At 4 MS/s it lies outside the band, so the replica is plain
BOC(1,1). The HackRF's default baseband filter (about ±1.4 MHz at 4 MS/s)
also cuts the outer half of the two lobes. Together this costs an estimated
1–2 dB.

**Data and pilot.** E1-B and E1-C each carry half of the power. The pilot
has no data. It carries a known 25-chip secondary code instead, so later
it allows long coherent integration and a pure PLL (step 2).

## Acquisition

The PCPS search of stage 1 now accepts:

- other block lengths: one code period, 4 ms for Galileo;
- several replicas whose powers are added: data and pilot.

| Parameter | GPS | Galileo |
|---|---|---|
| Block (coherent) | 1 ms | 4 ms |
| Doppler step | 250 Hz | 125 Hz (4× longer block → finer grid) |
| Default integration | 20 ms | 40 ms (10 blocks) |
| PRNs searched | 1–32 | 1–36 |

The acquisition C/N0 is about 2–3 dB too low for Galileo. The narrow BOC peak
usually falls between two samples (0.26 chip apart at 4 MS/s).

```bash
gpslab acq recording.bin --system galileo             # 40 ms
gpslab acq recording.bin --system galileo --ms 200    # more sensitive
gpslab synth test.bin --count 5 --galileo 4           # synthetic GPS + Galileo (file only)
```

## First real recording

A 2 s recording at the window (9 December 2026, 21:59 UTC) gave:

| System | Found | C/N0 (acquisition) |
|---|---|---|
| GPS | PRN 1, 8, 3, 14 | 40, 35, 32, 30 dB-Hz |
| Galileo | E25, E16 | 40, 35 dB-Hz |

E25 is as strong as the strongest GPS satellite. Both Galileo satellites
are far above the noise: significance 248 and 83, against at most 6.4 for
the other PRNs. This confirms the code tables and the BOC replica on real
signals. At this moment the window sees 6 satellites instead of 4.
