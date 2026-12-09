# Stage 6B – Galileo E1

Galileo transmits its open signal E1 on the same frequency as GPS L1
(1575.42 MHz). Every recording made for GPS already contains it. Using it
roughly doubles the number of usable satellites, which matters at a window
antenna that sees only part of the sky.

Stage 6B is built in steps. Each step is tested on its own:

| Step | Content | Status |
|---|---|---|
| 1 | Codes, BOC replica, acquisition, synthetic signals | done |
| 2 | Tracking (BOC-aware DLL, pilot PLL, secondary code) | done |
| 3 | I/NAV message (Viterbi, deinterleaving, CRC, ephemerides, GST) | next |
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

## Tracking (step 2)

The Galileo channel (`gpslab/galtracking.py`) has the same structure as the
GPS channel of stage 2. It uses what the pilot offers:

| | GPS | Galileo |
|---|---|---|
| Code period | 1 ms | 4 ms |
| Pull-in FLL | phase step between 1 ms periods | phase step between 4 ms periods, pilot + data, squared (signs drop out), ±62.5 Hz |
| Synchronisation | bit boundary (20 ms) from phase reversals | secondary code (25 × 4 ms) |
| PLL discriminator | Costas atan(Q/I), 180° ambiguity | pilot atan2(Q, I), no ambiguity |
| Coherent integration | 10 ms (within a bit) | 20 ms (pilot, secondary code removed) |
| DLL | early–late 1 chip | early–late 0.2 chip (BOC side lobes) |

**Secondary code synchronisation.** The pilot carries no data. It does carry
the 25-chip secondary code: one chip per 4 ms period, which flips the sign.
After the FLL has settled (0.25 s), each of the 25 possible alignments is
tried:

1. remove the code;
2. sum 5 periods (20 ms) coherently;
3. add the powers of these sums.

The true alignment adds the periods in phase and is at least 1.5× stronger
than the second best. The decision needs 0.3 s of data. On noise no
alignment wins, and the channel gives up after 3 s.

**Pilot PLL.** With the secondary code removed, the pilot phase is
constant. The PLL therefore uses the four-quadrant discriminator and
integrates over 20 ms. There is no 180° ambiguity: the data symbols have a
fixed sign relative to the pilot (symbol = −sign(I_data), because the pilot
enters the signal with a minus sign). The FLL assist in PLL mode comes from
consecutive 20 ms pilot sums.

**BOC DLL.** Near the peak the BOC(1,1) correlation is R(τ) = 1 − 3|τ|. It is
zero at ±⅓ chip and negative beyond. Early and late sit only ±0.1 chip from
the prompt. The discriminator (|E| − |L|)/(|E| + |L|) is converted to chips
with the factor (2 − 3d)/6 for spacing d.

**C/N0.** It is measured on the pilot with the moments method, plus 3 dB for
the data half.

### Results with synthetic signals

The start values are deliberately off by 20–30 Hz and 0.1 chip
(`tests/test_galileo.py`):

| C/N0 | PLL from | Frequency error | Code error | Correct symbols (raw) |
|---|---|---|---|---|
| 40 dB-Hz | 0.55 s | 0.1 ± 1.2 Hz | 0.001 ± 0.003 chip | 100 % |
| 32 dB-Hz | 0.55 s | – | 0.001 ± 0.008 chip | 99.3 % |
| 28 dB-Hz | 0.55 s | – | – | 94 % |
| 26 dB-Hz | 0.55 s | – | – | 87 % |

The symbol error rates match what theory allows for uncoded symbols of
4 ms. The convolutional code of I/NAV (step 3) corrects them. Below about
26 dB-Hz the secondary code synchronisation fails.

### Real recording

The 2 s recording from 9 December 2026:

| Satellite | Secondary code | PLL from | C/N0 | Lock | Data/pilot amplitude |
|---|---|---|---|---|---|
| E25 | aligned | 0.55 s | 40.8 dB-Hz | 92 % | 1.04 |
| E16 | aligned | 0.55 s | 36.5 dB-Hz | 100 % | 1.07 |

Data and pilot arrive with the same amplitude, as the signal definition
says. This confirms the E1-B data replica as well.

```bash
gpslab track recording.bin --system galileo --npz galileo.npz
gpslab trackplot galileo.npz
```
