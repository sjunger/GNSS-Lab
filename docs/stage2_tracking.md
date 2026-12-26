# Stage 2 – Tracking

## Theory in brief

The acquisition only delivers rough start values (Doppler ±50 Hz, code phase
±0.05 chips). For every satellite the tracking keeps a local copy of code and
carrier synchronous with the received signal and continuously measures code
phase, carrier frequency and carrier phase. This is the basis for the
navigation bits (stage 3) and the pseudoranges (stage 4).

**Code loop (DLL).** Three correlators: early (½ chip earlier), prompt and
late (½ chip later). If the copy is aligned, |E| and |L| are equal. The
discriminator (|E|−|L|)/(|E|+|L|) gives the code error in chips. The DLL is
carrier-aided (code Doppler = carrier Doppler / 1540) and can therefore be
very narrow (0.5 Hz).

**Carrier loop.** A channel goes through three phases:

| Phase | Duration | What happens |
|---|---|---|
| FLL settling | 0.25 s | frequency loop (10 Hz), pulls in a start error of up to ±250 Hz |
| bit search | ≈1 s | FLL (3 Hz). Bit transitions appear as a 180° phase jump between two milliseconds; their histogram over the 20 positions of a bit shows the bit boundary |
| PLL operation | rest | Costas PLL (8 Hz) with **10 ms coherent integration within one bit**, weak FLL aiding, false-lock detector |

The 10 ms coherent integration gives the PLL 10 dB more signal-to-noise ratio
than 1 ms. Without it the PLL loses satellites below about 33 dB-Hz.
With 10 ms integration there is a trap: at an error of exactly ±50 Hz the
phase turns by 180° per block, which the Costas discriminator does not
notice. The false-lock detector therefore averages the unambiguous 1 ms phase
steps over 200 ms and corrects a deviation of more than 20 Hz in one step.

Once the PLL is locked, the signal energy is in I_P (Q_P ≈ 0). The sign of
I_P shows the navigation bits (50 bit/s). A 180° ambiguity remains, which
stage 3 resolves via the preamble.

**Measurements.** C/N0 by the moments method, lock indicator cos 2Δφ from
coherent sums (1 = perfect), Doppler rate. For every code period the
fractional sample at which chip 0 arrives is stored.

## Usage

User interface: tab **3 · Tracking** → “Track satellites”. The start values
come from tab 2. If there is no result there, the tracking searches by itself.

```bash
gnsslab acq   ~/gps_l1.bin --refine 400 --json results/acq.json
gnsslab track ~/gps_l1.bin --acq results/acq.json --npz results/tracks.npz --plot
gnsslab trackplot results/tracks.npz --channel 13      # detail view of one channel
```

| Option | Default | Meaning |
|---|---|---|
| `--acq JSON` | – | start values; without it a search runs first (with 400 ms refinement) |
| `--prn` | found ones | only certain satellites |
| `--duration` | all | tracked time [s] |
| `--coh-ms` | 10 | coherent integration in PLL operation (1, 2, 4, 5, 10, 20) |
| `--bn-pll` / `--bn-fll` / `--bn-dll` | 8 / 1 / 0.5 | bandwidths [Hz] |
| `--correlator-spacing` | 1 | early–late spacing [chips] |
| `--processes` | cores | parallel channels |
| `--npz FILE` | – | save tracks (hand-over to stage 3) |

Run time: about 0.07 ms compute time per channel and millisecond of signal,
i.e. about 15 times faster than real time per core. Channels run in parallel.

## Example: real recording

```
$ gnsslab track ~/gps_l1.bin --acq results/acq.json
 PRN  duration[s]  bit boundary  PLL from[s]  C/N0[dB-Hz]  lock fraction  Doppler start→end [Hz]  rate[Hz/s]  status
  10         9.90             7         1.25         35.7        100.0 %       -2323 →    -2312       -0.35  tracking
  13         9.90            15         1.25         33.2         97.6 %       +1051 →    +1072       -0.30  tracking
  23         9.90             8         1.25         39.6        100.0 %       -3726 →    -3763       -0.02  tracking
  25         9.90             3         1.25         34.4        100.0 %       +2833 →    +2760       -0.08  tracking
```

All four satellites stay locked over the whole recording, including the weak
PRN 13 (33 dB-Hz). In the 10 ms sums of the channel view the two bit clouds on
the I axis are clearly separated.

## Replicas used again (26 December 2026)

Making the replicas took most of the computing of a channel: code (early, prompt, late) 50 %, carrier 29 %.

* **Code:** the code phase moves by about 1/1000 chip per period. The replicas are kept until
  they are 1/128 chip off (2.3 m for GPS), at most 16 periods. The offset is known and is added to the
  output of the code discriminator. Used for all signals.
* **Fast codes** (5.115 and 10.23 Mchip/s: L5, E5a, B2a, E5b, B2b, B3I, E6) move up to ten times as
  many chips per period. Their replicas are kept until they are 1/32 chip off (0.9 m, E6 1.8 m). With 1/128 chip
  those of 10.23 Mchip/s would serve only once at 3 kHz Doppler. Data and pilot component share the same sample positions.
* **L2C** has another piece of the code in every period. Only the assignment of the samples to the
  chips is used again.
* **Carrier:** the product of a coarse and a fine table instead of a look-up for every sample; all bands.

Synthetic signals at 4 MS/s, the last 9 of 14 s, old and new version on the same file; the
error is that of the code phase (standard deviation):

| Signal | Doppler, C/N0 | Computing (share of a core) | Error |
|---|---|---|---|
| GPS L1 | 0 Hz, 44 dB-Hz | 3.3 → 2.0 % | 0.82 → 0.82 m |
| | −3700 Hz, 33 dB-Hz | 3.4 → 2.2 % | 3.29 → 3.36 m |
| Galileo E1 | 0 Hz, 44 dB-Hz | 3.3 → 1.6 % | 0.30 → 0.30 m |
| | −3700 Hz, 33 dB-Hz | 3.3 → 2.2 % | 1.42 → 1.34 m |
| BeiDou B1C | 0 Hz, 44 dB-Hz | 3.0 → 1.5 % | 0.26 → 0.27 m |
| | −3700 Hz, 33 dB-Hz | 3.1 → 2.7 % | 0.80 → 0.80 m |
| BeiDou B1I | 0 Hz, 44 dB-Hz | 3.5 → 2.2 % | 0.38 → 0.38 m |
| | −3700 Hz, 33 dB-Hz | 3.6 → 2.6 % | 1.58 → 1.62 m |

The mean code phase differs by at most 0.1 m, the signal strength by at most 0.09 dB. B1C gains
little at high Doppler: within its period of 10 ms the code moves too far for a second use.

The bands with a pilot, the last 8 of 12 s, at 300, 1500 and −3000 Hz (44, 40 and 35 dB-Hz):

| Signal | Computing (share of a core) | Signal lost | Error at 40 dB-Hz |
|---|---|---|---|
| L5, E5a, B2a, E5b (10 MS/s) | 10.4…10.9 → 6.2…7.9 % | ≤ 0.12 dB | 0.14…0.16 → 0.14…0.16 m |
| E6 (12 MS/s) | 12.5…12.7 → 7.0…7.4 % | ≤ 0.12 dB | 0.23 → 0.21 m |
| L2C (4 MS/s) | 5.2…5.3 → 4.1…4.3 % | ≤ 0.02 dB | 1.11 → 1.14 m |

The mean code phase differs by less than 0.1 m here too, and the pilot is found after the same time.
B2b and B3I (no pilot) lose up to 0.13 dB with the wider limit.

Real L2C signals: in 100 s of the recording of 21 December (4 satellites) the tracking took 28 and 24 % less computing in two
comparisons, with 47 and 48 positions instead of 47. A live run with L2C on 26 December held the strong satellites for ten minutes
([stage 16](stage16_two_hackrfs.md)). L5, E5a and B2a followed live on the same day
([stage 10](stage10_l5.md)). E5b, B2b, B3I and E6 have been checked with synthetic signals only.

Replay of 120 s of a real recording (GPS and Galileo, 7 satellites found): computing 38 → 24 % of a core,
the same 85 positions; they differ by 1.4 m in the mean, with a scatter of 12 m to the east. With
a HackRF in the wideband mode a channel took 5.2 instead of 8.2 % of a core under full load
([stage 7](stage7_beidou.md)).

## Tests

`tests/test_tracking.py` checks with synthetic signals (45, 35 and 31 dB-Hz,
Doppler rate 0.8 Hz/s, start error +60 Hz / +0.2 chips):

- the bit boundary,
- the code error (< 0.03 chips) and the frequency error (< 0.5 Hz),
- error-free navigation bits,
- C/N0 (±1.5 dB) and Doppler rate,
- loss detection without a signal,
- parallel channels and saving and loading,
- replicas used again: the known offset, and for L5, E6 and L2C the same code phase and signal as with
  new replicas in every period.

Limit: below about 29 dB-Hz the PLL no longer locks reliably.
