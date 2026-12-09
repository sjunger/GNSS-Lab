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

## Tests

`tests/test_tracking.py` checks with synthetic signals (45, 35 and 31 dB-Hz,
Doppler rate 0.8 Hz/s, start error +60 Hz / +0.2 chips):

- the bit boundary,
- the code error (< 0.03 chips) and the frequency error (< 0.5 Hz),
- error-free navigation bits,
- C/N0 (±1.5 dB) and Doppler rate,
- loss detection without a signal,
- parallel channels and saving and loading.

Limit: below about 29 dB-Hz the PLL no longer locks reliably.
