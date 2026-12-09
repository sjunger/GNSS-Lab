# Stage 1 – Acquisition (satellite search)

## Theory in brief

Every GPS satellite transmits its own **C/A code** on the same frequency
(1575.42 MHz): 1023 “chips” per millisecond, a Gold code from two shift
registers (G1, G2). On the ground the signal lies about 20 dB *below* the
noise – it only becomes visible through correlation with the matching code.

Two quantities per satellite are unknown:

* **code phase** – where in the 1 ms grid the code starts (0…1023 chips; later
  gives the pseudorange),
* **Doppler** – frequency shift caused by the satellite motion (±5 kHz)
  plus the common offset of the receiver oscillator.

The **parallel code phase search** mixes a 1 ms block down to 0 Hz for every
Doppler hypothesis and computes the correlation for all code phases at once
via FFT: `IFFT(FFT(signal) · conj(FFT(code)))`. Several milliseconds are
summed **non-coherently** (magnitudes). This is insensitive to the bit
transitions of the navigation data.

More details are in the header of [`gnsslab/acquisition.py`](../gnsslab/acquisition.py):
bin shift instead of re-mixing, code Doppler correction.

### Detection

A satellite counts as found if **one** of the two measures is sufficient:

| Measure | Meaning | Default |
|---|---|---|
| peak/side peak | intuitive; bounded above by ≈ C/N0·1 ms + 1 | ≥ 2 |
| significance | (peak − noise mean) / σ; grows with √(integration time) | ≥ 10 σ |

Weak satellites (below about 33 dB-Hz) never reach the peak/side-peak
criterion, however long the integration. Via the significance they are still
found reliably with long integration (`--refine 400`). Pure noise reaches at
most about 8 σ in the tests.

### Crystal offset and plausibility

All satellites appear shifted by the same amount (oscillator error
ε → −ε·f_L1). The offset is estimated as the median of the detections.
Because the satellite Dopplers themselves spread over ±5 kHz, the estimate is
only accurate to about ±1–2 kHz; it becomes exact only with the position
solution (stage 4).

Checks:

* sat Doppler within ±6 kHz,
* offset within ±5 ppm (TCXO),
* suspected cross-correlation (weak detection in the 1 kHz grid of a satellite
  that is ≥ 20 dB stronger).

With at least 3 satellites the offset counts as reliable. Only then does the
**refinement** run: the remaining PRNs are searched in a narrow window around
the offset with long integration.

## Usage

```bash
gnsslab acq FILE [options]
```

| Option | Default | Meaning |
|---|---|---|
| `--fs` | 4e6 | sample rate |
| `--format` | int8 | int8 (HackRF), uint8, int16, float32 |
| `--fc` | 1575.42M | centre frequency of the recording (deviation is compensated) |
| `--skip` | 100 | skip the start [ms] |
| `--ms` | 20 | non-coherently summed 1 ms blocks |
| `--doppler` / `--step` | 10k / 250 | search range ± and step [Hz] |
| `--threshold` / `--significance` | 2 / 10 | detection thresholds |
| `--refine MS` | off | second pass with MS ms (e.g. 400) |
| `--prn` | 1-32 | selection, e.g. `3,7,12` |
| `--json FILE` | – | save the result for the tracking |
| `--plot` / `--save PNG` | – | show / save the plot |
| `--surface PRN` | strongest | PRN for the correlation surface |

The code phase in the JSON file is the **delay**: `code_start_sample_absolute`
is the sample in the file at which a code period (chip 0) starts. That is
exactly what the tracking needs.

Compute time on a MacBook (M processor, with SciPy): about 0.4 s for 32 PRNs
at ±10 kHz and 20 ms; 1.5 s at ±40 kHz.

## Example: real recording

The recording `gps_l1.bin` (10 s, 4 MS/s, −33.8 dBFS, PortaPack TCXO):

```
$ gnsslab acq ~/gps_l1.bin --refine 400
Searching PRN 1–32, Doppler +0 Hz ±10 kHz in 250 Hz steps (81 bins), 20 ms non-coherent …
  done in 0.4 s
Refinement: remaining PRNs in the window -2323 Hz ±6 kHz with 400 ms …
  done in 4.4 s, newly found: 13

 PRN  peak/side  signif.  SNR[dB]  C/N0*[dB-Hz]  measured Doppler  sat Doppler  code phase[chips]  status
  23       4.51     38.8      9.7          39.2          -3726 Hz     -1403 Hz             664.08  FOUND
  13       1.72     20.3      3.2          30.3          +1051 Hz     +3374 Hz             949.20  FOUND (refined)
  10       2.54     18.6      7.0          36.1          -2323 Hz        +0 Hz              89.97  FOUND
  25       1.43     10.4      5.4          33.9          +2833 Hz     +5156 Hz             498.59  FOUND
  30       1.47      8.0      4.4             -          +5044 Hz            -             496.63
  …
Found: 4 satellites: 10, 13, 23, 25
Common frequency offset (receiver oscillator): -2323 Hz ≈ +1.47 ppm
```

**Cross-check:** between 2 s and 9 s of the recording the code phase of every
detection moves by exactly the amount its Doppler predicts (code Doppler =
Doppler / 1540). For PRN 23 that is +17.1 chips, for PRN 10 +10.5 chips, for
PRN 25 −12.6 chips. So the detections are real satellites.

The C/N0 values (30–39 dB-Hz) are low for a clear view; 40–50 dB-Hz would be
typical. Better recordings need an antenna location with a clear view of the
sky, possibly also a bit more gain (`-l 40`). At −34 dBFS the signal uses only
about ±3 LSB of the 8-bit converter.

## Synthetic tests

```bash
gnsslab synth test.bin --duration 1 --seed 1 --ppm 1.5
gnsslab acq test.bin
```

If a generator `*.json` lies next to the recording, `acq` automatically
compares the results with the expected values (ΔDoppler, Δcode phase,
false alarms). Typical accuracy: Doppler ±50 Hz, code phase ±0.05 chips.
