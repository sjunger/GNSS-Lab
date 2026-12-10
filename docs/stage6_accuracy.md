# Stage 6C – Velocity, carrier smoothing and Kalman filter

Stage 4 solves every epoch on its own from the **code** pseudoranges. They are
absolute but noisy: a few metres per satellite with a weak signal. Tracking
measures more than that. It also measures the **carrier**: its frequency (the
Doppler) and its accumulated phase. One carrier wavelength is only 19 cm and
the PLL follows its phase to millimetres. Stage 6C uses this in three ways.
All of them run in `gnsslab pos`, in `gnsslab live` and in the tabs
**5 · Position** and **6 · Live**.

## 1. Velocity from the Doppler

A satellite's carrier frequency changes with the relative speed between
satellite and receiver along the line of sight:

    −λ · f_measured = u · (v_sat − v) + d

- λ = c / f_L1 ≈ 0.19 m.
- u is the unit vector receiver → satellite, known from the position.
- v_sat is the satellite velocity, from the ephemeris.
- v is the unknown receiver velocity.
- d is the receiver **clock drift** × c, also unknown.

The equation has the same form as the position equation, with v instead of
the position and d instead of the clock error. With four or more satellites,
least squares gives velocity and drift. A satellite whose residual exceeds
5 m/s is dropped.

The frequency is not the NCO value of a single code period, which is noisy.
It is the **phase difference over 0.1 s** ("integrated Doppler"). This
reduces the noise to a few cm/s.

The drift is useful in its own right. It is the error of the receiver crystal
(the HackRF TCXO), measured a second, independent way. Stage 4 takes it from
the slope of the clock error of the code solutions. Stage 6C takes it from
the carrier frequencies. Both values have to agree.

## 2. Carrier smoothing (Hatch filter)

The code measures the range absolutely but with noise. The carrier phase
measures the **change** of the range almost without noise, but has an
unknown constant offset. The Hatch filter combines the two:

    P̄_k = P_k / n + (n − 1) / n · (P̄_{k−1} − λ · (Φ_k − Φ_{k−1}))

- The new code value P_k gets the weight 1/n.
- The old smoothed value, moved on by the carrier, gets the rest.
- n grows from 1 up to the window of 100 epochs.

The noise drops roughly with √n. The filter restarts when:

- the code and the carrier prediction differ by more than 20 m (cycle slip,
  channel briefly lost);
- the channel is not in PLL mode;
- more than three epoch intervals are missing.

Code and carrier drift apart slowly in the ionosphere ("divergence"). With a
window of 100 s the effect stays well below a metre.

## 3. Extended Kalman filter

Instead of solving every epoch afresh, a filter keeps an estimate with its
uncertainty. The state has 8 components, all in metres or m/s:

    [x, y, z, vx, vy, vz, b, d]
    position (ECEF), velocity, clock error × c, clock drift × c

Each epoch runs three steps:

- **Prediction.** The position moves on by velocity × Δt, and the clock error
  by drift × Δt. The uncertainty grows by the process noise. The motion model
  `--dynamics` sets how strongly the velocity may change:

  | Model | Acceleration noise | for |
  |---|---|---|
  | static | 0.001 m²/s³ | antenna at the window (default) |
  | walk | 0.5 m²/s³ | walking |
  | car | 10 m²/s³ | driving |

- **Update.** All pseudoranges and all pseudorange rates from the Doppler
  correct the state together. At 45 dB-Hz the filter assumes σ 5 m for raw
  and 1.5 m for smoothed pseudoranges, and 0.3 m/s for the rates. Weaker
  signals are noisier: the σ grows by 10^((45 − C/N0)/20), e.g. 5.6× at
  30 dB-Hz (28 m raw, 8 m smoothed). Without this the filter trusts weak
  window signals far too much.
- **Innovation test.** The satellite furthest from the prediction (more than
  5 σ) is rejected, then the next one, but **never below four satellites**.
  With exactly four, an outlier cannot be told apart from the others: any
  four pseudoranges fit some position. Pseudorange rates are tested on
  their own.
- **Restart.** If most of five or more satellites fail the test, or the filter
  stays more than 150 m away from the single-epoch solution for three
  epochs, it starts again from the single-epoch solution.

**Bridging.** If a satellite drops out and only three are left, a running
filter carries on for up to 60 s. Its clock drift is known, so three
pseudoranges are enough to correct the position. The single-epoch solution
needs four and pauses. After 60 s without a full epoch, or with fewer than
three satellites, the filter stops.

Bridging starts only once the filter has run for 20 s on full epochs. In a
live test (10 December 2026) the first fix came from exactly four satellites;
one was lost 7 s later, and the young filter, whose velocity was still
unknown, drifted 441 m away within 60 s of bridging. The clock drift of such
a fix is not stored as a start value either: only a summary with PDOP < 10
and residuals below 50 m counts (`position.drift_usable`).

### First live test (window antenna, before the tuning above)

Ten minutes with 4–5 satellites at 24–39 dB-Hz showed what goes wrong without
C/N0 weighting. The filter expected metre-level errors and saw 20–40 m. It
rejected so many pseudoranges that in 245 of 401 epochs only 2–3 satellites
were left. The positions spread by about 25 m and PDOP was often infinite.
Velocity and drift were fine: 0.05–0.4 m/s for the antenna at rest, and a
drift of +0.337 ppm from the Doppler against +0.348 ppm from the code.

## The guard sees the raw data

The guard (stage 6A) keeps checking the **single-epoch solution of the raw
code**. A filter smooths jumps away, and jumps are exactly what the guard looks
for.

The Doppler check (orbit Doppler versus measured carrier) now includes the
receiver's own velocity, so driving does not look like spoofing. With five or
more satellites the spread then measures how well all Dopplers fit one
common velocity.

## Usage

```bash
gnsslab pos recording.bin                                  # Kalman filter + smoothing (default)
gnsslab pos recording.bin --solver ls                      # per epoch, with smoothing and velocity
gnsslab pos recording.bin --solver ls --no-smoothing --no-velocity   # exactly stage 4
gnsslab live --dynamics walk                               # live, moving antenna
```

| Option | Effect |
|---|---|
| `--solver ekf` / `ls` | Kalman filter (default) or one solution per epoch |
| `--no-smoothing` | raw code pseudoranges |
| `--no-velocity` | no Doppler velocity and drift |
| `--dynamics static/walk/car` | motion model of the filter |

In the GUI, the tab **5 · Position** has the fields **Solver** and
**Carrier smoothing**. The tab **6 · Live** uses the same settings. Both show
the speed and the clock drift from the Doppler.

## Results with synthetic data

Test signal: a receiver moving at 10 m/s east and 5 m/s south (11.18 m/s),
6 satellites with C/N0 42–45 dB-Hz, crystal error 0.5 ppm, 26 s
(`tests/test_estimation.py`).

| Method | Position spread E / N / U [m] | Velocity error [m/s] | Drift |
|---|---|---|---|
| per epoch, raw code (stage 4) | 0.9 / 3.1 / 1.6 | – | – |
| per epoch, carrier-smoothed | 0.3 / 1.4 / 0.7 | < 0.02 | 0.500 ppm |
| Kalman filter + smoothing | 0.4 / 1.7 / 0.7 | < 0.1 | 0.500 ppm |

- Carrier smoothing halves the spread.
- The Doppler velocity is right to a few cm/s.
- The drift from the Doppler matches the crystal error exactly.

The filter pays off most with weak, intermittent signals, as at the window
antenna. It averages over time and bridges gaps. Against strong, clean
synthetic signals it gains little over smoothing alone: the smoothed
pseudoranges are already correlated in time, and the filter cannot average
that error away any further.

## Local oscillator error of the HackRF (found in the stage 6B live test)

The HackRF tunes 1575.42 MHz with a synthesiser that does not hit the
frequency exactly. In the live test of 10 December 2026 its oscillator was
off by about 11 Hz. Carrier phase and code are affected differently:

- the **carrier phase** contains the oscillator error: +11 cycles per second;
- the **code** is timed by the sample clock and does not contain it.

For every satellite, GPS and Galileo alike, code and carrier therefore
drift apart by λ · 11 Hz ≈ 2.1 m/s. The measured drift was +1.95…+2.27 m/s
on all 8 satellites, independent of their Doppler shift. The Hatch filter
followed the carrier, ran 20 m away from the code within 10–20 s and
restarted, each satellite at its own time. The Kalman filter then rejected
the sawtooth (120 of 173 epochs had a rejected satellite). The earlier
Doppler check had already shown the symptom as a "deviation from clock
drift" of 0.006–0.011 ppm, which is 10–17 Hz.

**Fix.** At every epoch the estimator computes the code-minus-carrier rate
of each satellite, (Δp/λ + Δφ)/Δt in Hz. It takes the median over all
satellites and averages it over 30 epochs. Hatch smoothing and Doppler
rates are corrected with the result (`EstimatorParams.lo_estimate`, on by
default). Since the offset is the same for all satellites, it cannot hide a
real error of a single satellite.

Same capture, before and after:

| | Live (without) | Replay (with estimate) |
|---|---|---|
| Rejected satellite measurements | 120 | 2 |
| Clock drift Doppler / code | 0.338 / 0.346 ppm | 0.345 / 0.344 ppm |
| Spread of the last 30 solutions E/N/U | 2.8 / 1.5 / 4.7 m | 0.3 / 0.5 / 0.6 m |
| PDOP | 8.7 | 3.9 |
| Estimated oscillator error | – | about +11 Hz |
