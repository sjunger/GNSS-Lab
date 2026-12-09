# Stage 6C – Velocity, carrier smoothing and Kalman filter

Stage 4 solves every epoch on its own from the **code** pseudoranges. They are
absolute but noisy: a few metres per satellite with a weak signal. Tracking
measures more than that. It also measures the **carrier**: its frequency (the
Doppler) and its accumulated phase. One carrier wavelength is only 19 cm and
the PLL follows its phase to millimetres. Stage 6C uses this in three ways.
All of them run in `gpslab pos`, in `gpslab live` and in the tabs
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

- **Update.** All pseudoranges (σ 5 m raw, 1.5 m smoothed) and all
  pseudorange rates from the Doppler (σ 0.3 m/s) correct the state together.
- **Innovation test.** A measurement more than 5 σ away from the prediction
  is rejected. If more than half are rejected, or the filter stays more than
  150 m away from the single-epoch solution for three epochs, it starts again
  from the single-epoch solution.

The filter also bridges epochs with fewer than four satellites. It uses
whatever is there and lets its uncertainty grow.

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
gpslab pos recording.bin                                  # Kalman filter + smoothing (default)
gpslab pos recording.bin --solver ls                      # per epoch, with smoothing and velocity
gpslab pos recording.bin --solver ls --no-smoothing --no-velocity   # exactly stage 4
gpslab live --dynamics walk                               # live, moving antenna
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
