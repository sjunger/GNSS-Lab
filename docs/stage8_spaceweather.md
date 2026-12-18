# Stage 8 – Space weather

Geomagnetic storms and solar flares change the ionosphere faster than any
broadcast model follows. This stage brings the space weather into the
receiver. It is used as **context** and for **weighting**, not as a
correction: the broadcast models (Klobuchar, BDGIM, NeQuick-G) have no input
for it, and the planetary Kp index says *that* the ionosphere is disturbed,
not by how many TECU above the receiver.

| Step | Content | Status |
|---|---|---|
| 1 | Space weather files: reading, scales, history, `gnsslab spaceweather` | done |
| 2 | Context: recordings, position result, live line, guard | done |
| 3 | Weighting: ionosphere uncertainty in the Kalman filter from Kp | done |
| 4 | Own measurements: amplitude scintillation (S4), TEC change from code minus carrier (ROTI), B1C/B1I carrier pair | done |

## Data

Nothing is fetched while measuring. Downloads happen only on request:
`gnsslab spaceweather fetch` loads six products of the NOAA Space Weather
Prediction Center into the data folder (macOS
`~/Library/Application Support/GNSS-Lab/spaceweather`, Linux
`~/.local/share/gnsslab/spaceweather`,
Windows `%LOCALAPPDATA%\GNSS-Lab\spaceweather`):

| Product | Quantity |
|---|---|
| `products/noaa-planetary-k-index.json` | Kp, 3-hourly (last days) |
| `json/planetary_k_index_1m.json` | estimated Kp, every minute |
| `json/rtsw/rtsw_wind_1m.json` | solar wind speed and density (real-time solar wind at L1; of several spacecraft the active one) |
| `json/rtsw/rtsw_mag_1m.json` | interplanetary magnetic field, Bz (GSM) and Bt |
| `json/goes/primary/xrays-7-day.json` | GOES X-ray flux, 0.1–0.8 nm (flare class) |
| `json/f107_cm_flux.json` | solar radio flux F10.7 |

The SWPC files only cover the last days. Every fetch therefore also writes
`archive_<quantity>.json` – the history grows, and older recordings can
still be looked up. `gnsslab spaceweather import FILE` takes over files from
elsewhere, for example the definitive Kp of the GFZ Potsdam
(`Kp_ap_since_1932.txt`) for recordings older than a week. The readers
accept the SWPC JSON as tables (a header row followed by rows) and as lists
of objects; fill values are dropped.

Values stay valid around their time stamp: Kp 3 h, solar wind 30 min,
F10.7 2 days. For the X-rays the highest flux within ±10 min counts, so a
flare is not missed between two samples.

## Scales

NOAA scales: **G1–G5** geomagnetic storm for Kp 5–9 (5-, 5o and 5+ all
count as 5); **R1–R5** radio blackout for flares M1, M5, X1, X10, X20 (GOES
0.1–0.8 nm flux 10⁻⁵ … 2·10⁻³ W/m²).

## Context

* **Recordings.** `gnsslab record` writes `NAME.rec.json` with the start
  time (UTC) and the settings. If the local files cover the start, it also
  stores the space weather.
  `gnsslab spaceweather show --recording NAME.bin` looks up the conditions
  of a recording, also of one without metadata (file time minus length).
* **Position.** `gnsslab pos` determines the UTC time of the recording from
  the navigation message. It prints a line "space weather: Kp 6+, G2 storm,
  solar wind 655 km/s, Bz −14.2 nT, X-ray M6.2 (R2), F10.7 182 sfu" and
  stores the values in the JSON result.
* **Live.** Every 10 minutes of signal time the receiver looks the
  conditions up for the time of the fix. A change appears in the message
  list, and the live tab shows the line under the position.

## Weighting

`EstimatorParams.iono_sigma_zenith` is the 1σ error of the ionosphere model
in the zenith on L1. It is added to the variance of every pseudorange, with
the slant factor of a thin shell at 350 km (×1 in the zenith, ×2.9 at 10°)
and scaled with 1/f² for B1I. With space weather data it follows Kp:

| Kp | 0–3 | 4 | 5 (G1) | 6 (G2) | 7 (G3) | 8–9 (G4/G5) |
|---|---|---|---|---|---|---|
| σ in the zenith [m] | 0.5 | 1 | 2 | 3 | 5 | 8 |

The values are a heuristic. In quiet conditions the broadcast models leave
about half of the delay, ≈ 0.5–1 m over Central Europe. In a storm the TEC
can rise by tens of TECU within hours (1 TECU = 0.16 m on L1). The effect:
low satellites, whose path runs through far more ionosphere, count less in
the Kalman filter. Without data the term is 0 and the filter behaves as in
stage 6C.

## Guard

The guard (stage 6A) gets the conditions as context:

* **Satellite losses** with an unchanged level are explained by "level
  unchanged – geomagnetic storm G2 (Kp 6) or shadowing" instead of only
  "shadowing".
* **Common C/N0 drop** during a flare of class R2 or more: "solar radio
  burst, jammer or shadowing". On the day side a strong solar radio burst
  raises the noise at L-band for all satellites at once.
* **Position jump.** In a storm the limit grows by a quarter per G step
  (G2: × 1.5), because scintillation makes satellites drop out and the
  geometry change shifts the position.
* A change of the conditions to "disturbed" becomes an event.

Space weather never lowers a level: a real jammer can come in a storm
too. It only names the more likely cause.

## Own measurements (step 4)

`gnsslab iono` derives three quantities from the tracking data
(gnsslab/ionomon.py). They need no extra hardware and give relative values,
not absolute TEC:

**S4 – amplitude scintillation.** The intensity of the prompt correlator,
averaged over 20 ms (50 values per second), is divided by its 10-s running
mean. The running mean removes elevation, antenna pattern and slow
multipath. S4² = variance / mean² over 60 s. Thermal noise makes a floor of
its own; it is computed from the C/N0 and subtracted:
S4N0² = (2/ρ + 1/ρ²)/M with ρ = C/N0 · T for one code period of T seconds and
M code periods per 20-ms value. At 42 dB-Hz and 1 ms the floor is 0.08.
Synthetic check: a scintillation of S4 = 0.31 is measured as 0.27, and no
scintillation as 0.00 (tests/test_ionomon.py).

**ΔTEC and ROTI from code minus carrier.** The ionosphere delays the code
and advances the carrier by the same amount I. Code minus carrier (in
GNSS-Lab, where the NCO phase counts the Doppler: P + λΦ) is 2·I plus a
constant, multipath and code noise; geometry and receiver clock cancel.
ΔTEC = Δ(P + λΦ)/2 / 0.162 m on L1. The code is averaged over 10 s.
ROT is the change per minute over 30-s steps. ROTI is the standard deviation
of ROT over 5 min, or over the whole span for recordings of 2–5 min
(Pi et al. 1997).

The HackRF's synthesiser makes the carrier run off by a constant number of
Hz that the code does not see. This adds the same linear trend to every
satellite. Its median over the satellites is removed and reported as the
local-oscillator error. Synthetic check: a TEC wave of ±3 TECU comes out as
±2.99 TECU, a ramp of 5 TECU as 4.98 TECU, a quiet satellite as 0.00.

**B1C/B1I – one BeiDou-3 satellite on two frequencies.** In a wideband
recording each BeiDou-3 satellite is tracked on B1C and on B1I. The
difference of the carrier phases in metres, λ₁Φ₁ − λ₂Φ₂, keeps only the
difference of the ionospheric advances, I₁ − I₂ = −I₁ · ((f₁/f₂)² − 1): 3.0 mm
per TECU, because the two frequencies are only 14.3 MHz apart. The LO error
adds the trend (λ₁ − λ₂) · Δf; it is removed. The result is averaged over
10 s.

**Real wideband recording** (11 December 2026, 17:21 UTC, clean section of
118 s, window antenna; space weather quiet: Kp 2+, solar wind 432 km/s, X-ray
B5.0):

| Quantity | Result |
|---|---|
| S4 | all 13 signals at the noise floor (measured 0.09–0.27, floor 0.09–0.22; corrected 0.00–0.15) – as expected without scintillation |
| ΔTEC from code minus carrier | swings of ±10 … ±45 TECU (1.6 … 7 m) with periods of about a minute, largest for G28 at 8° elevation: multipath of the window, not the ionosphere. Scatter around a 60-s mean 2–20 TECU. ROTI needs at least 2 minutes of clean data and is not given here |
| local-oscillator error | −10.3 Hz from the common trend (stage 6C had measured about 11 Hz with the Kalman filter) |
| B1C/B1I (C29, C36, C39) | scatter 0.7 TECU at 1 s (≈ 2 mm of phase); range of the 10-s means 2.7–2.8 TECU in 2 minutes, almost the same for all three; trend +18.0 mm/s for all three = (λ_B1I − λ_B1C) · 10.3 Hz – both bands see the same LO error, as the split promises. Correlation with the code-minus-carrier ΔTEC of B1C only +0.2 … +0.4 (the code side is dominated by multipath) |

What the single frequency can measure through a window are strong
disturbances: S4 above about 0.2 and TEC changes of tens of TECU. The B1C/B1I
pair reaches about one TECU. Whether its slow changes of a few TECU are
ionosphere or a differential drift of the two bands cannot be decided from
one quiet recording. A recording during a storm would tell.

## Commands

```bash
gnsslab spaceweather fetch                      # load the current SWPC values (internet)
gnsslab spaceweather                            # conditions now
gnsslab spaceweather --time "2026-12-11 17:20"  # at a UTC time
gnsslab spaceweather --recording rec.bin        # at the start of a recording
gnsslab spaceweather status                     # what the files cover
gnsslab spaceweather import Kp_ap_since_1932.txt
gnsslab pos rec.bin --no-spaceweather           # without context and weighting
gnsslab iono rec.bin --system all               # S4, ΔTEC, ROTI per satellite
gnsslab iono rec_l1.bin --system all --b1i rec_b1i.bin --plot   # with the B1C/B1I pair
```

## Tests

`tests/test_spaceweather.py`: scales and notations (Kp 5- = G1, M6.2 = R2),
reading both SWPC layouts, GOES with two bands (only 0.1–0.8 nm counts),
GFZ text with fill values, the validity windows, history archive round
trip, GPS time → UTC, guard texts and levels, slant weighting.

## Open

* Comparison with Kp over many recordings, among them one during a
  geomagnetic storm (G2 or more) – only then do S4, ROTI and the B1C/B1I pair
  show whether they see the ionosphere.
* Phase scintillation (σφ) is not measured: it needs a far more stable
  oscillator than the HackRF's TCXO.
* Multipath at the window dominates code minus carrier; an antenna with a
  clear view of the sky would lower the floor of ΔTEC and ROTI.
