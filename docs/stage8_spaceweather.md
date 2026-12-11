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
| 4 | Own measurements: TEC change from code minus carrier (ROTI), amplitude scintillation (S4) | open |

## Data

Nothing is fetched while measuring. Downloads happen only on request:
`gnsslab spaceweather fetch` loads six products of the NOAA Space Weather
Prediction Center into the cache folder (macOS
`~/Library/Caches/GNSS-Lab/spaceweather`, Linux `~/.cache/gnsslab/spaceweather`,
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

## Commands

```bash
gnsslab spaceweather fetch                      # load the current SWPC values (internet)
gnsslab spaceweather                            # conditions now
gnsslab spaceweather --time "2026-12-11 17:20"  # at a UTC time
gnsslab spaceweather --recording rec.bin        # at the start of a recording
gnsslab spaceweather status                     # what the files cover
gnsslab spaceweather import Kp_ap_since_1932.txt
gnsslab pos rec.bin --no-spaceweather           # without context and weighting
```

## Tests

`tests/test_spaceweather.py`: scales and notations (Kp 5- = G1, M6.2 = R2),
reading both SWPC layouts, GOES with two bands (only 0.1–0.8 nm counts),
GFZ text with fill values, the validity windows, history archive round
trip, GPS time → UTC, guard texts and levels, slant weighting.

## Open

* Step 4: own measurements – the change of the ionosphere from code minus
  carrier per satellite (ROTI) and the amplitude scintillation S4 from the
  prompt correlator – compared with Kp over many recordings.
* B1C and B1I of the same BeiDou satellite as a dual-frequency pair: 1 TECU
  makes only 3 mm of phase difference (frequencies 14 MHz apart); whether
  TEC changes can be measured with it is an experiment.
