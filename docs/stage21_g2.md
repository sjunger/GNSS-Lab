# Stage 21 – GLONASS L2OF (G2)

The second open FDMA signal of GLONASS, around 1246 MHz. Source: **GLONASS ICD,
Navigational radiosignal in bands L1, L2, Edition 5.1** (Moscow 2008), sections
3.2–3.3 and 4.4.

**Checked with synthetic signals only.** A recording and a live run with real
signals are still open.

| Step | Content | Status |
|---|---|---|
| 1 | Carriers, test signal generator | done |
| 2 | Acquisition, tracking | done (synthetic) |
| 3 | Strings, clock with Δτn, position, command line | done (synthetic) |
| 4 | Live operation, gap search, user interface, guard pair G1–G2 | done (synthetic) |
| 5 | Real recording | open |
| 6 | Live run with the HackRF | open |

Synthetic test signals are only ever written to files, never transmitted.

```bash
gnsslab record g2.bin --band g2 --duration 120       # multi-band antenna needed
gnsslab pos g2.bin --system g2
gnsslab live --system g2
gnsslab synth test.bin --g2 --locator JN58 --duration 40 --count 6 --fs 10M
```

In the user interface: system *G2 band: GLONASS L2OF* in tabs 2 to 6, also for
the second HackRF. Satellites are shown by frequency channel, e.g. R+03 G2.

## Signal (`g2.py`)

Ranging code (511 chips at 0.511 Mchip/s), meander, time mark and strings are those
of L1OF ([stage 9](stage9_glonass.md)). Only the carriers differ:

    f_k = 1246 MHz + k · 437.5 kHz,   k = −7 … +6

which is 7/9 of the L1 carrier in every channel. The channels span 1242.94 to
1248.63 MHz. The recording is centred on 1245.78125 MHz, halfway between channels
−1 and 0, so the DC line of the HackRF falls between two channels. It takes
10 MS/s with a 9 MHz filter, as on G1.

## Clock

The L2 signal leaves the satellite later than the L1 signal by Δτn = t_f2 − t_f1
(string 4, a few nanoseconds). The satellite clock τn refers to L1, so on G2

    Δt_SV = −τn − Δτn + γn · (t − tb)

The synthetic signals are made with the same formula; its sign follows from the
definition in the ICD and has not been confirmed with real satellites yet.

The ionospheric delay is 1.65 times that on L1; it is scaled per channel.

## Position, live, guard

G2 has a bias of its own against GPS (`isb_g2_m`); alone in its band it is the
reference and none is estimated. Live, the band has its own HackRF reading process
from the start. The gap search uses each channel at its offset, as on G1.

With two HackRFs on G1 and G2 the guard compares the same satellite on both bands
([stage 16](stage16_two_hackrfs.md)). The pair is found by the frequency channel:
two satellites share one, but they stand on opposite sides of the Earth.

## Tests

`tests/test_g2.py`: carriers, clock, search over all 14 channels, position from a
file, live, gap search, live gap. `tests/test_gui.py`: tabs 2–4 and 6.
